"""Classify candidate regions as Enhancer / Promoter / CTCF (and mixed classes).

For every region and mark, the bigwig signal over each overlapping mark peak is integrated
(trapezoidal AUC, signal scaled by mapped reads / 1e6) and averaged; the four marks are then
ranked per region and the ranks drive the rule-based assignment.
"""
import argparse
import math
import multiprocessing as mp
import os
import shutil

import numpy as np
import pandas as pd
import pybedtools
import pyBigWig

MARKS = ["H3K4me1", "H3K4me3", "H3K27ac", "CTCF"]


def mark_paths(values, name):
    """Parse ['H3K4me1=path', ...] into {mark: path}."""
    paths = dict(v.split("=", 1) for v in values)
    missing = set(MARKS) - set(paths)
    if missing:
        raise SystemExit(f"--{name} is missing: {', '.join(sorted(missing))}")
    return paths


def read_bed3(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], dtype={0: str})
    df.columns = ["chromosome", "start", "end"]
    return df


def tagged_bed(regions):
    """Regions as a BedTool whose name column is the DataFrame index."""
    tagged = regions[["chromosome", "start", "end"]].assign(idx=regions.index)
    return pybedtools.BedTool.from_dataframe(tagged)


def overlap_pieces(regions, peaks_path):
    """Intersections between regions and peaks (bedtools intersect default), tagged with the region index."""
    pieces = tagged_bed(regions).intersect(pybedtools.BedTool(peaks_path))
    if os.path.getsize(pieces.fn) == 0:
        return pd.DataFrame(columns=["chromosome", "start", "end", "idx"])
    return pd.read_csv(pieces.fn, sep="\t", header=None, names=["chromosome", "start", "end", "idx"],
                       dtype={"chromosome": str})


def _auc_chunk(args):
    """AUC of each piece on one chromosome for one mark."""
    bigwig, scale, chrom, starts, ends = args
    bw = pyBigWig.open(bigwig)
    has_chrom = chrom in bw.chroms()
    aucs = np.zeros(len(starts))
    for i, (s, e) in enumerate(zip(starts, ends)):
        if e - s <= 1 or not has_chrom:
            continue
        cov = np.array([0.0 if math.isnan(x) else x for x in bw.values(chrom, int(s), int(e))])
        aucs[i] = np.trapz(cov / scale)
    bw.close()
    return aucs


def mark_auc(regions, peaks_path, bigwig, scale, pool):
    """Mean AUC over the overlapping peaks of a mark, per region (0 when no overlap)."""
    pieces = overlap_pieces(regions, peaks_path)
    if pieces.empty:
        return pd.Series(0.0, index=regions.index)
    groups = list(pieces.groupby("chromosome", sort=False))
    jobs = [(bigwig, scale, chrom, g["start"].values, g["end"].values) for chrom, g in groups]
    pieces["auc"] = 0.0
    for (_, g), aucs in zip(groups, pool.map(_auc_chunk, jobs)):
        pieces.loc[g.index, "auc"] = aucs
    return pieces.groupby("idx")["auc"].mean().reindex(regions.index, fill_value=0.0)


def assign_re(df):
    r = {m: df[f"{m}_rank"] for m in MARKS}
    a = {m: df[f"{m}_auc"] for m in MARKS}
    df["RE"] = "Not assigned"

    # phase 1
    df.loc[((r["H3K4me1"] == 1) & (r["H3K4me3"] == 2)) |
           ((r["H3K4me1"] == 1) & (r["H3K27ac"] == 2)) |
           ((r["H3K4me1"] == 2) & (r["H3K27ac"] == 1)) |
           ((r["H3K4me1"] == 1) & (a["H3K4me3"] == 0) & (a["H3K27ac"] == 0) & (a["CTCF"] == 0)), "RE"] = "Enhancer"

    df.loc[((r["H3K4me1"] == 2) & (r["H3K4me3"] == 1)) |
           ((r["H3K4me3"] == 1) & (r["H3K27ac"] == 2)) |
           ((r["H3K4me3"] == 2) & (r["H3K27ac"] == 1)) |
           ((r["H3K4me3"] == 1) & (a["H3K4me1"] == 0) & (a["H3K27ac"] == 0) & (a["CTCF"] == 0)), "RE"] = "Promoter"

    df.loc[((r["H3K27ac"] == 1) & (r["CTCF"] == 2) & (a["H3K4me1"] == 0) & (a["H3K4me3"] == 0)) |
           ((r["H3K27ac"] == 2) & (r["CTCF"] == 1) & (a["H3K4me1"] == 0) & (a["H3K4me3"] == 0)) |
           ((r["CTCF"] == 1) & (a["H3K4me1"] == 0) & (a["H3K4me3"] == 0) & (a["H3K27ac"] == 0) & (a["CTCF"] != 0)), "RE"] = "CTCF"

    # phase 2
    df.loc[((r["H3K4me1"] == 1) & (r["CTCF"] == 2) & (a["H3K4me1"] != 0) & (a["CTCF"] != 0)) |
           ((r["H3K4me1"] == 2) & (r["CTCF"] == 1) & (a["H3K4me1"] != 0) & (a["CTCF"] != 0)) |
           ((a["H3K4me1"] != 0) & (a["H3K4me3"] == 0) & (a["H3K27ac"] != 0) & (a["CTCF"] != 0)), "RE"] = "Enhancer/CTCF"

    df.loc[((r["H3K4me3"] == 1) & (r["CTCF"] == 2) & (a["H3K4me3"] != 0) & (a["CTCF"] != 0)) |
           ((r["H3K4me3"] == 2) & (r["CTCF"] == 1) & (a["H3K4me3"] != 0) & (a["CTCF"] != 0)) |
           ((a["H3K4me1"] == 0) & (a["H3K4me3"] != 0) & (a["H3K27ac"] != 0) & (a["CTCF"] != 0)), "RE"] = "Promoter/CTCF"

    df["Activity_H3K27ac"] = np.where(r["H3K27ac"] == 1, "Active", "Inactive")
    return df


def overlaps(regions, path):
    """Boolean array per region: does it overlap any interval in `path`?"""
    hits = tagged_bed(regions).intersect(pybedtools.BedTool(path), u=True)
    if os.path.getsize(hits.fn) == 0:
        return np.zeros(len(regions), dtype=bool)
    idx = pd.read_csv(hits.fn, sep="\t", header=None, usecols=[3])[3]
    return regions.index.isin(idx)


def region_ids(df):
    return df["chromosome"].astype(str) + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regions", required=True, help="sorted candidate regions (BED3)")
    parser.add_argument("--peaks", nargs=4, required=True, metavar="MARK=BED", help="filtered BED3 peaks per mark")
    parser.add_argument("--bigwigs", nargs=4, required=True, metavar="MARK=BW")
    parser.add_argument("--counts", nargs=4, required=True, metavar="MARK=TXT", help="mapped read count per mark")
    parser.add_argument("--tss", required=True)
    parser.add_argument("--extra-regions", help="candidate regions overlapping the extra track peaks (adds Activity_intersect)")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--tmpdir", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    peaks = mark_paths(args.peaks, "peaks")
    bigwigs = mark_paths(args.bigwigs, "bigwigs")
    counts = mark_paths(args.counts, "counts")
    scales = {m: int(open(p).read().strip()) / 1_000_000 for m, p in counts.items()}

    os.makedirs(args.tmpdir, exist_ok=True)
    pybedtools.set_tempdir(args.tmpdir)

    regions = read_bed3(args.regions)

    with mp.Pool(max(1, args.threads)) as pool:
        for m in MARKS:
            regions[f"{m}_auc"] = mark_auc(regions, peaks[m], bigwigs[m], scales[m], pool)
            print(f"{m}: AUC computed for {len(regions)} regions", flush=True)

    # regions without H3K4me1, H3K4me3 and CTCF signal cannot be classified
    no_signal = (regions["H3K4me1_auc"] == 0) & (regions["H3K4me3_auc"] == 0) & (regions["CTCF_auc"] == 0)
    print(f"skipping {no_signal.sum()} regions without H3K4me1/H3K4me3/CTCF signal", flush=True)
    df = regions[~no_signal].reset_index(drop=True)

    ranks = df[[f"{m}_auc" for m in MARKS]].rank(axis=1, ascending=False, method="first")
    ranks.columns = [f"{m}_rank" for m in MARKS]
    df = pd.concat([df, ranks], axis=1)

    df = assign_re(df)

    # position-only annotation: TSS overlap -> Promoter, else CTCF peak -> CTCF, else Enhancer
    df["TSS_RE"] = np.select([overlaps(df, args.tss), overlaps(df, peaks["CTCF"])],
                             ["Promoter", "CTCF"], default="Enhancer")

    columns = ["chromosome", "start", "end", "RE", "TSS_RE", "Activity_H3K27ac"]
    if args.extra_regions:
        active = set(region_ids(read_bed3(args.extra_regions)))
        df["Activity_intersect"] = np.where(region_ids(df).isin(active), "Active", "Inactive")
        columns.append("Activity_intersect")
    columns += [f"{m}_rank" for m in MARKS] + [f"{m}_auc" for m in MARKS]

    pybedtools.cleanup()
    shutil.rmtree(args.tmpdir, ignore_errors=True)
    df[columns].to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
