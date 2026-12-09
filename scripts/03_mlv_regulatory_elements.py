"""Classify candidate regions as Enhancer / Promoter / CTCF (and mixed classes).

How it works, for each candidate region:
  1. Signal per mark (H3K4me1, H3K4me3, H3K27ac, CTCF): take the parts of the region covered by
     that mark's peaks, integrate the mark's bigwig over each part (trapezoidal AUC, after dividing
     the signal by the mark's library size / 1e6) and average over the parts. A mark with no peak
     in the region scores 0. Signal outside the mark's peaks is ignored.
  2. Regions where H3K4me1, H3K4me3 and CTCF all score 0 are dropped (no evidence to classify).
  3. The four scores are ranked within the region (1 = strongest; ties broken in MARKS order).
  4. Rules on ranks and zero/non-zero scores assign the class (see assign_re).
  5. Extra columns: Activity_H3K27ac (H3K27ac ranked first), TSS_RE (position-only annotation)
     and, with an extra track, Activity_intersect.

Output: one row per classified region with the class columns, the ranks and the scores (*_auc).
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


# ---------------------------------------------------------------------------------------------
# input helpers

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


# ---------------------------------------------------------------------------------------------
# step 1: signal (AUC) per region and mark

def overlap_pieces(regions, peaks_path):
    """Parts of each region covered by a peak, tagged with the region index.

    bedtools intersect (default mode) reports one piece per region/peak overlap, clipped to the
    overlap; a region overlapping three peaks gives three pieces, a region with no peak gives none.
    """
    pieces = tagged_bed(regions).intersect(pybedtools.BedTool(peaks_path))
    if os.path.getsize(pieces.fn) == 0:
        return pd.DataFrame(columns=["chromosome", "start", "end", "idx"])
    return pd.read_csv(pieces.fn, sep="\t", header=None, names=["chromosome", "start", "end", "idx"],
                       dtype={"chromosome": str})


def _auc_chunk(args):
    """AUC of each piece on one chromosome for one mark (runs in a worker process).

    Missing bigwig values count as 0; pieces of 1 bp or less, or on a chromosome absent from the
    bigwig, score 0. np.trapz with unit spacing equals the area under the per-base signal.
    """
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
    """Mean AUC over the overlapping peaks of a mark, per region (0 when no overlap).

    Work is split by chromosome across the process pool; each worker opens the bigwig itself.
    """
    pieces = overlap_pieces(regions, peaks_path)
    if pieces.empty:
        return pd.Series(0.0, index=regions.index)
    groups = list(pieces.groupby("chromosome", sort=False))
    jobs = [(bigwig, scale, chrom, g["start"].values, g["end"].values) for chrom, g in groups]
    pieces["auc"] = 0.0
    for (_, g), aucs in zip(groups, pool.map(_auc_chunk, jobs)):
        pieces.loc[g.index, "auc"] = aucs
    return pieces.groupby("idx")["auc"].mean().reindex(regions.index, fill_value=0.0)


# ---------------------------------------------------------------------------------------------
# step 4: classification rules

def assign_re(df):
    """Assign the RE class from the per-region ranks (r) and scores (a) of the four marks.

    Rules are applied in order and a later rule overwrites an earlier one, so phase 2 (mixed
    classes) takes precedence over phase 1. Regions matching no rule stay "Not assigned".

    Phase 1
      Enhancer  H3K4me1 and H3K4me3 are the top two, with H3K4me1 first
                or H3K4me1 and H3K27ac are the top two (either order)
                or H3K4me1 is the only mark with signal
      Promoter  H3K4me3 and H3K4me1 are the top two, with H3K4me3 first
                or H3K4me3 and H3K27ac are the top two (either order)
                or H3K4me3 is the only mark with signal
      CTCF      H3K27ac and CTCF are the top two and neither H3K4me1 nor H3K4me3 has signal
                or CTCF is the only mark with signal
    Phase 2
      Enhancer/CTCF  H3K4me1 and CTCF are the top two, both with signal
                     or H3K4me1, H3K27ac and CTCF have signal but H3K4me3 has none
      Promoter/CTCF  H3K4me3 and CTCF are the top two, both with signal
                     or H3K4me3, H3K27ac and CTCF have signal but H3K4me1 has none

    Activity_H3K27ac is "Active" when H3K27ac is the strongest mark in the region.
    """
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


# ---------------------------------------------------------------------------------------------
# step 5: annotations

def overlaps(regions, path):
    """Boolean array per region: does it overlap any interval in `path`?"""
    hits = tagged_bed(regions).intersect(pybedtools.BedTool(path), u=True)
    if os.path.getsize(hits.fn) == 0:
        return np.zeros(len(regions), dtype=bool)
    idx = pd.read_csv(hits.fn, sep="\t", header=None, usecols=[3])[3]
    return regions.index.isin(idx)


def region_ids(df):
    """chrom:start-end identifiers, used to match regions between files."""
    return df["chromosome"].astype(str) + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regions", required=True, help="sorted candidate regions (BED3)")
    parser.add_argument("--peaks", nargs=4, required=True, metavar="MARK=BED", help="filtered BED3 peaks per mark")
    parser.add_argument("--bigwigs", nargs=4, required=True, metavar="MARK=BW")
    parser.add_argument("--counts", nargs=4, required=True, metavar="MARK=TXT", help="library size per mark (mapped reads, or bigwig pseudo-count)")
    parser.add_argument("--tss", required=True)
    parser.add_argument("--extra-regions", help="candidate regions overlapping the extra track peaks (adds Activity_intersect)")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--tmpdir", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    peaks = mark_paths(args.peaks, "peaks")
    bigwigs = mark_paths(args.bigwigs, "bigwigs")
    counts = mark_paths(args.counts, "counts")
    # signal is divided by (library size / 1e6) so marks are compared on the same scale
    scales = {m: int(open(p).read().strip()) / 1_000_000 for m, p in counts.items()}

    # pybedtools writes intermediate files here; removed at the end
    os.makedirs(args.tmpdir, exist_ok=True)
    pybedtools.set_tempdir(args.tmpdir)

    regions = read_bed3(args.regions)

    # step 1: score every region for every mark
    with mp.Pool(max(1, args.threads)) as pool:
        for m in MARKS:
            regions[f"{m}_auc"] = mark_auc(regions, peaks[m], bigwigs[m], scales[m], pool)
            print(f"{m}: AUC computed for {len(regions)} regions", flush=True)

    # step 2: regions without H3K4me1, H3K4me3 and CTCF signal cannot be classified
    no_signal = (regions["H3K4me1_auc"] == 0) & (regions["H3K4me3_auc"] == 0) & (regions["CTCF_auc"] == 0)
    print(f"skipping {no_signal.sum()} regions without H3K4me1/H3K4me3/CTCF signal", flush=True)
    df = regions[~no_signal].reset_index(drop=True)

    # step 3: rank marks within each region (1 = highest score); ties keep MARKS order
    ranks = df[[f"{m}_auc" for m in MARKS]].rank(axis=1, ascending=False, method="first")
    ranks.columns = [f"{m}_rank" for m in MARKS]
    df = pd.concat([df, ranks], axis=1)

    # step 4: classification
    df = assign_re(df)

    # step 5: position-only annotation, independent of the signal-based RE:
    # TSS overlap -> Promoter, else CTCF peak overlap -> CTCF, else Enhancer
    df["TSS_RE"] = np.select([overlaps(df, args.tss), overlaps(df, peaks["CTCF"])],
                             ["Promoter", "CTCF"], default="Enhancer")

    columns = ["chromosome", "start", "end", "RE", "TSS_RE", "Activity_H3K27ac"]
    # with an extra track: regions overlapping its peaks (computed by the extra_active_regions rule)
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
