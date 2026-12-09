"""Convert a bigwig into a fold-enrichment bedGraph for `macs3 bdgpeakcall`.

MACS3 cannot read bigwigs, and bdgpeakcall needs a cutoff on the bedGraph values. To make one cutoff
meaningful for any bigwig (raw coverage, CPM, RPKM, RPGC ...), every value is divided by the
genome-wide mean signal (total signal from the bigwig header / total chromosome length), so the
bedGraph holds fold-enrichment over the genome average.

Intervals below --min-fold are written as merged runs of 0: with --min-fold equal to the bdgpeakcall
cutoff the peaks are identical to converting every bigwig interval, at a fraction of the file size.
Contigs are filtered with --chrom-prefix.
"""
import argparse

import numpy as np
import pyBigWig

CHUNK = 10_000_000  # bp read at a time, to keep memory low


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bigwig", required=True)
    parser.add_argument("--min-fold", type=float, required=True, help="write only intervals with fold >= this")
    parser.add_argument("--chrom-prefix", default="chr", help="keep only contigs with this prefix ('' keeps all)")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    bw = pyBigWig.open(args.bigwig)
    chroms = bw.chroms()
    mean = bw.header()["sumData"] / sum(chroms.values())
    if mean <= 0:
        raise SystemExit(f"{args.bigwig} has no signal")
    threshold = args.min_fold * mean
    print(f"genome-wide mean signal {mean:.6g}; writing intervals with signal >= {threshold:.6g}")

    with open(args.output, "w") as out:
        for chrom, length in chroms.items():
            if not chrom.startswith(args.chrom_prefix):
                continue
            # MACS3 reads a bedGraph as a continuous track (a gap does not mean 0), so each chromosome
            # is covered end to end: kept intervals with their fold, everything else as merged 0 runs
            zero_from = 0
            for start in range(0, length, CHUNK):
                end = min(start + CHUNK, length)
                intervals = bw.intervals(chrom, start, end)
                if not intervals:
                    continue
                iv = np.array(intervals)
                # intervals overlapping the chunk edges are returned whole: clip them to the chunk
                iv[:, 0] = np.maximum(iv[:, 0], start)
                iv[:, 1] = np.minimum(iv[:, 1], end)
                for s, e, v in iv[iv[:, 2] >= threshold]:
                    s, e = int(s), int(e)
                    if s > zero_from:
                        out.write(f"{chrom}\t{zero_from}\t{s}\t0\n")
                    out.write(f"{chrom}\t{s}\t{e}\t{v / mean:.4g}\n")
                    zero_from = e
            if zero_from < length:
                out.write(f"{chrom}\t{zero_from}\t{length}\t0\n")
    bw.close()


if __name__ == "__main__":
    main()
