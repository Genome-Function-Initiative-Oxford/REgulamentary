"""Normalise a peak/region file to a 3-column BED.

Accepted inputs (detected automatically):
  * LanceOtron output (header with 'overall_peak_score'): peaks below --threshold are dropped;
  * any headerless BED-like file (MACS3 narrowPeak/broadPeak, plain BED): used as is.
Only contigs starting with --chrom-prefix are kept (default 'chr'; '' keeps all).
"""
import argparse
import sys

import pandas as pd


def read_peaks(path, threshold, chrom_prefix="chr"):
    with open(path) as fh:
        first = fh.readline()
    if "overall_peak_score" in first.split("\t"):
        df = pd.read_csv(path, sep="\t", dtype={"chrom": str})
        df = df[df["overall_peak_score"] >= threshold]
        df = df[["chrom", "start", "end"]]
    else:
        df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], comment="#", dtype={0: str})
        df.columns = ["chrom", "start", "end"]
        df = df[~df["chrom"].str.startswith(("track", "browser"))]
    if chrom_prefix:
        df = df[df["chrom"].str.startswith(chrom_prefix)]
    return df.astype({"start": int, "end": int})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peaks", required=True)
    parser.add_argument("--threshold", type=float, default=0.5, help="LanceOtron overall_peak_score cut-off")
    parser.add_argument("--chrom-prefix", default="chr", help="keep only contigs with this prefix ('' keeps all)")
    parser.add_argument("--output", required=True, help="output BED3, or - for stdout")
    args = parser.parse_args()
    out = sys.stdout if args.output == "-" else args.output
    read_peaks(args.peaks, args.threshold, args.chrom_prefix).to_csv(out, sep="\t", header=False, index=False)
