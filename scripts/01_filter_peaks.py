"""Normalise a peak file to a 3-column BED restricted to 'chr*' contigs.

Accepted inputs (detected automatically):
  * LanceOtron output (header with 'overall_peak_score'): peaks below --threshold are dropped;
  * any headerless BED-like file (MACS3 narrowPeak/broadPeak, plain BED): used as is.
"""
import argparse

import pandas as pd


def read_peaks(path, threshold):
    with open(path) as fh:
        first = fh.readline()
    if "overall_peak_score" in first.split("\t"):
        df = pd.read_csv(path, sep="\t")
        df = df[df["overall_peak_score"] >= threshold]
        df = df[["chrom", "start", "end"]]
    else:
        df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], comment="#")
        df.columns = ["chrom", "start", "end"]
        df = df[~df["chrom"].astype(str).str.startswith(("track", "browser"))]
    df = df[df["chrom"].astype(str).str.startswith("chr")]
    return df.astype({"start": int, "end": int})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--peaks", required=True)
    parser.add_argument("--threshold", type=float, default=0.5, help="LanceOtron overall_peak_score cut-off")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    read_peaks(args.peaks, args.threshold).to_csv(args.output, sep="\t", header=False, index=False)
