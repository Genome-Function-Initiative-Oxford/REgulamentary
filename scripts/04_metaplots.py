"""Profiles and heatmaps of the four marks around each region, split by REgulamentary class.

Inputs are the computeMatrix outputs (signal per bin around each region, and the regions in the same
row order) and the REgulamentary table. Outputs:
  * metaplot_re.pdf: one column per mark; top row = mean profile per RE class, then one heatmap per
    class (row height proportional to the number of regions in the class);
  * matrix.csv: the signal matrix of the classified regions, indexed by region id, with the RE and
    activity annotations appended (e.g. for custom plots in custom_metaplot.ipynb).
"""
import argparse
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.preprocessing import MinMaxScaler

sns.set_style("white")
MARKS = ["H3K4me1", "H3K4me3", "H3K27ac", "CTCF"]


def read_matrix(path, labels):
    """Read a deepTools --outFileNameMatrix table.

    Layout: a '#genes' line, a '#downstream:..  upstream:..  bin size:..' line, a header line, then
    one row per region with n_bins values for each track, tracks in --scoreFileName order. Columns
    are renamed <label>.<bin> (1-based); flanks and bin size are returned for the axis labels.
    """
    with open(path) as fh:
        fh.readline()
        meta = dict(re.findall(r"([\w ]+):(\d+)", fh.readline()))
    values = pd.read_csv(path, sep="\t", header=None, skiprows=3).fillna(0)
    n_bins = values.shape[1] // len(labels)
    if n_bins * len(labels) != values.shape[1]:
        raise SystemExit(f"{path}: {values.shape[1]} columns is not a multiple of {len(labels)} tracks")
    values.columns = [f"{label}.{i}" for label in labels for i in range(1, n_bins + 1)]
    upstream, downstream, bin_size = int(meta["upstream"]), int(meta["downstream"]), int(meta["bin size"])
    return values, n_bins, upstream, downstream, bin_size


def kb(bp):
    """Format a distance in bp as kb for axis labels (2000 -> '2kb')."""
    return f"{bp / 1000:g}kb"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", required=True, help="computeMatrix --outFileNameMatrix")
    parser.add_argument("--regions", required=True, help="computeMatrix --outFileSortedRegions")
    parser.add_argument("--re", required=True, help="REgulamentary output table")
    parser.add_argument("--labels", nargs="+", required=True, help="track labels in matrix order")
    parser.add_argument("--title", default="")
    parser.add_argument("--upper-threshold", default="auto", help="'auto' or a number to cap the colour scale")
    parser.add_argument("--out-matrix", required=True)
    parser.add_argument("--out-pdf", required=True)
    args = parser.parse_args()

    matrix, n_bins, upstream, downstream, bin_size = read_matrix(args.matrix, args.labels)
    # region ids come from computeMatrix's own region list, so rows and ids always match
    regions = pd.read_csv(args.regions, sep="\t", usecols=[0, 1, 2], dtype={0: str})
    regions.columns = ["chromosome", "start", "end"]
    if len(regions) != len(matrix):
        raise SystemExit(f"{args.regions} has {len(regions)} regions but the matrix has {len(matrix)} rows")
    matrix.index = regions["chromosome"] + ":" + regions["start"].astype(str) + "-" + regions["end"].astype(str)
    matrix.index.name = "region"

    re_table = pd.read_csv(args.re, sep="\t", dtype={"chromosome": str})
    re_table.index = re_table["chromosome"] + ":" + re_table["start"].astype(str) + "-" + re_table["end"].astype(str)
    annotations = [c for c in ["RE", "Activity_H3K27ac", "Activity_intersect"] if c in re_table.columns]

    # keep only classified regions (the classifier drops regions without signal) and add their labels
    matrix = matrix[matrix.index.isin(re_table.index)]
    matrix = matrix.join(re_table[annotations])

    mark_cols = {m: [f"{m}.{i}" for i in range(1, n_bins + 1)] for m in MARKS}
    all_mark_cols = sum(mark_cols.values(), [])

    # colour/profile cap: "auto" = the smallest of the four marks' maxima, so no mark saturates the scale
    if args.upper_threshold == "auto":
        vmax = min(matrix[cols].values.max() for cols in mark_cols.values())
    else:
        vmax = float(args.upper_threshold)
    capped = matrix[all_mark_cols].clip(upper=vmax)

    # RE classes from largest to smallest; heatmap heights scaled to 0-10 by class size
    classes = matrix["RE"].value_counts()
    sizes = np.array(classes.tolist() + [0, len(matrix)]).reshape(-1, 1)
    ratio = MinMaxScaler(feature_range=(0, 10)).fit_transform(sizes)[:-2, 0]

    fig, axs = plt.subplots(1 + len(classes), 4, figsize=(15, 20), gridspec_kw={"height_ratios": [1] + list(ratio)},
                            squeeze=False)

    # top row: mean profile of each class, one line per class
    for clus in classes.index:
        subset = capped[matrix["RE"] == clus]
        for j, m in enumerate(MARKS):
            sns.lineplot(x=np.arange(n_bins), y=subset[mark_cols[m]].mean(axis=0).values, ax=axs[0, j],
                         label=clus, legend=False)

    handles, labels = axs[0, 3].get_legend_handles_labels()
    fig.legend(handles, labels, loc="center", ncol=len(classes), frameon=False, bbox_to_anchor=(0.5, 0.91))
    for j, m in enumerate(MARKS):
        axs[0, j].set_title(m)

    # one heatmap row per class (regions keep the H3K4me1 - H3K4me3 order within each class)
    image = None
    for i, clus in enumerate(classes.index, start=1):
        subset = capped[matrix["RE"] == clus]
        for j, m in enumerate(MARKS):
            image = axs[i, j].imshow(subset[mark_cols[m]], interpolation="bilinear", cmap="Spectral", aspect="auto",
                                     origin="upper", vmin=0, vmax=vmax)
        axs[i, 0].set_ylabel(clus, rotation=30, labelpad=40)

    for ax in axs.flat:
        ax.tick_params(axis="both", which="both", length=0)
        ax.set_yticklabels([])
        ax.set_xticks([])

    # x axis on the bottom row only: -upstream, reference point, +downstream
    centre = upstream / bin_size
    for ax in axs[-1]:
        ax.set_xticks([0, centre, n_bins - 1])
        ax.set_xticklabels([f"-{kb(upstream)}", "center", f"+{kb(downstream)}"])

    fig.suptitle(args.title, y=0.94)
    plt.subplots_adjust(hspace=0.025)
    cbar_ax = fig.add_axes([0.925, 0.109, 0.025, 0.7])
    fig.colorbar(image, cax=cbar_ax)
    fig.savefig(args.out_pdf, bbox_inches="tight")

    matrix.to_csv(args.out_matrix, sep="\t")


if __name__ == "__main__":
    main()
