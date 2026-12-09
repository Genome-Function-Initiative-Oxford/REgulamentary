# Steps 01-04: build each candidate region set and order its regions.
#
#   <analysis>/<folder>/01_union_peaks/union_peaks.bed        candidate regions
#   <analysis>/<folder>/02_blacklist_removed/union_peaks.bed  minus blacklisted regions
#   <analysis>/<folder>/03_multicov/multicov.bed              + H3K4me1 / H3K4me3 reads (bam) or signal (bigwig)
#   <analysis>/<folder>/04_sort_regions/sort_union.bed        sorted by H3K4me1 - H3K4me3
#
# <folder> is ATAC, CTCF, merge (see region_sets) or a custom_regions name.


rule single_peak_set:
    """ATAC or CTCF peaks used directly as candidate regions (overlapping peaks are not merged)."""
    input:
        lambda wc: filtered_peaks(wc.folder),
    output:
        f"{OUT}/{{folder}}/01_union_peaks/union_peaks.bed",
    wildcard_constraints:
        folder="ATAC|CTCF",
    shell:
        "cp {input} {output}"


rule merge_peak_sets:
    """Union of ATAC and CTCF peaks: overlapping or adjacent peaks are merged into one region."""
    input:
        atac=filtered_peaks("ATAC"),
        ctcf=filtered_peaks("CTCF"),
    output:
        f"{OUT}/merge/01_union_peaks/union_peaks.bed",
    shell:
        "cat {input.atac} {input.ctcf} | bedtools sort | bedtools merge > {output}"


if CUSTOM_REGIONS:

    rule custom_regions:
        """User regions of interest from custom_regions, kept as given.

        Only the first three columns are used; exact duplicates are removed and contigs are filtered
        by genome.chrom_prefix. Regions are not merged, so each input region gets its own annotation
        (threshold 0 only matters if a LanceOtron file is given as regions).
        """
        input:
            lambda wc: CUSTOM_REGIONS[wc.folder],
        output:
            f"{OUT}/{{folder}}/01_union_peaks/union_peaks.bed",
        wildcard_constraints:
            folder="|".join(CUSTOM_REGIONS),
        params:
            prefix=GENOME["chrom_prefix"],
        shell:
            """
            python scripts/01_filter_peaks.py --peaks {input} --threshold 0 --chrom-prefix {params.prefix:q} --output - \
                | sort -k1,1 -k2,2n -u > {output}
            """


rule remove_blacklist:
    """Drop regions overlapping the genome blacklist (skipped if genome.blacklist is "none")."""
    input:
        bed=f"{OUT}/{{folder}}/01_union_peaks/union_peaks.bed",
        blacklist=[GENOME["blacklist"]] if GENOME["blacklist"] else [],
    output:
        f"{OUT}/{{folder}}/02_blacklist_removed/union_peaks.bed",
    run:
        if input.blacklist:
            shell("bedtools intersect -a {input.bed} -b {input.blacklist} -v | cut -f1-3 > {output}")
        else:
            shell("cut -f1-3 {input.bed} > {output}")


if INPUT_MODE == "bam":

    rule multicoverages:
        """Count H3K4me1 and H3K4me3 reads in each region (columns 4 and 5), used only for sorting."""
        input:
            bed=f"{OUT}/{{folder}}/02_blacklist_removed/union_peaks.bed",
            bam1=config["samples"]["H3K4me1"]["bam"],
            bam2=config["samples"]["H3K4me3"]["bam"],
        output:
            f"{OUT}/{{folder}}/03_multicov/multicov.bed",
        shell:
            "bedtools multicov -bams {input.bam1} {input.bam2} -bed {input.bed} > {output}"

else:

    rule multicoverages:
        """Mean H3K4me1 and H3K4me3 bigwig signal in each region (columns 4 and 5), used only for sorting.

        deepTools multiBigwigSummary in BED-file mode; the header line is removed and the .npz
        output (required by the tool) is not kept.
        """
        input:
            bed=f"{OUT}/{{folder}}/02_blacklist_removed/union_peaks.bed",
            bw1=config["samples"]["H3K4me1"]["bigwig"],
            bw2=config["samples"]["H3K4me3"]["bigwig"],
        output:
            f"{OUT}/{{folder}}/03_multicov/multicov.bed",
        params:
            npz=f"{OUT}/{{folder}}/03_multicov/multicov.npz",
        threads: 4
        shell:
            """
            multiBigwigSummary BED-file --bwfiles {input.bw1} {input.bw2} --labels H3K4me1 H3K4me3                 --BED {input.bed} --outRawCounts {output}.tmp -o {params.npz} --numberOfProcessors {threads}
            grep -v '^#' {output}.tmp > {output}
            rm {output}.tmp {params.npz}
            """


rule sort_regions:
    """Order regions from most H3K4me1-biased (enhancer-like) to most H3K4me3-biased (promoter-like).

    This order is kept by computeMatrix (--sortRegions keep), so heatmaps read from enhancer-like
    at the top to promoter-like at the bottom. It does not affect the classification.
    """
    input:
        f"{OUT}/{{folder}}/03_multicov/multicov.bed",
    output:
        f"{OUT}/{{folder}}/04_sort_regions/sort_union.bed",
    run:
        import pandas as pd

        cov = pd.read_csv(input[0], sep="\t", header=None, names=["chr", "start", "end", "H3K4me1", "H3K4me3"])
        # bigwig mode: regions without bigwig data have NaN signal; count them as 0
        cov[["H3K4me1", "H3K4me3"]] = cov[["H3K4me1", "H3K4me3"]].fillna(0)
        cov["diff"] = cov["H3K4me1"] - cov["H3K4me3"]
        cov = cov.sort_values(by="diff", ascending=False)
        cov = cov.astype({"start": int, "end": int})
        cov[["chr", "start", "end"]].to_csv(output[0], sep="\t", header=False, index=False)
