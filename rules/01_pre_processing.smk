rule single_peak_set:
    """ATAC or CTCF peaks used directly as candidate regions."""
    input:
        lambda wc: filtered_peaks(wc.folder),
    output:
        f"{OUT}/{{folder}}/01_union_peaks/union_peaks.bed",
    wildcard_constraints:
        folder="ATAC|CTCF",
    shell:
        "cp {input} {output}"


rule merge_peak_sets:
    input:
        atac=filtered_peaks("ATAC"),
        ctcf=filtered_peaks("CTCF"),
    output:
        f"{OUT}/merge/01_union_peaks/union_peaks.bed",
    shell:
        "cat {input.atac} {input.ctcf} | bedtools sort | bedtools merge > {output}"


if CUSTOM_REGIONS:

    rule custom_regions:
        """User regions of interest, as given (deduplicated, contigs filtered by genome.chrom_prefix)."""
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


rule multicoverages:
    input:
        bed=f"{OUT}/{{folder}}/02_blacklist_removed/union_peaks.bed",
        bam1=config["samples"]["H3K4me1"]["bam"],
        bam2=config["samples"]["H3K4me3"]["bam"],
    output:
        f"{OUT}/{{folder}}/03_multicov/multicov.bed",
    shell:
        "bedtools multicov -bams {input.bam1} {input.bam2} -bed {input.bed} > {output}"


rule sort_regions:
    input:
        f"{OUT}/{{folder}}/03_multicov/multicov.bed",
    output:
        f"{OUT}/{{folder}}/04_sort_regions/sort_union.bed",
    run:
        import pandas as pd

        cov = pd.read_csv(input[0], sep="\t", header=None, names=["chr", "start", "end", "H3K4me1", "H3K4me3"])
        cov["diff"] = cov["H3K4me1"] - cov["H3K4me3"]
        cov = cov.sort_values(by="diff", ascending=False).dropna()
        cov = cov.astype({"start": int, "end": int})
        cov[["chr", "start", "end"]].to_csv(output[0], sep="\t", header=False, index=False)
