rule union_peaks:
    input:
        atac=filtered_peaks("ATAC"),
        ctcf=filtered_peaks("CTCF"),
    output:
        atac=f"{OUT}/ATAC/01_union_peaks/union_peaks.bed",
        ctcf=f"{OUT}/CTCF/01_union_peaks/union_peaks.bed",
        merged=f"{OUT}/merge/01_union_peaks/union_peaks.bed",
    shell:
        """
        cp {input.atac} {output.atac}
        cp {input.ctcf} {output.ctcf}
        cat {input.atac} {input.ctcf} | bedtools sort | bedtools merge > {output.merged}
        """


rule remove_blacklist:
    input:
        bed=f"{OUT}/{{folder}}/01_union_peaks/union_peaks.bed",
        blacklist=GENOME["blacklist"],
    output:
        f"{OUT}/{{folder}}/02_blacklist_removed/union_peaks.bed",
    shell:
        "bedtools intersect -a {input.bed} -b {input.blacklist} -v | cut -f1-3 > {output}"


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
