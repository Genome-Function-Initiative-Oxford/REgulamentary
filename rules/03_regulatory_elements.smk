rule extra_active_regions:
    """Candidate regions overlapping peaks of the optional extra track."""
    input:
        regions=f"{OUT}/{{folder}}/04_sort_regions/sort_union.bed",
        peaks=lambda wc: filtered_peaks(EXTRA_NAME),
    output:
        f"{OUT}/{{folder}}/06_active_elements/extra_active_regions.bed",
    shell:
        "bedtools intersect -a {input.regions} -b {input.peaks} -u > {output}"


rule regulamentary:
    input:
        regions=f"{OUT}/{{folder}}/04_sort_regions/sort_union.bed",
        peaks=[filtered_peaks(m) for m in MARKS],
        bigwigs=[config["samples"][m]["bigwig"] for m in MARKS],
        counts=[f"{OUT}/00_read_count/{m}.txt" for m in MARKS],
        tss=GENOME["tss"],
        extra=lambda wc: [f"{OUT}/{wc.folder}/06_active_elements/extra_active_regions.bed"] if HAS_EXTRA else [],
    output:
        f"{OUT}/{{folder}}/08_REgulamentary/mlv_REgulamentary.csv",
    params:
        peaks=lambda wc, input: " ".join(f"{m}={p}" for m, p in zip(MARKS, input.peaks)),
        bigwigs=lambda wc, input: " ".join(f"{m}={p}" for m, p in zip(MARKS, input.bigwigs)),
        counts=lambda wc, input: " ".join(f"{m}={p}" for m, p in zip(MARKS, input.counts)),
        extra=lambda wc, input: f"--extra-regions {input.extra}" if HAS_EXTRA else "",
        tmpdir=f"{OUT}/{{folder}}/tmp_pybedtools",
    threads: 8
    log:
        f"{OUT}/logs/regulamentary_{{folder}}.log",
    shell:
        """
        python scripts/03_mlv_regulatory_elements.py \
            --regions {input.regions} \
            --peaks {params.peaks} \
            --bigwigs {params.bigwigs} \
            --counts {params.counts} \
            --tss {input.tss} \
            {params.extra} \
            --threads {threads} \
            --tmpdir {params.tmpdir} \
            --output {output} > {log} 2>&1
        """


rule metaplot:
    input:
        re=f"{OUT}/{{folder}}/08_REgulamentary/mlv_REgulamentary.csv",
        matrix=f"{OUT}/{{folder}}/05_compute_matrix/readable_matrix.mtx",
        regions=f"{OUT}/{{folder}}/05_compute_matrix/sorted_regions.mtx",
    output:
        matrix=f"{OUT}/{{folder}}/09_metaplot/matrix.csv",
        pdf=f"{OUT}/{{folder}}/09_metaplot/metaplot_re.pdf",
    params:
        labels=" ".join(MATRIX_LABELS),
        title=config["metaplot"]["title"],
        upper_threshold=config["metaplot"]["upper_threshold"],
    shell:
        """
        python scripts/04_metaplots.py \
            --matrix {input.matrix} \
            --regions {input.regions} \
            --re {input.re} \
            --labels {params.labels} \
            --title {params.title:q} \
            --upper-threshold {params.upper_threshold} \
            --out-matrix {output.matrix} \
            --out-pdf {output.pdf}
        """
