# Steps 06-09: classification and plots.
#
#   <analysis>/<folder>/06_active_elements/extra_active_regions.bed  (only with an extra track)
#   <analysis>/<folder>/08_REgulamentary/mlv_REgulamentary.csv       main result, one row per region
#   <analysis>/<folder>/09_metaplot/metaplot_re.pdf, matrix.csv      profiles/heatmaps per RE class


rule extra_active_regions:
    """Candidate regions overlapping at least one peak of the optional extra track.

    The classifier labels these regions "Active" in the Activity_intersect column.
    """
    input:
        regions=f"{OUT}/{{folder}}/04_sort_regions/sort_union.bed",
        peaks=lambda wc: filtered_peaks(EXTRA_NAME),
    output:
        f"{OUT}/{{folder}}/06_active_elements/extra_active_regions.bed",
    shell:
        "bedtools intersect -a {input.regions} -b {input.peaks} -u > {output}"


rule regulamentary:
    """Core REgulamentary classification (scripts/03_mlv_regulatory_elements.py).

    For each region and mark: integrated signal (AUC) over the mark's peaks inside the region,
    scaled by the mark's library size (see normalisation); marks are then ranked per region and rules on the ranks
    assign Enhancer / Promoter / CTCF / Enhancer/CTCF / Promoter/CTCF. See the script for the rules.
    Per-mark inputs are passed as MARK=path so the script never depends on argument order.
    """
    input:
        regions=f"{OUT}/{{folder}}/04_sort_regions/sort_union.bed",
        peaks=[filtered_peaks(m) for m in MARKS],
        bigwigs=[config["samples"][m]["bigwig"] for m in MARKS],
        counts=[f"{OUT}/00_normalisation/{m}.txt" for m in MARKS],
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
    """Mean profiles and heatmaps of the four marks for each RE class (scripts/04_metaplots.py).

    matrix.csv is the computeMatrix table restricted to classified regions, with region ids
    as first column and the RE / activity annotations as last columns (for custom plots).
    """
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
