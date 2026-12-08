MATRIX_BIGWIGS = [config["samples"][m]["bigwig"] for m in MARKS] + ([EXTRA["bigwig"]] if HAS_EXTRA else [])
MATRIX_LABELS = MARKS + ([EXTRA_NAME] if HAS_EXTRA else [])


rule compute_matrix:
    input:
        bed=f"{OUT}/{{folder}}/04_sort_regions/sort_union.bed",
        bigwigs=MATRIX_BIGWIGS,
    output:
        matrix=f"{OUT}/{{folder}}/05_compute_matrix/matrix.mtx",
        readable=f"{OUT}/{{folder}}/05_compute_matrix/readable_matrix.mtx",
        regions=f"{OUT}/{{folder}}/05_compute_matrix/sorted_regions.mtx",
    params:
        labels=" ".join(MATRIX_LABELS),
        referencePoint=config["compute_matrix"]["referencePoint"],
        b=config["compute_matrix"]["b"],
        a=config["compute_matrix"]["a"],
    threads: 8
    shell:
        """
        computeMatrix reference-point --regionsFileName {input.bed} \
            --scoreFileName {input.bigwigs} \
            --samplesLabel {params.labels} \
            --outFileName {output.matrix} \
            --outFileNameMatrix {output.readable} \
            --outFileSortedRegions {output.regions} \
            --referencePoint {params.referencePoint} \
            -b {params.b} -a {params.a} \
            --sortRegions keep \
            --numberOfProcessors {threads} \
            --missingDataAsZero
        """
