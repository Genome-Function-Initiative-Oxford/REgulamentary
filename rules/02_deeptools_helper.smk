# Step 05: signal matrices around each candidate region, used for the metaplots.
#
#   <analysis>/<folder>/05_compute_matrix/matrix.mtx           deepTools matrix (for plotHeatmap etc.)
#   <analysis>/<folder>/05_compute_matrix/readable_matrix.mtx  same values as a table (read by the metaplot)
#   <analysis>/<folder>/05_compute_matrix/sorted_regions.mtx   regions in matrix row order

# the four marks, plus the extra track if configured; labels name the matrix columns (<label>.<bin>)
# (ZEN-normalised bigwigs with normalisation: zen)
MATRIX_BIGWIGS = [signal_bigwig(m) for m in MARKS] + ([signal_bigwig(EXTRA_NAME)] if HAS_EXTRA else [])
MATRIX_LABELS = MARKS + ([EXTRA_NAME] if HAS_EXTRA else [])


rule compute_matrix:
    """deepTools computeMatrix reference-point over all bigwigs.

    Flanks (-b/-a) and the reference point come from compute_matrix in the config; bins are the
    deepTools default (10 bp). --sortRegions keep is fixed on purpose: it preserves the
    H3K4me1 - H3K4me3 order from sort_regions, and the metaplot script relies on rows matching
    sorted_regions.mtx. Regions without signal get 0 (--missingDataAsZero).
    """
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
