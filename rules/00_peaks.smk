# Step 00: peaks and read counts, computed once per analysis and shared by all region sets.
#
#   <analysis>/00_peaks/<track>/<track>_called_peaks.bed   peaks called here (only for tracks without peaks)
#   <analysis>/00_peaks/<track>/<track>_filtered.bed       BED3 peaks used downstream (all tracks)
#   <analysis>/00_read_count/<mark>.txt                     mapped reads per mark, for signal scaling
#
# <track> is ATAC, one of the four marks, or the extra track name.

# Only one peak caller rule is defined, depending on peak_calling.caller.
if CALLER == "macs3":

    rule call_peaks:
        """Call peaks from the track's BAM with MACS3.

        --gsize comes from the genome preset (hs, mm, dm, ce) or genome.gsize; any other MACS3
        option (format, q-value, --broad, --call-summits ...) is set with peak_calling.macs3_params.
        The narrowPeak file is used as the track's peaks; the other MACS3 outputs stay in macs3/.
        """
        input:
            lambda wc: calling_input(wc.track),
        output:
            f"{OUT}/00_peaks/{{track}}/{{track}}_called_peaks.bed",
        params:
            outdir=f"{OUT}/00_peaks/{{track}}/macs3",
            gsize=GENOME["gsize"],
            extra=config["peak_calling"]["macs3_params"],
        log:
            f"{OUT}/logs/call_peaks_{{track}}.log",
        shell:
            """
            macs3 callpeak --treatment {input} --name {wildcards.track} --outdir {params.outdir} \
                --gsize {params.gsize} {params.extra} 2> {log}
            cp {params.outdir}/{wildcards.track}_peaks.narrowPeak {output}
            """

else:

    rule call_peaks:
        """Call peaks from the track's bigwig with LanceOtron.

        LanceOtron names its output <bigwig name>_L-tron.bed; it is copied to the standard path and
        later filtered on overall_peak_score (peak_calling.lanceotron_threshold) by filter_peaks.
        """
        input:
            lambda wc: calling_input(wc.track),
        output:
            f"{OUT}/00_peaks/{{track}}/{{track}}_called_peaks.bed",
        params:
            outdir=f"{OUT}/00_peaks/{{track}}/lanceotron",
            called=lambda wc: os.path.basename(calling_input(wc.track)).rsplit(".", 1)[0] + "_L-tron.bed",
        log:
            f"{OUT}/logs/call_peaks_{{track}}.log",
        shell:
            """
            mkdir -p {params.outdir}
            lanceotron callPeaks {input} -f {params.outdir}/ > {log} 2>&1
            cp {params.outdir}/{params.called} {output}
            """


rule filter_peaks:
    """Normalise the track's peaks (given in the config or called above) to a BED3 file.

    LanceOtron files are recognised by their header and filtered on overall_peak_score; other
    formats (narrowPeak, broadPeak, BED) are kept as they are. Only contigs starting with
    genome.chrom_prefix ("chr" by default; "" keeps all) are kept.
    """
    input:
        lambda wc: raw_peaks(wc.track),
    output:
        f"{OUT}/00_peaks/{{track}}/{{track}}_filtered.bed",
    params:
        threshold=config["peak_calling"]["lanceotron_threshold"],
        prefix=GENOME["chrom_prefix"],
    shell:
        """
        python scripts/01_filter_peaks.py --peaks {input} --threshold {params.threshold} \
            --chrom-prefix {params.prefix:q} --output {output}
        """


rule read_count:
    """Count reads with MAPQ >= 30 in each mark's BAM.

    The classifier divides each bigwig signal by (reads / 1e6), so that marks sequenced at different
    depths can be compared when ranking them. One file per mark avoids any dependency on file order.
    """
    input:
        lambda wc: config["samples"][wc.track]["bam"],
    output:
        f"{OUT}/00_read_count/{{track}}.txt",
    threads: 4
    shell:
        "samtools view -c -q 30 -@ {threads} {input} > {output}"
