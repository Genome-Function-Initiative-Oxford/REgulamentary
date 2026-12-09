if CALLER == "macs3":

    rule call_peaks:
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
    input:
        lambda wc: config["samples"][wc.track]["bam"],
    output:
        f"{OUT}/00_read_count/{{track}}.txt",
    threads: 4
    shell:
        "samtools view -c -q 30 -@ {threads} {input} > {output}"
