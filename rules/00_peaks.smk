# Step 00: peaks and normalisation factors, computed once per analysis and shared by all region sets.
#
#   <analysis>/00_peaks/<track>/<track>_called_peaks.bed   peaks called here (only for tracks without peaks)
#   <analysis>/00_peaks/<track>/<track>_filtered.bed       BED3 peaks used downstream (all tracks)
#   <analysis>/00_normalisation/<mark>.txt                  library size per mark, for signal scaling
#   <analysis>/00_normalisation/zen/<track>.bw              ZEN-normalised bigwig (normalisation: zen only)
#
# <track> is ATAC, one of the four marks, or the extra track name.

# Only one peak caller rule is defined, depending on peak_calling.caller and input_mode.
if CALLER == "macs3" and INPUT_MODE == "bam":

    rule call_peaks:
        """Call peaks from the track's BAM with MACS3 (input_mode: bam).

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

elif CALLER == "macs3":

    rule call_peaks:
        """Call peaks from the track's bigwig with MACS3 bdgpeakcall (input_mode: bigwig).

        MACS3 cannot read bigwigs, so the bigwig is first turned into a bedGraph of fold-enrichment
        over the genome-wide mean signal (scripts/02_bigwig_to_bedgraph.py). Regions at or above
        peak_calling.macs3_bigwig_fold are called as peaks; peak_calling.macs3_bigwig_params sets the
        other bdgpeakcall options (minimum length -l, maximum gap -g). Using fold over the mean makes
        the cutoff independent of how the bigwig was normalised (raw, CPM, RPKM, RPGC ...).
        """
        input:
            lambda wc: calling_input(wc.track),
        output:
            f"{OUT}/00_peaks/{{track}}/{{track}}_called_peaks.bed",
        params:
            outdir=f"{OUT}/00_peaks/{{track}}/macs3",
            fold=config["peak_calling"]["macs3_bigwig_fold"],
            extra=config["peak_calling"]["macs3_bigwig_params"],
            prefix=GENOME["chrom_prefix"],
        log:
            f"{OUT}/logs/call_peaks_{{track}}.log",
        shell:
            """
            mkdir -p {params.outdir}
            python scripts/02_bigwig_to_bedgraph.py --bigwig {input} --min-fold {params.fold} \
                --chrom-prefix {params.prefix:q} --output {params.outdir}/fold_enrichment.bdg > {log} 2>&1
            macs3 bdgpeakcall -i {params.outdir}/fold_enrichment.bdg -c {params.fold} {params.extra} \
                -o {params.outdir}/{wildcards.track}_peaks.narrowPeak >> {log} 2>&1
            grep -v '^track' {params.outdir}/{wildcards.track}_peaks.narrowPeak > {output}
            rm {params.outdir}/fold_enrichment.bdg
            """

else:

    rule call_peaks:
        """Call peaks from the track's bigwig with LanceOtron (either input_mode).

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


# Library size per mark: the classifier divides each mark's signal by (library size / 1e6), so
# that marks are compared on the same scale when they are ranked. Defined by `normalisation`.
if NORMALISATION == "reads":

    rule library_size:
        """Reads with MAPQ >= 30 in the mark's BAM (for bigwigs of raw, un-normalised coverage)."""
        input:
            lambda wc: config["samples"][wc.track]["bam"],
        output:
            f"{OUT}/00_normalisation/{{track}}.txt",
        threads: 4
        shell:
            "samtools view -c -q 30 -@ {threads} {input} > {output}"

elif NORMALISATION == "bigwig_total":

    rule library_size:
        """Pseudo read count from the bigwig: total signal / 1000 (no BAM needed).

        The total (sum of value x bases over the whole bigwig) is read from the bigwig header.
        Dividing by it removes any difference in scale between the marks' bigwigs, whether they
        are raw coverage or already normalised (CPM, RPKM, RPGC ...).
        """
        input:
            lambda wc: config["samples"][wc.track]["bigwig"],
        output:
            f"{OUT}/00_normalisation/{{track}}.txt",
        shell:
            """
            python -c "import pyBigWig; print(int(pyBigWig.open('{input}').header()['sumData'] / 1000))" > {output}
            """

else:

    rule library_size:
        """No scaling (none, or zen whose bigwigs are already comparable): library size 1e6 = factor 1."""
        output:
            f"{OUT}/00_normalisation/{{track}}.txt",
        shell:
            "echo 1000000 > {output}"


# ZEN (Zone Equalisation Normalisation), as in the group's upstream pipelines: the marks (and the extra
# track) are measured on ZEN-normalised bigwigs instead of the given ones. Peaks are still called on
# the original BAM/bigwig.
if ZEN:

    rule raw_coverage:
        """Un-normalised coverage bigwig from the BAM, the input ZEN expects (input_mode: bam).

        Paired-end reads (detected from the BAM flags) are extended to the fragment (--extendReads).
        Bin size and other bamCoverage options: zen.bam_coverage_params.
        """
        input:
            bam=lambda wc: TRACKS[wc.track]["bam"],
        output:
            temp(f"{OUT}/00_normalisation/zen/raw/{{track}}.bw"),
        params:
            extra=config.get("zen", {}).get("bam_coverage_params", "--binSize 1"),
        threads: 4
        log:
            f"{OUT}/logs/raw_coverage_{{track}}.log",
        shell:
            """
            paired=$( (samtools view -f 1 {input.bam} || true) | head -n 1 | wc -l )
            extend=$( [ "$paired" -gt 0 ] && echo --extendReads || true )
            bamCoverage -b {input.bam} -o {output} -p {threads} $extend {params.extra} 2> {log}
            """

    rule zen_normalisation:
        """ZEN-normalise the track's un-normalised bigwig (scripts/05_zen_normalise.py).

        In bam mode the bigwig comes from rule raw_coverage; in bigwig mode it is the given bigwig,
        which should then be raw coverage. The genome blacklist (if any) is masked. ZEN's working
        folder (smoothed signal, zones, statistics) is removed once the bigwig is written.
        """
        input:
            lambda wc: f"{OUT}/00_normalisation/zen/raw/{wc.track}.bw" if zen_source(wc.track) == "bam"
            else TRACKS[wc.track]["bigwig"],
        output:
            f"{OUT}/00_normalisation/zen/{{track}}.bw",
        params:
            workdir=f"{OUT}/00_normalisation/zen/work_{{track}}",
            blacklist=GENOME["blacklist"] or "",
            prefix=GENOME["chrom_prefix"],
        # about 7 GB for a whole-genome track; more than 4 cores barely speed ZEN up
        threads: 4
        resources:
            mem_mb=16000,
        log:
            f"{OUT}/logs/zen_normalisation_{{track}}.log",
        shell:
            """
            rm -rf {params.workdir}
            python scripts/05_zen_normalise.py --bigwig {input} --output {output} --workdir {params.workdir} \
                --blacklist {params.blacklist:q} --chrom-prefix {params.prefix:q} --cores {threads} > {log} 2>&1
            rm -rf {params.workdir}
            """
