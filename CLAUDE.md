# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

REgulamentary is a Snakemake pipeline for de novo genome-wide annotation of cis-regulatory elements (Enhancer, Promoter, CTCF, plus mixed Enhancer/CTCF and Promoter/CTCF) from ATAC + H3K4me1/H3K4me3/H3K27ac/CTCF data. There is no build step, linter or test suite. The notebooks and untracked folders at the repo root (`CHEERS4paper/`, `Granulopoiesis/`, `*.ipynb`, …) are downstream, paper-specific analyses, not part of the pipeline. The `v1` branch holds the previous pipeline and config format.

## Running

```bash
conda activate re            # mamba env create --file=envs/re.yml
snakemake --configfile=config/<name>.yaml --cores 8        # add -n for a dry run; --configfile is mandatory
```

Run from the repo root: rules call `scripts/...`, `blacklists/...` and `TSS/...` by relative path. `submit.sh` is the SLURM wrapper. To rerun one step, target its output, e.g. `<analysis_name>/CTCF/08_REgulamentary/mlv_REgulamentary.csv`.

## Configuration

`config/analysis.yaml` is the template; the Snakefile has no default config. It is validated against `config/schema/config.schema.yaml`, so new keys go in both. Each track under `samples:` (`ATAC` and the four marks) has `bam`, `bigwig` and `peaks`. `"none"` means unset. If `peaks` is `"none"`, the pipeline calls peaks with `peak_calling.caller`: `macs3` from the BAM, or `lanceotron` from the bigwig. `rules/common.smk` checks at parse time that whichever input is needed exists. The optional `extra:` track is enabled when its `bigwig` is set.

## Architecture

- `rules/common.smk` holds shared state: `MARKS`, the `GENOMES` preset table (blacklist, TSS, MACS3 `--gsize`; `resolve_genome()` applies `genome.*` overrides for custom genomes), `FOLDERS` (selected `region_sets` + `custom_regions` names), `TRACKS`, and the `raw_peaks()`/`filtered_peaks()` resolvers. `rules/00_peaks.smk` defines a single `call_peaks` rule, chosen by caller with an `if`/`else`.
- Shared, once-per-analysis outputs: `00_peaks/<track>/<track>_filtered.bed` and `00_read_count/<mark>.txt` (`samtools view -c -q 30`, used as reads/1e6 scaling). `scripts/01_filter_peaks.py` turns any peak or region file into BED3, keeping only contigs with `genome.chrom_prefix`. It auto-detects LanceOtron files from the `overall_peak_score` header and applies the threshold.
- Each later step runs once per region set: wildcard `{folder}` ∈ `FOLDERS` (built-in `ATAC`/`CTCF`/`merge` plus user `custom_regions`), output `<analysis>/<folder>/NN_step/`. Steps: union, blacklist removal, `multicov`, then sorting by H3K4me1 − H3K4me3 (01–04) → `computeMatrix` (05; `--sortRegions keep` is required because the metaplot joins rows by order) → optional extra-track overlap (06) → classifier (08) → metaplot (09).
- `scripts/03_mlv_regulatory_elements.py` is the core classifier. It does one pybedtools intersect per mark over all regions. Then it computes AUCs (trapezoid over pyBigWig values / scale) per piece in a per-chromosome process pool, and takes the mean per region. Regions with zero H3K4me1, H3K4me3 and CTCF are dropped. Marks are ranked per region and `assign_re()` applies the phase-1 then phase-2 rules; later assignments overwrite earlier ones. `TSS_RE` is a separate position-only label: TSS → Promoter, else CTCF peak → CTCF, else Enhancer.
- `scripts/04_metaplots.py` reads flank and bin size from the deepTools matrix header. It takes region IDs from `sorted_regions.mtx`.
