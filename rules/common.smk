# Shared configuration logic, included first by the Snakefile.
# Everything here runs when the workflow is parsed (before any job starts): it resolves the genome,
# the region sets to annotate and the tracks that need peaks, and stops early with a clear message
# if the config is missing something.

import os
import re

# the four marks used by the classifier, in the order used throughout the pipeline
MARKS = ["H3K4me1", "H3K4me3", "H3K27ac", "CTCF"]
# built-in candidate region sets: ATAC peaks, CTCF peaks, and their merged union
BUILTIN_SETS = ["ATAC", "CTCF", "merge"]

# Preset genomes: blacklists from the Boyle lab (ENCODE), TSS from refTSS (hg38, mm39) or UCSC refGene,
# gsize is the MACS3 effective genome size shortcut. See blacklists/README.md and TSS/README.md.
GENOMES = {
    "hg38": {"blacklist": "blacklists/hg38.bed", "tss": "TSS/TSS_hg38_strict.bed", "gsize": "hs"},
    "hg19": {"blacklist": "blacklists/hg19.bed", "tss": "TSS/TSS_hg19_refGene.bed", "gsize": "hs"},
    "mm39": {"blacklist": "blacklists/mm39.bed", "tss": "TSS/TSS_mm39_strict.bed", "gsize": "mm"},
    "mm10": {"blacklist": "blacklists/mm10.bed", "tss": "TSS/TSS_mm10_refGene.bed", "gsize": "mm"},
    "mm9": {"blacklist": "blacklists/mm9.bed", "tss": "TSS/TSS_mm9_refGene.bed", "gsize": "mm"},
    "dm6": {"blacklist": "blacklists/dm6.bed", "tss": "TSS/TSS_dm6_refGene.bed", "gsize": "dm"},
    "dm3": {"blacklist": "blacklists/dm3.bed", "tss": "TSS/TSS_dm3_refGene.bed", "gsize": "dm"},
    "ce11": {"blacklist": "blacklists/ce11.bed", "tss": "TSS/TSS_ce11_refGene.bed", "gsize": "ce"},
    "ce10": {"blacklist": "blacklists/ce10.bed", "tss": "TSS/TSS_ce10_refGene.bed", "gsize": "ce"},
}

# all outputs go under <analysis_name>/
OUT = config["analysis_name"]
# peak caller used for tracks given without peaks: "macs3" or "lanceotron" (always from the bigwig)
CALLER = config["peak_calling"]["caller"]

# input_mode "bam": BAMs are used for read-count normalisation, region sorting and MACS3 peak calling.
# input_mode "bigwig": everything comes from the bigwigs and no BAM is needed.
INPUT_MODE = config.get("input_mode", "bam")

# How each mark's signal is scaled before marks are compared (see rule library_size):
#   reads         signal / (mapped reads with MAPQ >= 30 / 1e6)       -> needs BAMs; for raw bigwigs
#   bigwig_total  signal / (total bigwig signal / 1e3 / 1e6)          -> any bigwig, no BAM needed
#   none          signal as is                                         -> bigwigs already comparable
#   zen           ZEN-normalised bigwigs (made from the BAM in bam mode, from the given bigwig in
#                 bigwig mode), used as they are                       -> see rule zen_normalisation
# "default" is "reads" in bam mode and "bigwig_total" in bigwig mode.
NORMALISATION = config.get("normalisation", "default")
if NORMALISATION == "default":
    NORMALISATION = "reads" if INPUT_MODE == "bam" else "bigwig_total"
if NORMALISATION == "reads" and INPUT_MODE != "bam":
    raise ValueError('normalisation "reads" needs BAMs: use input_mode "bam" or another normalisation')
ZEN = NORMALISATION == "zen"


def is_set(value):
    """False for missing values, empty strings and "none" (any case): the config's way of leaving something unset."""
    return value is not None and str(value).strip().lower() not in ("", "none")


def resolve_genome(cfg):
    """`genome` is a preset name, or a mapping whose blacklist/tss/gsize override (or replace) the preset."""
    if isinstance(cfg, str):  # short form: genome: "hg38"
        cfg = {"name": cfg}
    name = cfg["name"]
    preset = GENOMES.get(name, {})
    genome = {"name": name, "chrom_prefix": cfg.get("chrom_prefix", "chr")}
    for key in ("blacklist", "tss", "gsize"):
        # "default" (or key absent) -> preset value; "none" -> disabled; anything else -> user value
        value = cfg.get(key, "default")
        if str(value).lower() == "default":
            if key == "gsize" and key not in preset:
                genome[key] = None  # only needed when calling peaks with MACS3 (checked below)
                continue
            if key not in preset:
                raise ValueError(
                    f"genome '{name}' is not a preset ({', '.join(GENOMES)}): set genome.{key} explicitly"
                    + (" (or 'none' to skip blacklist filtering)" if key == "blacklist" else "")
                )
            value = preset[key]
        genome[key] = value if is_set(value) else None
    # the TSS file is always needed by the classifier (TSS_RE column); the blacklist is optional
    if genome["tss"] is None:
        raise ValueError("genome.tss is required (used for the TSS_RE annotation)")
    return genome


GENOME = resolve_genome(config["genome"])

# candidate region sets: the selected built-in ones plus any user-provided regions of interest
REGION_SETS = config.get("region_sets", BUILTIN_SETS)
# custom_regions: {name: bed}; each name becomes an output folder, so it must be a safe, unused name
CUSTOM_REGIONS = {k: v for k, v in (config.get("custom_regions") or {}).items() if is_set(v)}
for _name in CUSTOM_REGIONS:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", _name):
        raise ValueError(f"custom_regions name '{_name}' must use only letters, digits, '_', '.', '-'")
    if _name in BUILTIN_SETS or _name.startswith("00_") or _name == "logs":
        raise ValueError(f"custom_regions name '{_name}' is reserved")
# one output folder per region set: every step from 01_union_peaks onwards runs once per folder
FOLDERS = REGION_SETS + list(CUSTOM_REGIONS)
if not FOLDERS:
    raise ValueError("nothing to do: region_sets is empty and no custom_regions are given")
# ATAC data are only needed if a region set is built from ATAC peaks
USE_ATAC = "ATAC" in REGION_SETS or "merge" in REGION_SETS

# optional extra track (e.g. Pol II, a TF): enabled when its bigwig is set; its peaks give Activity_intersect
EXTRA = config.get("extra", {}) or {}
HAS_EXTRA = is_set(EXTRA.get("bigwig"))
EXTRA_NAME = EXTRA.get("name", "EXTRA") if HAS_EXTRA else None

# every track that can have peaks: ATAC (if used), the four marks, and the optional extra track
TRACKS = {m: config["samples"][m] for m in MARKS}
if USE_ATAC:
    TRACKS["ATAC"] = config["samples"].get("ATAC") or {}
if HAS_EXTRA:
    if EXTRA_NAME in TRACKS:
        raise ValueError(f"extra.name '{EXTRA_NAME}' clashes with a built-in track name")
    TRACKS[EXTRA_NAME] = EXTRA

# restrict wildcards to known names so that rules with similar output patterns are never ambiguous
wildcard_constraints:
    track="|".join(TRACKS),
    folder="|".join(FOLDERS),


def needs_calling(track):
    """True if the config gives no peak file for this track, so the pipeline must call peaks."""
    return not is_set(TRACKS[track].get("peaks"))


def calling_input(track):
    """Input file for de novo peak calling: the BAM for MACS3 in bam mode, otherwise the bigwig."""
    key = "bam" if CALLER == "macs3" and INPUT_MODE == "bam" else "bigwig"
    path = TRACKS[track].get(key)
    if not is_set(path):
        raise ValueError(
            f"No peaks given for '{track}' and no '{key}' to call them from with {CALLER}: "
            f"set either samples.{track}.peaks or samples.{track}.{key} in the config."
        )
    return path


def raw_peaks(track):
    """User-provided peaks if any, otherwise the peaks called by this pipeline."""
    if needs_calling(track):
        return f"{OUT}/00_peaks/{track}/{track}_called_peaks.bed"
    return TRACKS[track]["peaks"]


def filtered_peaks(track):
    """Peaks normalised to BED3 (thresholded if LanceOtron, contigs filtered by genome.chrom_prefix)."""
    return f"{OUT}/00_peaks/{track}/{track}_filtered.bed"


def zen_source(track):
    """What ZEN normalises: "bam" (coverage made from the BAM) in bam mode when the track has a BAM, else "bigwig"."""
    return "bam" if INPUT_MODE == "bam" and is_set(TRACKS[track].get("bam")) else "bigwig"


def signal_bigwig(track):
    """Bigwig whose signal is measured (classifier, region sorting, matrix): the ZEN one with normalisation zen."""
    if ZEN:
        return f"{OUT}/00_normalisation/zen/{track}.bw"
    return TRACKS[track]["bigwig"]


# fail at DAG-building time rather than mid-run if something needed is missing
for _track in TRACKS:
    if needs_calling(_track):
        calling_input(_track)
if CALLER == "macs3" and INPUT_MODE == "bam" and any(needs_calling(t) for t in TRACKS) and GENOME["gsize"] is None:
    raise ValueError("genome.gsize is required to call peaks with MACS3")
# marks: the BAM is needed in bam mode; the bigwig too, except with zen in bam mode (ZEN bigwig made from the BAM)
for _mark in MARKS:
    _needed = (["bam"] if INPUT_MODE == "bam" else []) + ([] if ZEN and INPUT_MODE == "bam" else ["bigwig"])
    for _key in _needed:
        if not is_set(config["samples"][_mark].get(_key)):
            raise ValueError(f"samples.{_mark}.{_key} is required")
