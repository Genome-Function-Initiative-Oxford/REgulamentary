import os

MARKS = ["H3K4me1", "H3K4me3", "H3K27ac", "CTCF"]
FOLDERS = ["ATAC", "CTCF", "merge"]

GENOMES = {
    "hg38": {"blacklist": "blacklists/hg38.bed", "tss": "TSS/TSS_hg38_strict.bed", "gsize": "hs"},
    "mm39": {"blacklist": "blacklists/mm39.bed", "tss": "TSS/TSS_mm39_strict.bed", "gsize": "mm"},
}

OUT = config["analysis_name"]
GENOME = GENOMES[config["genome"]]
CALLER = config["peak_calling"]["caller"]


def is_set(value):
    return value is not None and str(value).strip().lower() not in ("", "none")


EXTRA = config.get("extra", {}) or {}
HAS_EXTRA = is_set(EXTRA.get("bigwig"))
EXTRA_NAME = EXTRA.get("name", "EXTRA") if HAS_EXTRA else None

# every track that can have peaks: ATAC, the four marks, and the optional extra track
TRACKS = {"ATAC": config["samples"]["ATAC"], **{m: config["samples"][m] for m in MARKS}}
if HAS_EXTRA:
    if EXTRA_NAME in TRACKS:
        raise ValueError(f"extra.name '{EXTRA_NAME}' clashes with a built-in track name")
    TRACKS[EXTRA_NAME] = EXTRA

wildcard_constraints:
    track="|".join(TRACKS),
    folder="|".join(FOLDERS),


def needs_calling(track):
    return not is_set(TRACKS[track].get("peaks"))


def calling_input(track):
    """Input file for de novo peak calling: a BAM for MACS3, a bigwig for LanceOtron."""
    key = "bam" if CALLER == "macs3" else "bigwig"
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
    return f"{OUT}/00_peaks/{track}/{track}_filtered.bed"


# fail at DAG-building time rather than mid-run if something needed is missing
for _track in TRACKS:
    if needs_calling(_track):
        calling_input(_track)
for _mark in MARKS:
    for _key in ("bam", "bigwig"):
        if not is_set(config["samples"][_mark].get(_key)):
            raise ValueError(f"samples.{_mark}.{_key} is required")
