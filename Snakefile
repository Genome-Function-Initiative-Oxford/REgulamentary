# REgulamentary: de novo annotation of cis-regulatory elements (Enhancer, Promoter, CTCF)
# from ATAC + H3K4me1 / H3K4me3 / H3K27ac / CTCF data.
#
# Usage:  snakemake --configfile=config/<your_config>.yaml --cores <N>
#
# Rule files, in pipeline order:
#   common.smk                  config resolution (genome, region sets, tracks) and helpers
#   00_peaks.smk                peak calling/filtering and normalisation (shared by all region sets)
#   01_pre_processing.smk       candidate regions per set: union, blacklist, sort (steps 01-04)
#   02_deeptools_helper.smk     computeMatrix around each region (step 05)
#   03_regulatory_elements.smk  extra-track activity, classification, metaplots (steps 06-09)

from snakemake.utils import min_version, validate

min_version("7.0.0")

# no default configfile: run with --configfile=config/<your_config>.yaml (see config/analysis.yaml)
if not config:
    raise ValueError("No configuration given: run with --configfile=config/<your_config>.yaml")


validate(config, schema="config/schema/config.schema.yaml")


include: "rules/common.smk"
include: "rules/00_peaks.smk"
include: "rules/01_pre_processing.smk"
include: "rules/02_deeptools_helper.smk"
include: "rules/03_regulatory_elements.smk"


# final targets: the classification table and the metaplot for every region set
rule all:
    input:
        expand(f"{OUT}/{{folder}}/08_REgulamentary/mlv_REgulamentary.csv", folder=FOLDERS),
        expand(f"{OUT}/{{folder}}/09_metaplot/{{f}}", folder=FOLDERS, f=["matrix.csv", "metaplot_re.pdf"]),
