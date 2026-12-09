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


rule all:
    input:
        expand(f"{OUT}/{{folder}}/08_REgulamentary/mlv_REgulamentary.csv", folder=FOLDERS),
        expand(f"{OUT}/{{folder}}/09_metaplot/{{f}}", folder=FOLDERS, f=["matrix.csv", "metaplot_re.pdf"]),
