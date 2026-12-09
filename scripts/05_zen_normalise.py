"""ZEN-normalise one bigwig (Zone Equalisation Normalisation).

The input bigwig should be un-normalised coverage (e.g. bamCoverage without --normalizeUsing; the
pipeline makes it from the BAM in input_mode "bam"). ZEN finds the zones of signal of the track and
scales the track on them, so tracks of different marks and depths become comparable. ZEN writes
<name>_ZEN.bw inside --workdir (together with its temporary files); that bigwig is moved to --output.

Settings are the same as in the group's upstream pipelines (Laplace distribution, median fit, zone
probability 0.995). The ZEN code is in scripts/ZEN_norm (MIT licence, from
https://github.com/Genome-Function-Initiative-Oxford/Zone-Equalisation-Normalisation).
"""
import argparse
import glob
import os
import shutil
import sys

import pyBigWig

# scripts/ is on the import path, so ZEN_norm is imported from this folder (it is not installed in the environment)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ZEN_norm.zone_norm import ZoneNorm  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bigwig", required=True, help="un-normalised bigwig")
    parser.add_argument("--output", required=True, help="path of the ZEN-normalised bigwig")
    parser.add_argument("--workdir", required=True, help="folder for ZEN results and temporary files")
    parser.add_argument("--blacklist", default="", help="BED of blacklisted regions masked by ZEN (optional)")
    parser.add_argument("--chrom-prefix", default="chr", help="normalise only contigs with this prefix ('' keeps all)")
    parser.add_argument("--cores", type=int, default=1)
    args = parser.parse_args()

    bw = pyBigWig.open(args.bigwig)
    chromosomes = [c for c in bw.chroms() if c.startswith(args.chrom_prefix)]
    bw.close()
    if not chromosomes:
        sys.exit(f"{args.bigwig} has no contigs starting with '{args.chrom_prefix}'")

    zen = ZoneNorm(bigwig_paths=[args.bigwig],
                   chromosomes=chromosomes,
                   blacklist=args.blacklist,
                   norm_method="ZEN",
                   zone_distribution="laplace",
                   zone_param_type="median_fit",
                   zone_probability=0.995,
                   n_cores=args.cores,
                   analysis_name=args.workdir,
                   verbose=1)

    # smooth the signal, fit the distributions and predict the signal zones, one chromosome at a time
    for chrom in zen.chromosomes:
        zen.convolveSignals(chromosomes=[chrom], replace_existing=False)
    for chrom in zen.chromosomes:
        zen.testDistributions(chromosomes=[chrom], replace_existing=False)
    for chrom in zen.chromosomes:
        zen.predictSignalZones(chromosomes=[chrom], replace_existing=False)

    # normalise and write the bigwig
    zen.normaliseSignal(replace_existing=False)
    zen.createNormalisedBigWigs()

    # ZEN writes the bigwig in a subfolder of --workdir: find it and move it to --output
    normalised = glob.glob(os.path.join(args.workdir, "**", "*_ZEN.bw"), recursive=True)
    if len(normalised) != 1:
        sys.exit(f"Expected one *_ZEN.bw in {args.workdir}, found {len(normalised)}")
    shutil.move(normalised[0], args.output)


if __name__ == "__main__":
    main()
