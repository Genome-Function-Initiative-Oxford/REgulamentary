"""
ZoneNorm: primary normalisation class for ZEN-norm.

This module assembles ZoneNorm from single-responsibility mixin classes.
Each mixin lives in its own file; this file owns the class constants,
__slots__, and the MRO declaration.
"""
import numpy as np
from scipy import stats

from .chrom_analysis_extended import ChromAnalysisExtended
from ._zone_norm_config import ZoneNormConfigMixin
from ._zone_norm_bam import ZoneNormBamMixin
from ._zone_norm_signal import ZoneNormSignalMixin
from ._zone_norm_smoother import ZoneNormSmootherMixin
from ._zone_norm_distributions import ZoneNormDistributionsMixin
from ._zone_norm_zones import ZoneNormZonesMixin
from ._zone_norm_normaliser import ZoneNormNormaliserMixin
from ._zone_norm_stats import ZoneNormStatsMixin
from ._zone_norm_bigwig import ZoneNormBigWigMixin
from ._zone_norm_plotter import ZoneNormPlotterMixin


class ZoneNorm(
    ZoneNormConfigMixin,
    ZoneNormBamMixin,
    ZoneNormSignalMixin,
    ZoneNormSmootherMixin,
    ZoneNormDistributionsMixin,
    ZoneNormZonesMixin,
    ZoneNormNormaliserMixin,
    ZoneNormStatsMixin,
    ZoneNormBigWigMixin,
    ZoneNormPlotterMixin,
    ChromAnalysisExtended,
):
    # deepTools bamCoverage normalisation and spike-in
    deeptools_norm_methods = ["RPKM", "CPM", "BPM", "RPGC"]
    bam_norm_methods = deeptools_norm_methods + ["Scalar", "RRPM"]
    # Inbuilt normalisation methods and other transformations
    bigwig_norm_methods = ["ZEN", "Scalar", "Power", "Log"]

    # Allow only supported normalisation methods
    supported_norm_methods = ["No normalisation"]
    supported_norm_methods.extend(bam_norm_methods)
    supported_norm_methods.extend(bigwig_norm_methods)
    supported_norm_methods = np.unique(supported_norm_methods)

    # Supported options for test distribution parameters
    param_types = ["scipy_fit", "mean_fit", "median_fit"]

    # Map between distribution names and scipy classes
    scipy_distributions = {"norm": stats.norm,
                           "laplace": stats.laplace,
                           "logistic": stats.logistic,
                           "cauchy": stats.cauchy,
                           "gumbel_l": stats.gumbel_l,
                           "gumbel_r": stats.gumbel_r}

    # By default, only test subset of recommended distributions
    default_test_distributions = ["laplace"]

    # Use these column names in region_coords for consistency
    region_coords_cols = ["chrom", "start", "end"]

    # Map compression method names to file extensions
    compress_extensions = {"gzip": ".gz", "xz": ".xz"}

    __slots__ = ("chrom_sizes_file", "interleave_sizes", "mask_blacklisted", "norm_method", "genome_size",
                 "extend_reads", "filter_strand", "exclude_zero", "spikein_prefix", "spikein_reads",
                 "zone_remove_percent", "zen_from_zones", "zen_padded_zones", "zen_sample_zones", "norm_power",
                 "scaling_factors", "scalar_name", "deletion_size", "downsample_size", "downsample_seed",
                 "kernel", "test_distributions", "log_transform", "zone_distribution", "zone_param_type",
                 "best_zone_distribution", "zone_probability", "pad_bin_size", "extend_n_bins", "merge_depth",
                 "min_region_bps", "quality_filter", "min_different_bps")
