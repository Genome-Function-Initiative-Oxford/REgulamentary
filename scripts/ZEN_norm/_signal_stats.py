"""
Pure statistical functions for signal transformation and distribution fitting.

All functions here are stateless — they take explicit inputs and return results
without touching any ZoneNorm instance state.  ZoneNorm delegates to these and
keeps 1-line method wrappers for backward compatibility.

Also includes numba_mask_missing which is decorated with @numba.njit and must
live at module level (not inside a class) for the JIT cache to function correctly.
"""
import numba
import numpy as np
import pandas as pd
import sympy as sp
from scipy.special import expi


@numba.njit
def numba_mask_missing(signal, deletion_size):
    """
    Create a signal mask hiding runs of zeros ≥ deletion_size bases.

    Returns (signal_mask, missing_regions, non_missing_regions), all as numpy arrays.
    signal_mask is boolean; coordinate arrays are uint32.
    """
    is_zero = np.concatenate((np.array([False]), signal == 0, np.array([False])))
    missing_regions = np.where(np.diff(is_zero))[0].reshape(-1, 2).astype(np.uint32)
    missing_regions = missing_regions[np.where(np.diff(missing_regions).ravel() >= deletion_size)]

    signal_mask = np.full(signal.shape, True)
    for region in missing_regions:
        signal_mask[region[0]:region[1]] = False

    non_missing_regions = []
    start = 0
    for region in missing_regions:
        if start < region[0]:
            non_missing_regions.append((start, region[0]))
        start = region[1]
    if start < len(signal):
        non_missing_regions.append((start, len(signal)))

    non_missing_regions = np.array(non_missing_regions, dtype=np.uint32)
    return signal_mask, missing_regions, non_missing_regions


def calculate_averages(signal) -> dict:
    """Return a dict of descriptive statistics for a 1-D signal array."""
    stats = {"fragmentEstimate": np.nan, "coverage": np.nan}

    if len(signal) == 0:
        return {
            "fragmentEstimate": np.nan, "coverage": np.nan,
            "sum": 0, "mean": np.nan, "median": np.nan,
            "MAD": np.nan, "meanAD": np.nan, "SD": np.nan,
        }

    non_zero_mask = (signal != 0) & (~np.isnan(signal))

    if np.sum(non_zero_mask) > 0:
        min_nz = min(signal[non_zero_mask])
        max_nz = max(signal[non_zero_mask])
        signal_sign = "mixed"
        if min_nz > 0:
            signal_sign = "positive"
        elif max_nz < 0:
            signal_sign = "negative"

        if signal_sign != "mixed":
            stats["fragmentEstimate"] = float(max_nz if signal_sign == "negative" else min_nz)
            stats["coverage"] = int(np.sum(non_zero_mask))

    stats["sum"] = float(np.nansum(np.abs(signal)))
    stats["mean"] = float(np.nanmean(signal))
    stats["median"] = float(np.nanmedian(signal))
    stats["MAD"] = float(np.nanmedian(np.abs(signal - stats["median"])))
    stats["meanAD"] = float(np.nanmean(np.abs(signal - stats["mean"])))
    stats["SD"] = float(np.nanstd(signal))
    return stats


def transform_signal(signal, log_transform: bool = True, downsample_size: int = 0,
                     calculate_stats: bool = False, downsample_seed: int = 0):
    """
    Mask zeros, optionally log-transform, and optionally downsample a signal array.

    Returns signal_to_fit, or (signal_to_fit, transformed_stats) if calculate_stats=True.
    """
    non_zero_mask = np.where((signal != 0) & (~np.isnan(signal)))
    non_zero_signal = np.abs(signal[non_zero_mask])
    del signal

    transformed_signal = np.log(non_zero_signal) if log_transform else non_zero_signal

    downsample = (
        downsample_size is not None
        and downsample_size > 0
        and downsample_size < len(transformed_signal)
    )

    if calculate_stats:
        transformed_stats = calculate_averages(transformed_signal)
        if log_transform:
            transformed_stats["fragmentEstimate"] = np.log(min(non_zero_signal))
            transformed_stats["coverage"] = len(non_zero_signal)
        if downsample:
            transformed_stats["coverage"] = downsample_size

    del non_zero_signal

    if downsample:
        np.random.seed(downsample_seed)
        signal_to_fit = np.random.choice(transformed_signal, size=downsample_size, replace=False)
    else:
        signal_to_fit = transformed_signal

    if calculate_stats:
        return signal_to_fit, transformed_stats
    return signal_to_fit


def calculate_mean_scale(dist_name: str, sd: float) -> float:
    """Adjust SD to the scale parameter expected by *dist_name*."""
    k = 1
    if dist_name == "laplace":
        k = 1 / np.sqrt(2)
    elif dist_name == "logistic":
        k = np.sqrt(3) / np.pi
    elif dist_name in ("gumbel_l", "gumbel_r"):
        k = np.sqrt(6) / np.pi
    return k * sd


def calculate_median_scale(dist_name: str, mad: float, meanAD: float) -> float:
    """Translate MAD or meanAD to the scale parameter expected by *dist_name*."""
    k = 1
    if mad == 0:
        if dist_name == "norm":
            k = 1 / np.sqrt(2 / np.pi)
        elif dist_name == "logistic":
            k = 1 / (2 * np.log(2))
        elif dist_name in ("gumbel_l", "gumbel_r"):
            euler_e = sp.E
            euler_gamma = np.euler_gamma
            z = euler_e / euler_gamma
            meijer_g = sp.functions.special.hyper.meijerg([1, 1], [], [], [0], z).evalf()
            ei_value = expi(-np.exp(-euler_gamma))
            k = float(meijer_g - ei_value)
        scale = k * meanAD
    else:
        if dist_name == "norm":
            k = 1.4826
        elif dist_name == "laplace":
            k = 1 / np.log(2)
        elif dist_name in ("gumbel_l", "gumbel_r"):
            k = 1 / 0.767049251325708
        scale = k * mad
    return scale


def test_best_by_stat(stats_df: pd.DataFrame, stat_column: str, name_column: str):
    """Return (name_1, name_2, count_1, count_2) for the top-performing entry in *stats_df*."""
    ascending = stat_column not in ("KS_p_value",)
    sorted_df = stats_df.sort_values(by=stat_column, ascending=ascending)
    sorted_df = sorted_df.drop_duplicates(subset="chrom", keep="first")

    if sorted_df[name_column].nunique() > 1:
        col_count = sorted_df[name_column].value_counts()
        return col_count.index[0], col_count.index[1], col_count.iloc[0], col_count.iloc[1]
    name_1 = np.unique(sorted_df[name_column])[0]
    return name_1, "", len(sorted_df), 0


def find_best_column_value(stats_df: pd.DataFrame, name_column: str,
                           primary_stat: str, secondary_stat: str = "",
                           tertiary_stat: str = "") -> list:
    """Return a list of best-performing label(s), resolved by up to three statistics."""
    name_1, name_2, count_1, count_2 = test_best_by_stat(stats_df, primary_stat, name_column)

    if secondary_stat and count_1 == count_2:
        name_1, name_2, count_1, count_2 = test_best_by_stat(stats_df, secondary_stat, name_column)
        if tertiary_stat and count_1 == count_2:
            name_1, name_2, count_1, count_2 = test_best_by_stat(stats_df, tertiary_stat, name_column)

    return [name_1, name_2] if count_1 == count_2 else [name_1]


def zones_to_dataframe(zones: dict, chromosome: str) -> pd.DataFrame:
    """Convert a zone coordinate dictionary to a tidy DataFrame."""
    merged_zones = isinstance(zones[list(zones)[0]], np.ndarray)

    if not merged_zones:
        sample_names: list = []
        sample_counts: list = []

    zone_type_counts: list = []
    zone_coords_list: list = []

    for zone_type, selected_zones in zones.items():
        if merged_zones:
            all_coords = np.concatenate(list(selected_zones)).reshape(-1, 2)
        else:
            all_coords = np.concatenate(list(selected_zones.values()))
            sample_names.extend(list(selected_zones.keys()))
            sample_counts.extend([len(selected_zones[s]) for s in selected_zones])
        zone_type_counts.append(len(all_coords))
        zone_coords_list.append(all_coords)

    zone_coords = np.concatenate(zone_coords_list)
    zone_type_labels = np.repeat(list(zones.keys()), zone_type_counts)

    if merged_zones:
        return pd.DataFrame({
            "zone_type": zone_type_labels, "chrom": chromosome,
            "start": zone_coords[:, 0], "end": zone_coords[:, 1],
        })
    return pd.DataFrame({
        "zone_type": zone_type_labels,
        "sample": np.repeat(sample_names, sample_counts),
        "chrom": chromosome, "start": zone_coords[:, 0], "end": zone_coords[:, 1],
    })


def save_distribution_stats(distribution_stats: dict, file_name: str = ""):
    """Serialise a distribution-fitting stats dict to CSV (or return as DataFrame)."""
    dist_names = np.array(list(
        {k for k in distribution_stats if k not in ("signal", "signal_transformed")}
    ))

    n_rows = 0
    columns = np.array([])
    for dist_name in dist_names:
        dist_stats = distribution_stats[dist_name]
        n_rows += len(dist_stats)
        for param_type in dist_stats:
            columns = np.unique(np.concatenate((columns, list(dist_stats[param_type].keys()))))

    columns = np.concatenate((["distribution", "param_type"], columns))
    dist_df = pd.DataFrame(index=np.arange(n_rows), columns=columns, dtype=float)
    dist_df["distribution"] = dist_df["distribution"].astype(str)
    dist_df["param_type"] = dist_df["param_type"].astype(str)

    row_idx = 0
    for dist_idx, dist_name in enumerate(dist_names):
        dist_stats = distribution_stats[dist_name]
        n_param_types = len(dist_stats)
        row_idxs = np.arange(dist_idx * n_param_types, (dist_idx + 1) * n_param_types)
        dist_df.iloc[row_idxs, 0] = dist_name
        for param_idx, param_type in enumerate(dist_stats):
            dist_df.iloc[row_idx, 1] = param_type
            for col, value in zip(dist_stats[param_type].keys(), dist_stats[param_type].values()):
                dist_df.at[row_idx, col] = value
            row_idx += 1

    if not file_name:
        return dist_df

    compression = None if file_name.endswith(".csv") else "gzip"
    if not file_name.endswith((".csv", ".csv.gz")):
        file_name += ".csv.gz"
    dist_df.to_csv(file_name, header=True, index=False, compression=compression)
