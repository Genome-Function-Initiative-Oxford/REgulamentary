"""
Pure utility functions for chromosome-level operations.

Extracted from ChromAnalysisCore/ChromAnalysisExtended; none depend on
instance state.  Classes keep 1- or 2-line method wrappers for backward
compatibility.
"""
import os

import numpy as np


def order_chroms(chromosomes) -> np.ndarray:
    """Sort chromosomes with numeric and character suffixes in natural order."""
    chrom_prefix = os.path.commonprefix(list(chromosomes))
    chrom_postfixes = [c.replace(chrom_prefix, '', 1) for c in chromosomes]

    numeric_postfixes = []
    character_postfixes = []
    for postfix in chrom_postfixes:
        if postfix.isdigit():
            numeric_postfixes.append(int(postfix))
        else:
            character_postfixes.append(postfix)

    ordered = [chrom_prefix + str(n) for n in np.sort(numeric_postfixes)]
    ordered.extend([chrom_prefix + c for c in np.sort(character_postfixes)])
    return np.array(ordered)


def find_regions_in_range(regions, start_coord: int, end_coord: int,
                          cap_regions: bool = False) -> list:
    """Return sub-lists of *regions* whose coordinates overlap [start_coord, end_coord)."""
    if start_coord > end_coord:
        raise ValueError("start_coord cannot be greater than end_coord")

    range_regions = []
    for sample_regions in regions:
        sample_regions = np.copy(sample_regions)
        inclusive = (sample_regions[:, 0] < end_coord) & (sample_regions[:, 1] > start_coord)
        edge = (
            ((sample_regions[:, 0] < start_coord) & (sample_regions[:, 1] > end_coord))
            | ((sample_regions[:, 0] < start_coord) & (sample_regions[:, 1] >= end_coord))
            | ((sample_regions[:, 0] <= start_coord) & (sample_regions[:, 1] > end_coord))
        )
        sample_regions = sample_regions[inclusive | edge]
        if cap_regions and sample_regions.shape[0] > 0:
            sample_regions[0, 0] = max(start_coord, sample_regions[0, 0])
            sample_regions[-1, 1] = min(end_coord, sample_regions[-1, 1])
        range_regions.append(sample_regions)

    return range_regions


def calculate_chrom_sizes(bigwigs, chromosomes, get_sample_chroms: bool = False,
                          verbose: int = 0) -> dict:
    """
    Build a {chrom: size} dict from a list of open pyBigWig handles.

    When sizes differ across samples the largest is used.
    If get_sample_chroms is True, also returns {chrom: [sample_idx, ...]} dict.
    """
    chrom_sizes: dict = {}
    sample_chromosomes: dict = {} if get_sample_chroms else {}
    unmatched: list = []

    all_bw_chroms = [bw.chroms() for bw in bigwigs]

    for chrom in chromosomes:
        size_values = []
        for bw_idx, bw_chroms in enumerate(all_bw_chroms):
            chrom_size = bw_chroms.get(chrom)
            if chrom_size is not None:
                size_values.append(chrom_size)
                if get_sample_chroms:
                    if bw_idx == 0:
                        sample_chromosomes[chrom] = [bw_idx]
                    else:
                        sample_chromosomes[chrom].append(bw_idx)

        size_values = np.unique(size_values)
        if len(size_values) > 1:
            size_values = np.sort(size_values)
            if verbose > 0:
                unmatched.append(chrom)

        chrom_sizes[str(chrom)] = int(size_values[-1])

    if verbose > 0 and unmatched:
        n = len(unmatched)
        print(f"Warning: {n} chromosome{'s' if n != 1 else ''} have different sizes "
              f"across samples: {', '.join(unmatched)}")

    if get_sample_chroms:
        return chrom_sizes, sample_chromosomes
    return chrom_sizes
