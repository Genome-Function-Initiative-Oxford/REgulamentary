"""
Zone prediction: threshold inference, signalToZones, mergeOverlapZones, predictSignalZones.
"""
import numpy as np
import pandas as pd
import os
import re
import gc
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
from ._signal_stats import test_best_by_stat, find_best_column_value, zones_to_dataframe


class ZoneNormZonesMixin:
    __slots__ = ()
    def zonesToDataFrame(self, zones, chromosome):
        return zones_to_dataframe(zones, chromosome)
    def getSampleZones(self, chromosome, sample_names = [], get_unpadded = True, get_padded = True,
                       extend_depth = None, return_df = True):
        """
        Open signal zones coordinates for each sample.
        These must first have been saved to a gzipped file.

        params:
            chromosome:   The chromosome to get signal zones for, e.g. "chr1"
            sample_names: Settable as a list of sample names. By default, all samples are used.
            get_unpadded: Set as True to include unpadded signal zones.
            get_padded:   Set as True to include padded signal zones.
            extend_depth: Can be set as a list to retrieve padded zones extended by specific numbers
                          of base-pairs, e.g. extend_depth = [1000, 2000] finds padded zones with
                          1,000bp and 2,000bp padding.
            return_df:    Set as True to return as a DataFrame, or False to return a dictionary.

        returns:
            chrom_signal_zones: Dictionary or DataFrame of unpadded and/or padded signal zone
                                coordinates over samples for a specific chromosome.
        """

        if len(sample_names) > 0:
            # Get sample IDs for specified samples
            sample_ids = np.zeros(len(sample_names), dtype = np.uint16)

            for sample_idx, sample in enumerate(sample_names):
                sample_ids[sample_idx] = self.sampleToIndex(sample)

        else:
            # Use all samples
            sample_names = np.array(self.getSampleNames(return_custom = True))
            sample_ids = self.sample_ids

        if isinstance(extend_depth, (int, np.integer)):
            extend_depth = np.array([extend_depth], dtype = np.uint32)

        elif isinstance(extend_depth, (list, np.ndarray)):
            extend_depth = np.array(extend_depth, dtype = np.uint32)

        elif extend_depth is None:
            # Set to find zones rounded to the padded bin size and then extended by one or more bins
            extend_depth = [self.extend_n_bins * self.pad_bin_size]

            if hasattr(self, "bin_size"):
                if self.pad_bin_size != self.bin_size:
                    # Set to find zones with another bin size
                    extend_depth.append(self.extend_n_bins * self.bin_size)

        else:
            raise ValueError("extend_depth must be set as an integer, list or array of integers, or None to "
                             "infer extend depth of padded zones")

        all_zones = {}
        zone_types = []

        if get_unpadded:
            zone_types.append("unpadded")
        if get_padded:
            for ext in extend_depth:
                zone_types.append(f"padded_{ext}")

        for zone_type in zone_types:
            sample_zones = {}

            for i, sample_id in enumerate(sample_ids):
                sample_name = str(sample_names[i])
                zone_file = os.path.join(self.output_directories["signal_zones"], chromosome,
                                         zone_type.title(),
                                         f"{zone_type.replace('_', '-')}-zones_{self.file_sample_names[sample_id]}.npy.gz")

                if os.path.isfile(zone_file):
                    # Record zone coordinates for the sample
                    zones = self.loadGzip(file_name = zone_file)
                    sample_zones[sample_name] = zones
                elif self.verbose > 0:
                    print(f'Warning: Skipping {zone_type.replace("_", " ")} file "{zone_file}" as it does not exist')

            all_zones[zone_type] = sample_zones

        if return_df:
            return self.zonesToDataFrame(zones = all_zones, chromosome = chromosome)
        else:
            return all_zones

    def getMergedZones(self, chromosome, get_unpadded = True, get_padded = True, extend_depth = None,
                       return_df = True):
        """
        Open signal zones merged across all samples.
        These must first have been saved to a gzipped file.

        params:
            chromosome:   The chromosome to get merged zones for, e.g. "chr1"
            get_unpadded: Set as True to include unpadded signal zones.
            get_padded:   Set as True to include padded signal zones.
            extend_depth: Can be set as a list to retrieve padded zones extended by specific numbers
                          of base-pairs, e.g. extend_depth = [1000, 2000] finds padded zones with
                          1,000bp and 2,000bp padding.
            return_df:    Set as True to return as a DataFrame, or False to return a dictionary.

        returns:
            merged_zones: Dictionary or DataFrame of unpadded and/or padded combined signal zones for
                          the chromosome.
        """

        if isinstance(extend_depth, (int, np.integer)):
            extend_depth = np.array([extend_depth], dtype = np.uint32)

        elif isinstance(extend_depth, (list, np.ndarray)):
            extend_depth = np.array(extend_depth, dtype = np.uint32)

        elif extend_depth is None:
            # Set to find zones rounded to the padded bin size and then extended by one or more bins
            extend_depth = [self.extend_n_bins * self.pad_bin_size]

            if hasattr(self, "bin_size"):
                if self.pad_bin_size != self.bin_size:
                    # Set to find zones with another bin size
                    extend_depth.append(self.extend_n_bins * self.bin_size)

        else:
            raise ValueError("extend_depth must be set as an integer, list or array of integers, or None to "
                             "infer extend depth of padded zones")

        merged_zones = {}
        zone_types = []

        if get_unpadded:
            zone_types.append("unpadded")
        if get_padded:
            for ext in extend_depth:
                zone_types.append(f"padded_{ext}")

        for zone_type in zone_types:
            zone_file = os.path.join(self.output_directories["signal_zones"], chromosome,
                                     zone_type.title(), f"{zone_type.replace('_', '-')}-merged-zones.npy.gz")

            if os.path.isfile(zone_file):
                try:
                    # Open zones overlapped across samples
                    merged_zones[zone_type] = self.loadGzip(file_name = zone_file)
                except Exception as e:
                    print(e)
            elif self.verbose > 0:
                print(f'Warning: Skipping {zone_type.replace("_", " ")} file "{zone_file}" as it does not exist')

        if return_df:
            return self.zonesToDataFrame(zones = merged_zones, chromosome = chromosome)
        else:
            return merged_zones

    def getSampleZoneSignal(self, sample_name, chromosome, zones, signal_type = "normalised", exclude_zero = False,
                            zone_remove_percent = 0, return_bw_idx = False):
        """
        Given a sample and zone coordinates over a chromosome, create an array of concatenated signal over zones.

        params:
            sample_name:         Name of sample to get signal across zones for.
            chromosome:          Chromosome for the zone coordinates.
            zones:               Array of pairs of zone start and end coordinates.
            signal_type:         Set as either "normalised" for normalised signal, "smooth" for convolved signal
                                 or "original" for the raw bigWig signal.
            exclude_zero:        Set as True to remove zeros from signal when calculating statistics.
            zone_remove_percent: Set as a value greater than zero to remove an upper and/or lower
                                 percentile from the signal. e.g. remove_percent = 100 removes the
                                 100th percentiles.
            return_bw_idx:       Set as True during multiprocessing to return sample ID.
        """

        sample_id = self.sampleToIndex(sample_name)

        # Set which kind of signal to read
        signal_type = str(signal_type).lower()
        read_normalised = False

        if signal_type[0] == "n" and self.norm_method != "No normalisation":
            signal_type = "normalised"
            read_normalised = True
        elif signal_type[0] == "s":
            signal_type = "smooth"
            # Open smoothed signal across the chromosome
            smooth_signal = self.getSmoothedSignal(sample_id, chromosome)
        else:
            signal_type = "original"

        # Count the number of base pairs across zones
        bp_coverage = int(np.sum(np.diff(zones)))

        if bp_coverage > 0:
            zone_signal = np.zeros(bp_coverage, dtype = np.float32)

            # Set first sample zone to check
            start_idx = 0
            end_idx = 0

            for zone_idx in range(len(zones)):
                start_coord, end_coord = zones[zone_idx]
                zone_length = end_coord - start_coord
                end_idx = start_idx + zone_length

                if signal_type == "smooth":
                    # Extract signal from array
                    zone_signal[start_idx:end_idx] = smooth_signal[start_coord:end_coord]
                else:
                    # Read signal from bigWig
                    signal = self.signalReader(bw_idx = sample_id,
                                               start_idx = start_coord,
                                               end_idx = end_coord,
                                               chromosome = chromosome,
                                               read_normalised = read_normalised,
                                               verbose = 0)
                    zone_signal[start_idx:(start_idx + len(signal))] = signal

                # Update for the next zone
                start_idx = end_idx

            if exclude_zero:
                # Remove zeros so they do not contribute to calculating statistics
                zone_signal = zone_signal[zone_signal != 0]

            if zone_remove_percent > 0:
                # Remove the lower and upper nth percentile
                zone_signal = self.removePercentile(signal = zone_signal,
                                                    remove_percent = zone_remove_percent,
                                                    exclude_zero = exclude_zero,
                                                    copy_signal = False)

        else:
            # No sample zone's to check
            zone_signal = np.array([], dtype = np.float32)

        if return_bw_idx:
            return sample_id, zone_signal
        else:
            return zone_signal

    def getZoneSignals(self, chromosome, signal_type = "normalised", sample_names = [], use_padded = True,
                       extend_depth = None):
        """
        Get signal across samples for a chromosome that falls within merged signal zones.

        params:
            chromosome:   Chromosome to read signal for.
            signal_type:  Set as either "normalised" for normalised signal, "smooth" for convolved signal
                          or "original" for the raw bigWig signal.
            sample_names: Optionally set a list of sample names. By default, all samples are used.
            use_padded:   Set as True to use padded zones, or False for unpadded zones.
            extend_depth: Can be set as an integer to specify a extend depth of padded zones.
        """

        # Set which kind of signal to read
        signal_type = str(signal_type).lower()

        if signal_type[0] == "n" and self.norm_method != "No normalisation":
            signal_type = "normalised"
        elif signal_type[0] == "s":
            signal_type = "smooth"
        else:
            signal_type = "original"

        if len(sample_names) == 0:
            sample_ids = self.sample_ids
            sample_names = self.getSampleNames(return_custom = True)
        else:
            sample_ids = [self.sampleToIndex(s) for s in sample_names]

         # Get coordinates of zones overlapped across samples
        if use_padded:
            if hasattr(self, "bin_size"):
                if not isinstance(extend_depth, (int, np.integer)):
                    extend_pad = self.extend_n_bins * self.pad_bin_size

                    if self.pad_bin_size != self.bin_size:
                        extend_bin = self.extend_n_bins * self.bin_size

                        raise ValueError(f"As {type(self).__name__} was set to produce multiple types "
                                         f"of padded zones, extend_depth must be set as an integer, "
                                         f"e.g. {extend_pad} or {extend_bin}")
                    else:
                        extend_depth = extend_pad

            elif extend_depth is None:
                extend_depth = self.extend_n_bins * self.pad_bin_size

            merged_zones = self.getMergedZones(chromosome,
                                               get_unpadded = False,
                                               extend_depth = extend_depth,
                                               return_df = False)[f"padded_{extend_depth}"]
        else:
            merged_zones = self.getMergedZones(chromosome,
                                               get_padded = False,
                                               return_df = False)["unpadded"]

        # Create placeholder for signals per sample for each zone
        zone_signals = {}
        # Record sizes
        n_zones = len(merged_zones)
        zone_sizes = np.zeros(n_zones, dtype = np.int32)

        for i, zone in enumerate(merged_zones):
            zone_size = zone[1] - zone[0]
            zone_signals[(zone[0], zone[1])] = np.zeros((len(sample_ids), zone_size))
            zone_sizes[i] = zone_size

        # Derive indexes to assign signal to correct zones
        zone_idxs = np.zeros(n_zones + 1, dtype = np.int32)
        zone_idxs[1:] = np.cumsum(zone_sizes)

        signal_processes = []

        if self.n_cores > 1:
            with ProcessPoolExecutor(self.n_cores) as executor:
                for sample_name in sample_names:
                    signal_processes.append(executor.submit(self.getSampleZoneSignal,
                                                            sample_name = sample_name,
                                                            chromosome = chromosome,
                                                            zones = merged_zones,
                                                            signal_type = signal_type,
                                                            exclude_zero = False,
                                                            zone_remove_percent = 0,
                                                            return_bw_idx = True))

                for process in as_completed(signal_processes):
                    sample_id, signal = process.result()
                    row_idx = np.where(sample_id == sample_ids)[0][0]

                    for i, zone in enumerate(merged_zones):
                        # Assign signal for the sample at each zone
                        zone_signals[(zone[0], zone[1])][row_idx] = signal[zone_idxs[i]:zone_idxs[i+1]]
        else:
            for sample_name in sample_names:
                sample_id, signal = self.getSampleZoneSignal(sample_name = sample_name,
                                                             chromosome = chromosome,
                                                             zones = merged_zones,
                                                             signal_type = signal_type,
                                                             exclude_zero = False,
                                                             zone_remove_percent = 0,
                                                             return_bw_idx = True)
                row_idx = np.where(sample_id == sample_ids)[0][0]

                for i, zone in enumerate(merged_zones):
                    # Assign signal for the sample at each zone
                    zone_signals[(zone[0], zone[1])][row_idx] = signal[zone_idxs[i]:zone_idxs[i+1]]

        return zone_signals
    def testBestByStat(self, stats_df, stat_column, name_column):
        return test_best_by_stat(stats_df, stat_column, name_column)

    def findBestColumnValue(self, stats_df, name_column, primary_stat, secondary_stat="",
                            tertiary_stat=""):
        return find_best_column_value(stats_df, name_column, primary_stat, secondary_stat,
                                      tertiary_stat)

    def inferBestDistribution(self, dist_stats_df = None, zone_distribution = None,
                              primary_stat = "KS_stat", secondary_stat = "AIC",
                              tertiary_stat = "BIC", use_rank = False):
        """
        Estimate which distribution and parameter type best fit across all the samples.

        params:
            dist_stats_df:  DataFrame of combine distribution statistics across all samples.
            primary_stat:   Column containing first statistic to sort by.
            secondary_stat: Column containing optional second statistic to sort by.
            tertiary_stat:  Column containing optional third statistic to sort by.
            use_rank:       If True ranking is used to infer the best. Otherwise, the average of
                            the primary statistic is used.
        """

        custom_sample_names = np.array(self.getSampleNames(return_custom = True))

        if dist_stats_df is None:
            dist_stats_file = os.path.join(self.output_directories["output_stats"],
                                           "combined-distribution-stats.csv")

            if not os.path.isfile(dist_stats_file):
                # Create combined distribution statistics if does not yet exist
                dist_stats_df = self.combineStats(stats_type = "distribution",
                                                  file_name = dist_stats_file,
                                                  return_df = True)
            else:
                # Read from file
                dist_stats_df = pd.read_csv(dist_stats_file)

        elif not isinstance(dist_stats_df, pd.DataFrame):
            raise ValueError("dist_stats_df must be given as a DataFrame or set to None to"
                            "generate combined distribution statistics")

        if zone_distribution is not None:
            # Check that distribution exists
            if not ((dist_stats_df["distribution"] == zone_distribution).any()):
                raise ValueError(f"Could not find distribution {zone_distribution} in"
                                 f"distribution statistics")

            # Disable writing best parameters as distribution may not be best overall fit
            store_best_attribute = False
            # Filter for rows with the distribution
            dist_stats_df = dist_stats_df[dist_stats_df["distribution"] == zone_distribution]
        else:
            store_best_attribute = True
            # Filter for rows with set distributions to test
            dist_stats_df = dist_stats_df[np.isin(dist_stats_df["distribution"], self.test_distributions)]

        # Count how many distributions were fitted and the types of parameter combinations
        n_distributions = dist_stats_df["distribution"].nunique()
        n_param_types = dist_stats_df["param_type"].nunique()

        # Check if only one distribution was fitted with one parameter type
        if (n_distributions == 1) and (n_param_types == 1):
            best_distribution = dist_stats_df["distribution"].unique()[0]
            best_param_type = dist_stats_df["param_type"].unique()[0]

            if self.verbose > 0:
                print(f"Only the {best_distribution} distribution was fitted with {best_param_type} "
                      f"parameters")

            # Convert to dictionary
            best_params = {best_distribution: [best_param_type]}

            if store_best_attribute:
                # Set attribute to the distribution and parameter type
                self.best_zone_distribution = best_params

            return best_params

        # Ensure the specified statistics exist in the columns
        for stat in [primary_stat, secondary_stat, tertiary_stat]:
            if stat not in dist_stats_df.columns:
                raise ValueError(f'Error: "{stat}" not found in DataFrame columns: '
                                 f"{list(dist_stats_df.columns)}")

        # Check if any samples are not in the distribution statistics
        missing_samples = np.setdiff1d(custom_sample_names, dist_stats_df["sample"].values)

        if len(missing_samples) > 0:
            raise ValueError(f"The following {len(missing_samples)} samples are missing in "
                             f"the distribution statistics: {','.join(missing_samples)}")

        # Columns in distribution statistics to calculate averages for
        results_columns = list(set(["AIC", "BIC", "KS_p_value", "KS_stat", "log_likelihood"]) &
                               set(dist_stats_df.columns))

        if primary_stat in ["KS_p_value"]:
            # Sort highest to lowest
            ascending = False
        else:
            # Sort lowest to highest
            ascending = True

        # Calculate the mean statistics per sample for each distribution and parameter type
        sample_averages = dist_stats_df.groupby(["sample",
                                                 "distribution",
                                                 "param_type"])[results_columns].mean().reset_index()
        # Average across samples
        dist_averages = sample_averages.groupby(["distribution",
                                                 "param_type"])[results_columns].mean().reset_index()
        dist_averages = dist_averages.sort_values(by = primary_stat, ascending = ascending)

        if store_best_attribute:
            # Save averaged distribution statistics to file
            mean_dist_stats_file = os.path.join(self.output_directories["output_stats"],
                                                "mean-distribution-stats.csv")
            dist_averages.to_csv(mean_dist_stats_file, header = True, index = False)

        if use_rank:
            if n_distributions > 1:
                # Find the best distribution per sample
                best_sample_dists = {}
                all_best_dist = []

                for bw_idx in self.sample_ids:
                    # Get rows for the sample
                    custom_sample_name = custom_sample_names[bw_idx]
                    sample_dist_df = dist_stats_df.loc[dist_stats_df["sample"] == custom_sample_name]
                    # Find the name of the distribution that performs best the most times
                    dist_name = self.findBestColumnValue(stats_df = sample_dist_df,
                                                         name_column = "distribution",
                                                         primary_stat = primary_stat,
                                                         secondary_stat = secondary_stat,
                                                         tertiary_stat = tertiary_stat)
                    all_best_dist.append(dist_name)
                    best_sample_dists[custom_sample_name] = dist_name

                if len(np.unique(all_best_dist)) == 1:
                    # One distribution consistently performed best
                    best_distribution = all_best_dist[0]
                else:
                    # Otherwise find the one that was best across samples
                    column_count = pd.Series(all_best_dist).value_counts()
                    count_1 = column_count.iloc[0]
                    count_2 = column_count.iloc[1]
                    name_1 = column_count.index[0]

                    if count_1 == count_2:
                        # Tied so record both
                        name_2 = column_count.index[1]
                        best_distribution = [name_1, name_2]
                    else:
                        best_distribution = name_1

            else:
                # Only one distribution fitted so set it as best for all samples and best overall
                best_distribution = list(np.unique(dist_stats_df["distribution"]))

            if n_param_types > 1:
                best_sample_params = {}
                all_best_params = dict(zip(best_distribution, [[]] * len(best_distribution)))
                best_params = {}

                # Find the best parameter type per sample
                for bw_idx in self.sample_ids:
                    custom_sample_name = custom_sample_names[bw_idx]
                    best_sample_params[custom_sample_name] = {}
                    # Get rows for the sample
                    sample_dist_df = dist_stats_df.loc[dist_stats_df["sample"] == custom_sample_name]

                    for dist_name in best_distribution:
                        # Find the parameter type that performs best the most times
                        param_type = self.findBestColumnValue(stats_df = sample_dist_df,
                                                              name_column = "param_type",
                                                              primary_stat = primary_stat,
                                                              secondary_stat = secondary_stat,
                                                              tertiary_stat = tertiary_stat)
                        all_best_params[dist_name].append(param_type)
                        best_sample_params[custom_sample_name][dist_name] = param_type

                for dist_name in best_distribution:
                    if len(np.unique(all_best_params[dist_name])) == 1:
                        # One parameter type consistently performed best
                        best_params[dist_name] = all_best_params[dist_name][0]
                    else:
                        # Otherwise find the one that was best across samples
                        column_count = pd.Series(all_best_params[dist_name]).value_counts()
                        count_1 = column_count.iloc[0]
                        count_2 = column_count.iloc[1]
                        name_1 = column_count.index[0]
                        if count_1 == count_2:
                            # Tied so record both
                            name_2 = column_count.index[1]
                            best_params[dist_name] = [name_1[0], name_2[0]]
                        else:
                            best_params[dist_name] = name_1

            else:
                # Only one parameter type tested
                best_param_type = [dist_stats_df["param_type"].loc[0]]
                best_params = dict(zip(best_distribution, [best_param_type] * len(best_distribution)))

        else:
            # Get row with the best distribution and parameter type
            top_row = dist_averages.iloc[0]
            best_params = {top_row["distribution"]: [top_row["param_type"]]}

        if store_best_attribute:
            # Set inferred attribute as best distribution(s) and parameter types
            self.best_zone_distribution = best_params

        return best_params

    def calculateZoneThreshold(self, dist_name = None, location = None, scale = None, zone_probability = None,
                               sample = None, chromosome = None, param_type = None,
                               reverse_transform = True):
        """
        Translate the zone probability to a threshold that can be compared against the signal
        for which a distribution was fitted.

        params:
            dist_name:         Name of the fitted distribution, e.g. "Norm".
            location:          Position of distribution. Can be set instead of providing a param_type.
            scale:             Measure of distribution spread. Can be set instead of providing a
                               param_type.
            zone_probability:  Probabilty threshold (between 0 to 1) from which the signal cut off is
                               dervied from the distribution fitted for signal zone prediction.
            sample:            Sample name or sample ID to calculate zone threshold for.
            chromosome:        Chromosome that distribution was fitted to.
            param_type:        Type of parameter used when fitting the distribution, i.e. 'scipy_fit',
                               'mean_fit' or 'median_fit'. Can be bypassed by setting custom location
                               and scale.
            reverse_transform: Whether to reverse log transformation if applied when fitting
                               distribution.
        """

        bw_idx = None

        if dist_name is None:
            dist_name = self.zone_distribution
        elif dist_name not in self.getSupportedDistributions():
            raise ValueError(f'Distribution "{dist_name}" is not a supported distribution')

        if zone_probability is None:
            # Use the set threshold
            zone_probability = self.zone_probability
        elif (zone_probability <= 0) or (zone_probability >= 1):
            raise ValueError("zone_probability must be set as a probability between 0 and 1")

        if (location == None) and (scale == None):
            if (sample != None) and (chromosome != None):
                if isinstance(sample, str):
                    # Convert sample name to sample index
                    bw_idx = self.sampleToIndex(sample)
                elif isinstance(sample, (int, np.integer)):
                    # Sample index was given
                    bw_idx = sample
                else:
                    raise ValueError("Unsupported type for sample")

                if param_type is None:
                    param_type = self.zone_param_type

                # Get custom sample name
                sample_name = self.getSampleNames(return_custom = True)[bw_idx]

                # Open the fitted distribution statistics
                dist_stats_df = self.getDistributionStats()

                sample_found = sample_name in np.array(dist_stats_df["sample"])
                chrom_found = chromosome in np.array(dist_stats_df["chrom"],
                                                     dtype = self.chromosomes.dtype)
                dist_found = dist_name in np.array(dist_stats_df["distribution"])
                params_found = param_type in np.array(dist_stats_df["param_type"])

                if not (sample_found & chrom_found & dist_found & params_found):
                    if self.verbose > 0:
                        print(f"Warning: {chromosome} {sample_name} with parameter type {param_type} "
                              f"was not found in the distribution statistics.")
                        print("Recreating combined distribution statistics.")

                    # Recreate the statistics
                    self.combineStats(stats_type = "distribution")
                    dist_stats_df = self.getDistributionStats()

                # Get fitted distribution for the sample and chromosome
                dist_stats_df = dist_stats_df[(dist_stats_df["sample"] == sample_name) &
                                              (dist_stats_df["chrom"] == chromosome) &
                                              (dist_stats_df["distribution"] == dist_name) &
                                              (dist_stats_df["param_type"] == param_type)]

                if len(dist_stats_df.index) == 0:
                    raise ValueError(f"{chromosome} {sample_name} with parameter "
                                     f"type {param_type} still missing.")

                # Set distribution parameters
                location = dist_stats_df["location"].iloc[0]
                scale = dist_stats_df["scale"].iloc[0]

            else:
                raise ValueError("If no location and scale are given, sample and chromosome "
                                 "must be given")

        elif location == None:
            raise ValueError("Location cannot be None is scale is set")
        elif scale == None:
            raise ValueError("Scale cannot be None is location is set")

        # Get the scipy distribution
        distribution = self.scipy_distributions[dist_name]
        # Calculate the threshold from the fitted distribution
        zone_threshold = distribution.ppf(zone_probability, loc = location, scale = scale)

        if self.log_transform and reverse_transform:
            # Reverse log transformation if applied
            zone_threshold *= np.e

        if sample is not None:
            if bw_idx is None:
                if isinstance(sample, str):
                    # Convert sample name to sample index
                    bw_idx = self.sampleToIndex(sample)
                elif isinstance(sample, (int, np.integer)):
                    # Sample index was given
                    bw_idx = sample
                else:
                    raise ValueError("Unsupported type for sample")

            if self.mean_genome_signals[bw_idx] < 0:
                # Flip sign if signal is negative
                zone_threshold *= -1
        elif np.all(self.mean_genome_signals < 0):
            # Assume signal is negative because all samples are negative
            zone_threshold *= -1

        elif np.any(self.mean_genome_signals < 0) and (self.verbose > 0):
            # Some samples are positive, and others are negative
            print("Warning: Sample was not given so cannot determine sign. Returning the absolute "
                  "value of the threshold")

        return zone_threshold

    def reverseZoneThreshold(self, dist_name, zone_threshold, location = None, scale = None,
                             bw_idx = None, chromosome = None, param_type = None,):
        """
        Convert a zone threshold back to a probability using the cumulative distribution function.

        params:
            dist_name:         Name of the fitted distribution, e.g. "Norm".
            zone_threshold:    Threshold calculated from fitted distribution at a given zone probabilty.
            location:          Position of distribution. Can be set instead of providing a param_type.
            scale:             Measure of distribution spread. Can be set instead of providing a
                               param_type.
            bw_idx:            Sample ID to calculate zone threshold for.
            chromosome:        Chromosome that distribution was fitted to.
            param_type:        Type of parameter used when fitting the distribution, i.e. 'scipy_fit',
                               'mean_fit' or 'median_fit'. Can be bypassed by setting custom location
                               and scale.
        """

        if dist_name not in self.getSupportedDistributions():
            raise ValueError(f'Distribution "{dist_name}" is not a supported distribution')

        if (location == None) and (scale == None):
            if (bw_idx != None) and (chromosome != None):
                if param_type is None:
                    param_type = self.zone_param_type

                sample_name = self.getSampleNames(return_custom = True)[bw_idx]

                # Open the fitted distribution statistics
                dist_stats_df = self.getDistributionStats()

                sample_found = sample_name in np.array(dist_stats_df["sample"])
                chrom_found = chromosome in np.array(dist_stats_df["chrom"],
                                                     dtype = self.chromosomes.dtype)
                dist_found = dist_name in np.array(dist_stats_df["distribution"])
                params_found = param_type in np.array(dist_stats_df["param_type"])

                if not (sample_found & chrom_found & dist_found & params_found):
                    if self.verbose > 0:
                        print(f"Warning: {chromosome} {sample_name} with parameter type {param_type} "
                              f"was not found in the distribution statistics.")
                        print("Recreating combined distribution statistics.")

                    # Recreate the statistics
                    self.combineStats(stats_type = "distribution")
                    dist_stats_df = self.getDistributionStats()

                # Get fitted distribution for the sample and chromosome
                dist_stats_df = dist_stats_df[(dist_stats_df["sample"] == sample_name) &
                                              (dist_stats_df["chrom"] == chromosome) &
                                              (dist_stats_df["distribution"] == dist_name) &
                                              (dist_stats_df["param_type"] == param_type)]

                if len(dist_stats_df.index) == 0:
                    raise ValueError(f"{chromosome} {sample_name} with parameter "
                                     f"type {param_type} still missing.")

                # Set distribution parameters
                location = dist_stats_df["location"].iloc[0]
                scale = dist_stats_df["scale"].iloc[0]

            else:
                raise ValueError("If no location and scale are given, bw_idx, chromosome "
                                 "must be given")

        elif location == None:
            raise ValueError("Location cannot be None is scale is set")
        elif scale == None:
            raise ValueError("Scale cannot be None is location is set")

        if self.log_transform:
            # Reverse log transformation if applied
            zone_threshold /= np.e

        # Get the scipy distribution
        distribution = self.scipy_distributions[dist_name]
        # Compute the probability
        zone_probability = distribution.cdf(zone_threshold, loc = location, scale = scale)

        return zone_probability

    def calculateQualityThresholds(self, chromosome, sample_names = []):
        """
        For each sample, set a chromosome quality filter threshold based on:
        1) A scaled average signal across the genome
        2) A scaled average signal across the chromosome
        3) Signal equivalent to more than 10 overlapping fragments being detected

        params:
            chromosome:   Name of chromosome to calculate the quality filters for.
            sample_names: List of sample names. If not set, all samples are used.
        """

        if sample_names:
            sample_ids = [self.sampleToIndex(s) for s in sample_names]
        else:
            sample_names = self.getSampleNames(return_custom = True)
            sample_ids = self.sample_ids

        chrom_fragments, chrom_means, global_means = self.getChromFragMean(chromosome = chromosome,
                                                                           sample_ids = sample_ids)

        quality_thresholds = {}

        for idx, (sample_id, sample_name) in enumerate(zip(sample_ids, sample_names)):
            # Check if signal is positive or negative
            if self.mean_genome_signals[sample_id] >= 0:
                # Set quality threshold for positive signal
                quality_thresholds[sample_name] = max(global_means[idx] * 1.5,
                                                      chrom_means[idx] * 1.5,
                                                      chrom_fragments[idx] * 10)
            else:
                # Set quality threshold for negative signal
                quality_thresholds[sample_name] = min(global_means[idx] * 1.5,
                                                      chrom_means[idx] * 1.5,
                                                      chrom_fragments[idx] * 10)

        return quality_thresholds

    def signalToZones(self, bw_idx, chromosome, dist_name, param_type,
                      signal_type = "signal_transformed", zone_probability = None, extend_depth = [0],
                      merge_depth = 0, min_region_bps = 35, quality_threshold = None, min_different_bps = 5,
                      round_to_bins = True):
        """
        Extract signal zone, i.e. coordinates of regions predicted to contain signal.

        params:
            bw_idx:                Sample ID to extract predicted regions of signal for.
            chromosome:            The chromosome to get signal zone coordinates for.
            dist_name:             Name of the distribution to fit from which zones are derived.
            param_type:            Type of parameters for fitting the distribution, i.e. 'scipy_fit',
                                   'mean_fit' or 'median_fit'.
            signal_type:           Either 'transformed' to fit based on smoothed (and under
                                   recommendation log transformed and downsampled) data, or 'signal'
                                   to fit on the original signal.
            zone_probability:      Probabilty threshold (between 0 to 1) from which the signal cut off
                                   is dervied from the distribution fitted for signal zone prediction.
            extend_depth:          List of numbers of base pairs to add either side padded predicted signal
                                   zones. e.g. extend_depth = [1000, 2000] predicts two types of padded
                                   zones with 1,000bp and 2,000bp padding.
            merge_depth:           Minimum distance between two zones for them to be combined into one.
            min_region_bps:        Minimum size of a region initially predicted to have signal, i.e.
                                   the number of base pairs that must consecutively exceed the zone
                                   threshold. The zone is likely to be larger than this if rounding
                                   region coordinates to the nearest bins and adding one or more bins
                                   worth of padding.
            quality_threshold:     Set as a number to filter out zones with insufficient signal.
            min_different_bps:     If using the quality filter, set the minimum number of different
                                   base pairs that need to be found consecutively for a signal to be
                                   considered good quality.
            round_to_bins:         Whether to round region coordinates to the nearest bin coordinates,
                                   e.g. [74,756, 90,474] to [74,000, 91,000] for 1,000 base pair bins.
        """

        # Get the name of the sample according to its ID
        custom_sample_name = self.getSampleNames(return_custom = True)[bw_idx]
        file_sample_name = self.file_sample_names[bw_idx]
        chrom_size = self.chrom_sizes[chromosome]

        if param_type not in self.param_types:
            raise ValueError(f'Unknown parameter type "{param_type}". '
                             f"Options include {', '.join(self.param_types)}.")

        if zone_probability is None:
            zone_probability = self.zone_probability
        elif (zone_probability <= 0) or (zone_probability >= 1):
            raise ValueError("zone_probability must be set as a probability between 0 and 1")

        if self.verbose > 0:
            print(f"Predicting signal zones for {chromosome} {custom_sample_name} "
                  f"({bw_idx + 1}/{len(self.sample_names)})")

        if signal_type == "signal":
            # Open original signal
            signal = self.signalReader(bw_idx = bw_idx,
                                       start_idx = 0,
                                       end_idx = -1,
                                       chromosome = chromosome,
                                       pad_end = True,
                                       verbose = 0)

            if self.blacklist is not None:
                blacklist_coords = np.array(self.getBlacklist(chromosome = chromosome)[["start", "end"]])

                if len(blacklist_coords) > 0:
                    # Mask blacklisted regions
                    for start, end in blacklist_coords:
                        signal[start:end] = 0

        elif signal_type == "signal_transformed":
            # Open smoothed signal
            chrom_signal_dir = os.path.join(self.output_directories["smooth_signal"], chromosome)
            signal = self.loadGzip(file_name = os.path.join(chrom_signal_dir,
                                   f"smooth-signal_{file_sample_name}"))

        else:
            raise ValueError(f"Unknown signal_type {signal_type}.\n"
                             f'signal_type must be set as either "transformed" to predict zones from '
                             f'the smoothed signal, or "signal" to predict from the original signal.')

        # Check if signal is positive or negative
        if self.mean_genome_signals[bw_idx] < 0:
            negative = True
        else:
            negative = False

        # Calculate the threshold from the fitted distribution
        zone_threshold = self.calculateZoneThreshold(sample = bw_idx,
                                                     chromosome = chromosome,
                                                     dist_name = dist_name,
                                                     param_type = param_type,
                                                     zone_probability = zone_probability)

        # Get values which exceed the zone threshold (or reverse for negative)
        threshold_mask = np.abs(signal) > np.abs(zone_threshold)

        # Combine with mask that excludes positions with consecutive zeros
        signal_mask = self.createSignalMask(bw_idx = bw_idx,
                                            chromosome = chromosome,
                                            mask_size = len(signal))
        threshold_mask = threshold_mask & signal_mask

        # Exclude any masked base pair
        signal_idxs = np.where(threshold_mask)[0]
        del signal_mask
        del signal

        if len(extend_depth) > 0 and round_to_bins:
            pad_zones = True
        else:
            pad_zones = False

        if len(signal_idxs) == 0:
            if self.verbose > 0:
                print(f"Warning: No zones found for {chromosome} {custom_sample_name} as no signal "
                      f"exceeded the zone threshold of {np.round(zone_threshold, 3)}")

            # Set empty placeholders
            unpadded_signal_zones = np.empty((0,2), dtype = np.uint32)

            if pad_zones:
                padded_signal_zones = {ext: np.empty((0,2), dtype = np.uint32) for ext in extend_depth}

        else:
            # Find sequential indexes of signal and keep the start and end as coordinates
            # e.g. for [noise, signal, signal, signal, noise, noise] find [1,3]
            zone_coords = np.split(signal_idxs, np.where(np.diff(signal_idxs) != 1)[0] + 1)
            del signal_idxs
            zone_coords = np.array([np.array([pair[0], pair[-1]]) for pair in zone_coords],
                                    dtype = np.uint32)
            # Filter to find those where the size exceeds a minimum number of base pairs
            zone_coords = zone_coords[np.where(np.diff(zone_coords) >= min_region_bps)[0]]

            if isinstance(quality_threshold, (int, float, np.integer, np.floating)):
                # Use absolute value of the quality control threshold
                quality_filter = True
                abs_quality_threshold = np.abs(quality_threshold)

            else:
                # Allow all coordinates to pass quality control step if no filter applied
                quality_filter = False
                passed_qc = True

            # Initialise list to store coordinates predicted to have signal prior to padding
            unpadded_signal_zones = []

            if pad_zones:
                # Record coordinates of signal after padding with each extension
                padded_signal_zones = {ext: [] for ext in extend_depth}

            # Iterate over zones prior to filtering or padding
            for start, end in zone_coords:
                # Quality filtering only keep zones with a minimum number of consecutive base pairs
                # over the quality threshold
                if quality_filter:
                    # Read signal within zone's coordinates
                    zone_signal = self.signalReader(bw_idx, chromosome, start_idx = start, end_idx = end)

                    if negative:
                        zone_signal *= -1

                    # Initialise counter
                    signal_count = 0
                    previous_value = 0
                    # Record whether the zone passed quality control
                    passed_qc = False

                    # Check values in the zone's signal until either part of the signal is determined as
                    # good quality or until the last value
                    for value in zone_signal:
                        if previous_value != value:
                            if value >= abs_quality_threshold:
                                # Increment the counter if a new value is found that is above the
                                # noise threshold
                                signal_count += 1
                                if signal_count == min_different_bps:
                                    # If enough different values were found, the region passes quality
                                    # control
                                    passed_qc = True
                                    break
                            else:
                                # Reset the counter as value was below the threshold
                                signal_count = 0

                        # Keep record of the current value to check for consecutive duplication
                        previous_value = value

                if passed_qc:
                    # Convert types to prevent overflow warning
                    start = int(start)
                    end = int(end)

                    # Check if any unpadded zones recorded
                    if len(unpadded_signal_zones) == 0:
                        # Record the first
                        unpadded_signal_zones.append([start, end])
                    # Check if new start is within a set distance of the previous stop
                    elif start <= (unpadded_signal_zones[-1][1] + merge_depth):
                        # Found continuation so extend the previous zone's boundary
                        unpadded_signal_zones[-1][1] = end
                    # Check that the new zone is not equivalent to the previous one
                    elif end != unpadded_signal_zones[-1][1]:
                        # Record the new zone if different
                        unpadded_signal_zones.append([start, end])

                    if pad_zones:
                        for ext in extend_depth:
                            pad_start = start
                            pad_end = end

                            if round_to_bins:
                                # Add padding and round start down to the nearest bin / round end up to
                                # the nearest bin
                                pad_start = int(max(0, np.floor((pad_start - ext) /
                                                                self.pad_bin_size)) * self.pad_bin_size)
                                pad_end = int(min(chrom_size, (np.ceil((pad_end + ext) /
                                                               self.pad_bin_size)) * self.pad_bin_size))

                            else:
                                # Only add padding
                                pad_start = max(0, pad_start - ext)
                                pad_end = min(chrom_size, pad_end + ext)

                            # Record the zone after padding
                            if len(padded_signal_zones[ext]) == 0:
                                padded_signal_zones[ext].append([pad_start, pad_end])
                            elif pad_start <= (padded_signal_zones[ext][-1][1] + merge_depth):
                                padded_signal_zones[ext][-1][1] = pad_end
                            elif pad_end != padded_signal_zones[ext][-1][1]:
                                padded_signal_zones[ext].append([pad_start, pad_end])

            # Convert to numpy array
            unpadded_signal_zones = np.array(unpadded_signal_zones, dtype = np.uint32).reshape(-1, 2)

            if pad_zones:
                for ext in extend_depth:
                    padded_signal_zones[ext] = np.array(padded_signal_zones[ext], dtype = np.uint32).reshape(-1, 2)

            if self.verbose > 0:
                n_unpad_zones = unpadded_signal_zones.shape[0]

                if n_unpad_zones > 0:
                    message = f"Keeping {n_unpad_zones} unpadded"

                    if pad_zones:
                        for ext in extend_depth:
                            n_pad_zones = padded_signal_zones[ext].shape[0]

                            if ext == extend_depth[-1]:
                                message += " and "
                            else:
                                message += ", "

                            message += f"{n_pad_zones} {ext}bp padded "

                    message += f"zone{'s' if n_unpad_zones != 1 else ''} for {chromosome} {custom_sample_name}"
                    print(message)

                else:
                    print(f"No signal zones found for {chromosome} {custom_sample_name}")

        unpadded_zones_file = os.path.join(self.output_directories["signal_zones"],
                                           chromosome,
                                           "Unpadded",
                                           f"unpadded-zones_{file_sample_name}")

        # Save zones to file
        self.saveGzip(file_name = unpadded_zones_file,
                      array = unpadded_signal_zones)
        self.calculateZoneStats(bw_idx = bw_idx,
                                chromosome = chromosome,
                                use_padded = False,
                                use_merged = False,
                                zones = unpadded_signal_zones,
                                exclude_zero = self.exclude_zero,
                                zone_remove_percent = self.zone_remove_percent)

        if pad_zones:
            for ext in extend_depth:
                padded_zones_file = os.path.join(self.output_directories["signal_zones"],
                                                 chromosome, f"Padded_{ext}",
                                                 f"padded-{ext}-zones_{file_sample_name}")

                self.saveGzip(file_name = padded_zones_file,
                              array = padded_signal_zones[ext])
                self.calculateZoneStats(bw_idx = bw_idx,
                                        chromosome = chromosome,
                                        use_padded = True,
                                        use_merged = False,
                                        zones = padded_signal_zones[ext],
                                        exclude_zero = self.exclude_zero,
                                        zone_remove_percent = self.zone_remove_percent,
                                        extend_depth = ext)

    def mergeOverlapZones(self, chromosome = "", chrom_zones = np.array([]), sample_ids = np.array([]),
                          padded_zones = False, extend_depth = None, merged_zones_file = "", verbose = 0):
        """
        Combine predicted regions of signal across samples.

        params:
            chromosome:         Chromosome to merge zones for (required if opening zones from file).
            chrom_zones:        Optionally provide array of pairs of start and end coordinates of zones
                                for the chromosome. Otherwise zones are opened from file.
            sample_ids:         If no custom coordinates given, set as an array of sample indexes to
                                merge zones for (use all samples by default).
            padded_zones:       Set as True to open padded zones, or False for unpadded zones.
            extend_depth:       Number of base-pairs of padding for padded zones.
            merged_zones_file:  If a file name is given, merged zones are saved to file. Otherwise the
                                array of zones is returned.
            verbose:            Set at a value exceeding 0 to print progress/error messages.

        returns:
            merged_zones: If no output file was given, return 2D array of merged zone coordinates.
                          Otherwise, save to file and return nothing.
        """

        # Check if coordinates provided
        if len(chrom_zones) > 0:
            custom_coords = True
        else:
            custom_coords = False

            if chromosome == "":
                raise ValueError(f"Chromosome must be specified to read "
                                 f"{'padded' if padded_zones else 'unpadded'} zones from file")

            if len(sample_ids) == 0:
                # Use all samples
                sample_ids = self.sample_ids

            if padded_zones:
                if extend_depth is None:
                    if hasattr(self, "bin_size"):
                        if self.pad_bin_size != self.bin_size:
                            # Cannot determine which padded zones to merge due to two bin sizes
                            raise ValueError("extend_depth must be set as an integer")

                    extend_depth = self.extend_n_bins * self.pad_bin_size

                if not isinstance(extend_depth, (int, np.integer)):
                    raise ValueError("extend_depth must be set as an integer")

                zones_dir = os.path.join(self.output_directories["signal_zones"],
                                         chromosome, f"Padded_{extend_depth}")
                file_prefix = f"padded-{extend_depth}-zones"
                zones_name = f"padded {extend_depth}bp"
            else:
                zones_dir = os.path.join(self.output_directories["signal_zones"],
                                         chromosome, "Unpadded")
                file_prefix = "unpadded-zones"
                zones_name = "unpadded"

            chrom_zones = []

            for bw_idx in sample_ids:
                # Open zones for the sample
                sample_zones = self.readArrayFile(bw_idx = bw_idx,
                                                  directory = zones_dir,
                                                  file_prefix = file_prefix)[1]

                if len(sample_zones) > 0:
                    chrom_zones.append(sample_zones)

        if len(chrom_zones) > 0:
            # Combine regions and sort by start position
            chrom_zones = np.vstack(chrom_zones)
            chrom_zones = chrom_zones[np.lexsort((chrom_zones[:, 1], chrom_zones[:, 0]))]

            if verbose > 0:
                if custom_coords:
                    print("Merging coordinates")
                else:
                    print(f"Merging {zones_name} zones for {chromosome}")

            # Combine overlapping regions
            merged_zones = [chrom_zones[0]]

            for row_idx in range(1, len(chrom_zones)):
                # Check if new start is less than or equal to previous end
                if (chrom_zones[row_idx][0] <= merged_zones[-1][1]):
                    # Check if new end exceeds previous end
                    if chrom_zones[row_idx][1] > merged_zones[-1][1]:
                        # Extend the end coordinate of the current range
                        merged_zones[-1][1] = chrom_zones[row_idx][1]
                else:
                    # New range did not overlap so add it to the end
                    merged_zones.append(chrom_zones[row_idx])

            # Convert to array
            merged_zones = np.vstack(merged_zones)

            if verbose > 0:
                if custom_coords:
                    print(f"Merging created {len(merged_zones)} regions")
                else:
                    print(f"Merging created {len(merged_zones)} "
                          f"{zones_name} zones for {chromosome}")

        else:
            # Set as empty array to record that no reliable signal was detected
            # across samples for this chromosome
            merged_zones = np.empty((0,2), dtype = np.uint32)

            if verbose > 0:
                if custom_coords:
                    print("No merged coordinates found")
                else:
                    print(f"No merged {zones_name} zones found for {chromosome}... "
                          f"this could be due to low coverage across this chromosome.")

        if merged_zones_file:
            # Save merged zones to file
            self.saveGzip(file_name = merged_zones_file,
                          array = merged_zones)
        else:
            # Return array
            return merged_zones

    def setDefaultBestParams(self, best_params):
        """
        If multiple parameters fitted equally well, select one.

        params:
            best_params: List of parameter types.
        """

        # Count the number of inferred best parameter types (usually only one)
        n_best_params = len(best_params)

        if n_best_params > 1:
            # Default to median as robust to outliers
            if "median_fit" in best_params:
                param_type = "median_fit"
            elif "scipy_fit" in best_params:
                param_type = "scipy_fit"
            else:
                # Set the type of parameters to use
                param_type = best_params[0]
        else:
            raise ValueError("best_params was empty")

        return param_type

    def predictSignalZones(self, chromosomes = [], zone_distribution = None, param_type = None,
                           extend_depth = None, merge_depth = None, round_to_bins = True,
                           replace_existing = False):
        """
        Separates predicted regions of chromosome signal (signal zones) from noise per sample.

        params:
            chromosome:        List of chromosomes to predict signal zones for.
            zone_distribution: Set to use a specific distribution, otherwise a preset or default
                               distribution is used. If set as "infer", the fitted distribution with
                               the lowest Kolmogorov-Smirnov test statistic is used.
            param_type:        Set to use of a specific parameter type to fit the distribution, otherwise
                               the preset or default parameters are used. If set as "infer", the paramters
                               that fitted the distribution with the lowest Kolmogorov-Smirnov test statistic
                               are used.
            extend_depth:      Number of base pairs to add either end of each predicted zone. Set this as zero
                               to add no padding, an integer for custom padding, or leave unset and to derive
                               it as extend depth = (number of bins to extend by) * (padding bin size).
            merge_depth:       Minimum distance between two zones for them to be combined into one.
            round_to_bins:     Whether to round signal zone coordinates to the nearest full sized padded bins.
            replace_existing:  Whether to overwrite previously created files.
        """

        custom_sample_names = self.getSampleNames(return_custom = True)

        if len(chromosomes) == 0:
            chromosomes = self.chromosomes

        if len(self.sample_names) > 1:
            # Only create merged zones if processing more than one sample
            create_merged = True
        else:
            create_merged = False

        if extend_depth is None:
            if self.extend_n_bins < 1:
                self.extend_n_bins = 1

            # Create zones rounded to the padded bin size and then extended by one or more bins
            extend_depth = [self.extend_n_bins * self.pad_bin_size]

            if hasattr(self, "bin_size"):
                if self.pad_bin_size != self.bin_size:
                    # Create version of zones with another bin size
                    extend_depth.append(self.extend_n_bins * self.bin_size)

        elif isinstance(extend_depth. int):
            if extend_depth > 0:
                # Add custom extension
                extend_depth = [extend_depth]
            else:
                # Disable extension
                extend_depth = [0]

        else:
            raise ValueError("extend_depth must be set as a list or array of integers, or None to "
                             "derived the extend depth of padded zones")

        extend_depth = np.array(extend_depth, dtype = np.uint32)

        if merge_depth is None:
            merge_depth = self.merge_depth
        else:
            self.setMergeDepth(merge_depth)

        if (len(extend_depth) > 0) and round_to_bins:
            pad_zones = True
        else:
            pad_zones = False

        if zone_distribution is None:
            # Use preset distribution
            zone_distribution = self.zone_distribution

        if zone_distribution == "infer":
            if self.best_zone_distribution is None:
                # Predict the best distribution and parameter type
                best_zone_distribution = self.inferBestDistribution()
            else:
                best_zone_distribution = self.best_zone_distribution

            # Count the number of best distributions (one for the majority of cases)
            best_dist_names = list(best_zone_distribution.keys())
            n_best_dists = len(best_zone_distribution.keys())

            if n_best_dists > 1:
                print(f"{n_best_dists} best distributions were inferred.")
                print("Please manually select one by setting zone_distribution to continue.")
                print(f'Best distributions include: {", ".join(best_dist_names)}')
                return None
            else:
                # Set the name of the best distribution
                zone_distribution = list(best_zone_distribution.keys())[0]

            # Set the type of parameters to use
            param_type = self.setDefaultBestParams(best_zone_distribution[zone_distribution])

        elif param_type is None:
            # Use preset parameter type
            param_type = self.zone_param_type

        if param_type == "infer":
            # Using the given distribution, estimate the best parameter type
            best_zone_distribution = self.inferBestDistribution(zone_distribution = zone_distribution)
            param_type = self.setDefaultBestParams(best_zone_distribution[zone_distribution])

        # Create tuples of chromosomes and samples to process
        process_chrom_bws = []
        process_chroms = []

        for chrom in chromosomes:
            # Check if unpadded zones have been created
            chrom_unpadded_zones_dir = os.path.join(self.output_directories["signal_zones"],
                                                    chrom, "Unpadded")
            check_dirs = [chrom_unpadded_zones_dir]
            file_regex = "^unpadded-zones_*|"

            if pad_zones:
                # Also check for padded zones
                for ext in extend_depth:
                    # Extended padded zones
                    chrom_padded_zones_dir = os.path.join(self.output_directories["signal_zones"],
                                                          chrom, f"Padded_{ext}")
                    check_dirs.append(chrom_padded_zones_dir)
                    file_regex += f"^padded-{ext}-zones_*|"

            file_regex += r"\.npy\.gz|"

            # Find indexes of samples where zones have not yet been saved to file
            incomplete_bw_idxs = self.findCurrentFiles(directories = check_dirs,
                                                       file_names_regex = file_regex,
                                                       replace_existing = replace_existing)

            if len(incomplete_bw_idxs) > 0:
                process_chroms.append(chrom)

                for bw_idx in incomplete_bw_idxs:
                    # Record that zones need to be prediced for the sample and chromosome
                    process_chrom_bws.append((chrom, bw_idx))

            for bw_idx in np.setdiff1d(self.sample_ids, incomplete_bw_idxs):
                # Also check that signal statistics exist for samples with zones
                stats_file = os.path.join(self.output_directories["signal_stats"], chrom,
                                          f"signal-stats_{self.file_sample_names[bw_idx]}.csv.gz")

                if os.path.isfile(stats_file):
                    try:
                        # Attempt to read the statistics for the sample for a specific chromosome
                        stat_columns = pd.read_csv(stats_file, compression = "gzip")["signal_type"].tolist()

                        # Check if expected statistics exist
                        missing_stats = "signal_unpadded_sample_zones" not in stat_columns

                        if pad_zones:
                            for ext in extend_depth:
                                missing_stats |= f"signal_padded_{ext}_sample_zones" not in stat_columns

                        if create_merged:
                            missing_stats |= "signal_unpadded_merged_zones" not in stat_columns

                            if pad_zones:
                                for ext in extend_depth:
                                    missing_stats |= f"signal_padded_{ext}_merged_zones" not in stat_columns

                        # Check if the expected statistics exist
                        if missing_stats:
                            process_chrom_bws.append((chrom, bw_idx))

                            if chrom not in process_chroms:
                                process_chroms.append(chrom)

                    except Exception as e:
                        print(f"Cannot find statistics for {custom_sample_names[bw_idx]}")
                        raise e
                else:
                    raise FileNotFoundError(f"Statistics file does not exist for {custom_sample_names[bw_idx]} "
                                            f"{chrom}")

        if len(process_chrom_bws) > 0:
            if self.verbose > 0:
                print(f"Set to predict signal zones using {zone_distribution} distribution, "
                      f'{param_type.replace("_fit", "")} parameters and {round(self.zone_probability, 3)} '
                      f"zone probability")

            if self.interleave_sizes:
                process_chrom_bws = self.interleaveChroms(process_chrom_bws)

            if self.quality_filter:
                quality_thresholds = {}

                for chrom in process_chroms:
                    # Calculate chromosome quality filter threshold per sample
                    quality_thresholds[chrom] = self.calculateQualityThresholds(chrom)
            else:
                quality_threshold = None

            if self.kernel is None:
                # Smoothing was not applied
                signal_type = "signal"
            else:
                # Predict based on smoothed signal
                signal_type = "signal_transformed"

            if (self.n_cores > 1) and (len(self.sample_ids) > 1):
                # Predict regions of signal per sample
                zone_processes = []

                with ProcessPoolExecutor(self.n_cores) as executor:
                    for chrom, bw_idx in process_chrom_bws:
                        sample_name = custom_sample_names[bw_idx]

                        if self.quality_filter:
                            quality_threshold = quality_thresholds[chrom][sample_name]

                        zone_processes.append(executor.submit(self.signalToZones,
                                                              bw_idx = bw_idx,
                                                              chromosome = chrom,
                                                              dist_name = zone_distribution,
                                                              param_type = param_type,
                                                              signal_type = signal_type,
                                                              zone_probability = self.zone_probability,
                                                              extend_depth = extend_depth,
                                                              merge_depth = merge_depth,
                                                              min_region_bps = self.min_region_bps,
                                                              quality_threshold = quality_threshold,
                                                              min_different_bps = self.min_different_bps,
                                                              round_to_bins = round_to_bins))

                    if self.checkParallelErrors(zone_processes):
                        raise RuntimeError("predictSignalZones failed to complete. To debug, see trace above.")

                    if create_merged:
                        # Release memory
                        del zone_processes
                        gc.collect()
                        merge_processes = []

                        # Merge zones across sample per chromosome
                        for chrom in process_chroms:
                            unpadded_merged_file = os.path.join(self.output_directories["signal_zones"],
                                                                chrom, "Unpadded", "unpadded-merged-zones.npy.gz")
                            merge_processes.append(executor.submit(self.mergeOverlapZones,
                                                                   chromosome = chrom,
                                                                   padded_zones = False,
                                                                   merged_zones_file = unpadded_merged_file,
                                                                   verbose = self.verbose))

                            if pad_zones:
                                for ext in extend_depth:
                                    padded_merged_file = os.path.join(self.output_directories["signal_zones"],
                                                                     chrom, f"Padded_{ext}", f"padded-{ext}-merged-zones.npy.gz")
                                    merge_processes.append(executor.submit(self.mergeOverlapZones,
                                                                           chromosome = chrom,
                                                                           padded_zones = True,
                                                                           merged_zones_file = padded_merged_file,
                                                                           verbose = self.verbose))

                        if self.checkParallelErrors(merge_processes):
                            raise RuntimeError("predictSignalZones failed to complete. To debug, see trace above.")

                        del merge_processes
                        gc.collect()
                        stats_processes = []

                        if self.verbose > 0:
                            print("Calculating zone statistics for merged unpadded zones")

                        merged_zones = {}

                        for chrom in process_chroms:
                            # Open unpadded merged zone coordinates
                            merged_zones[chrom] = self.getMergedZones(chromosome = chrom,
                                                                      get_padded = False,
                                                                      return_df = False)

                        for chrom, bw_idx in process_chrom_bws:
                            # Get merged zone coordinates
                            zones = merged_zones[chrom]

                            if len(zones) > 0:
                                zones = zones["unpadded"]
                            else:
                                raise ValueError(f"Missing merged zones for {chrom}")

                            stats_processes.append(executor.submit(self.calculateZoneStats,
                                                                   bw_idx = bw_idx,
                                                                   chromosome = chrom,
                                                                   use_padded = False,
                                                                   use_merged = True,
                                                                   zones = zones,
                                                                   exclude_zero = self.exclude_zero,
                                                                   zone_remove_percent = self.zone_remove_percent))

                        if self.checkParallelErrors(stats_processes):
                            raise RuntimeError("predictSignalZones failed to complete. To debug, see trace above.")

                        if pad_zones:
                            # Also save padded zone stats
                            gc.collect()
                            stats_processes = []

                            if self.verbose > 0:
                                print("Calculating zone statistics for merged padded zones")

                            # Separate loop to prevent signal stats files being accessed simultaneously for the same sample
                            for ext in extend_depth:
                                merged_zones = {}

                                for chrom in process_chroms:
                                    # Open padded merged zone coordinates
                                    merged_zones[chrom] = self.getMergedZones(chromosome = chrom,
                                                                              get_unpadded = False,
                                                                              extend_depth = ext,
                                                                              return_df = False)[f"padded_{ext}"]

                                for chrom, bw_idx in process_chrom_bws:
                                    stats_processes.append(executor.submit(self.calculateZoneStats,
                                                                           bw_idx = bw_idx,
                                                                           chromosome = chrom,
                                                                           use_padded = True,
                                                                           use_merged = True,
                                                                           zones = merged_zones[chrom],
                                                                           exclude_zero = self.exclude_zero,
                                                                           zone_remove_percent = self.zone_remove_percent,
                                                                           extend_depth = ext))

                                if self.checkParallelErrors(stats_processes):
                                    raise RuntimeError("predictSignalZones failed to complete. To debug, see trace above.")

            else:
                # Run sequentially rather than using parallelisation
                sample_name = custom_sample_names[bw_idx]

                for chrom, bw_idx in process_chrom_bws:
                    sample_name = custom_sample_names[bw_idx]

                    if self.quality_filter:
                        quality_threshold = quality_thresholds[chrom][sample_name]

                    self.signalToZones(bw_idx = bw_idx,
                                       chromosome = chrom,
                                       dist_name = zone_distribution,
                                       param_type = param_type,
                                       signal_type = signal_type,
                                       zone_probability = self.zone_probability,
                                       extend_depth = extend_depth,
                                       merge_depth = merge_depth,
                                       min_region_bps = self.min_region_bps,
                                       quality_threshold = quality_threshold,
                                       round_to_bins = round_to_bins)

                if create_merged:
                    if self.verbose > 0:
                        print("Calculating zone statistics for merged zones")

                    for chrom in process_chroms:
                        unpadded_merged_file = os.path.join(self.output_directories["signal_zones"],
                                                            chrom,
                                                            "Unpadded",
                                                            "unpadded-merged-zones.npy.gz")
                        self.mergeOverlapZones(chromosome = chrom,
                                               padded_zones = False,
                                               merged_zones_file = unpadded_merged_file,
                                               verbose = self.verbose)

                        if pad_zones:
                            for ext in extend_depth:
                                padded_merged_file = os.path.join(self.output_directories["signal_zones"],
                                                                  chrom, f"Padded_{ext}", f"padded-{ext}-merged-zones.npy.gz")
                                self.mergeOverlapZones(chromosome = chrom,
                                                       padded_zones = True,
                                                       merged_zones_file = padded_merged_file,
                                                       verbose = self.verbose)

                    merged_zones = {}

                    for chrom in process_chroms:
                        # Open unpadded merged zone coordinates
                        merged_zones[chrom] = self.getMergedZones(chromosome = chrom,
                                                                  get_padded = False,
                                                                  return_df = False)

                    for chrom, bw_idx in process_chrom_bws:
                        # Get merged zone coordinates
                        zones = merged_zones[chrom]

                        if len(zones) > 0:
                            zones = zones["unpadded"]
                        else:
                            raise ValueError(f"Missing merged zones for {chrom}")

                        self.calculateZoneStats(bw_idx = bw_idx,
                                                chromosome = chrom,
                                                use_padded = False,
                                                use_merged = True,
                                                zones = zones,
                                                exclude_zero = self.exclude_zero,
                                                zone_remove_percent = self.zone_remove_percent)

                    if pad_zones:
                        for ext in extend_depth:
                            merged_zones = {}

                            for chrom in process_chroms:
                                # Open padded merged zone coordinates
                                merged_zones[chrom] = self.getMergedZones(chromosome = chrom,
                                                                          get_unpadded = False,
                                                                          return_df = False)[f"padded_{ext}"]

                            for chrom, bw_idx in process_chrom_bws:
                                self.calculateZoneStats(bw_idx = bw_idx,
                                                        chromosome = chrom,
                                                        use_padded = True,
                                                        use_merged = True,
                                                        zones = merged_zones[chrom],
                                                        exclude_zero = self.exclude_zero,
                                                        zone_remove_percent = self.zone_remove_percent,
                                                        extend_depth = ext)

        elif self.verbose > 0:
            if len(chromosomes) == 1:
                chromosomes_name = chromosomes[0]
            else:
                chromosomes_name = "chromosomes"

            if create_merged:
                print(f"Signal and merged zone files already created for {chromosomes_name}")
            else:
                print(f"Signal zone files already created for {chromosomes_name}")

    def removePercentile(self, signal, remove_percent, exclude_zero = False, remove_upper = True,
                         remove_lower = True, copy_signal = True):
        """
        Remove the lower and/or upper nth percentile of signal.

        params:
            signal:         Array of signal to process.
            remove_percent: Set as a value greater than zero to remove an upper and/or lower percentile
                            from the signal. e.g. remove_percent = 100 removes the 100th percentiles.
            exclude_zero:   Set as True to remove zeros from the signal before percentile removal.
            remove_upper:   Set as True to remove the upper percentile.
            remove_lower:   Set as True to remove the lower percentile.
            copy_signal:    Whether to copy the numpy array. If False, the original array will be altered.
        """

        if (not remove_upper) and (not remove_lower):
            raise ValueError("remove_upper and remove_lower cannot both be set as False")

        if len(signal) == 0:
            return signal

        if copy_signal:
            # Copy to prevent changing the original signal
            signal = signal.copy()

        # Sort low to high by signal magnitude
        signal = np.sort(signal)
        # Index of lower and upper nth percentile
        percentile_pos = int(len(signal) / remove_percent)

        if not exclude_zero:
            # Count number of base pairs with signal greater than zero
            non_zero_count = np.count_nonzero(signal)

            # Check if removing the nth percentile of the signal will result in all zeros
            if non_zero_count <= percentile_pos:
                if self.verbose > 0:
                    print(f"Removing the {remove_percent}th "
                            "percentile results in all zeros")
                return None

        if remove_upper and remove_lower:
            # Remove lower and upper nth percentile
            signal = signal[percentile_pos:(len(signal) - percentile_pos)]
        elif remove_upper:
            # Only remove the upper nth percentile
            signal = signal[:(len(signal) - percentile_pos)]
        elif remove_lower:
            # Only remove the lower nth percentile
            signal = signal[percentile_pos:]

        return signal

    def calculateZoneStats(self, bw_idx, chromosome, use_padded, use_merged, exclude_zero,
                           zone_remove_percent, zones, extend_depth = 0):
        """
        Calculate signal statistics within zones for a specific sample and chromosome.

        params:
            bw_idx:              Sample ID to calculate statistics for.
            chromosome:          The chromosome to calculate statistics for.
            use_padded:          Set as True to calculate statistics for padded zones, or False for
                                 unpadded zones.
            use_merged:          Set as True to calculate statistics for merged zones, or False for
                                 sample specific zones.
            exclude_zero:        Set as True to remove zeros from signal when calculating statistics.
            zone_remove_percent: Set as a value greater than zero to remove an upper and/or lower
                                 percentile from the signal. e.g. remove_percent = 100 removes the
                                 100th percentiles.
            zones:               Array of pairs of zone start and end coordinates.
            extend_depth:        Number of base-pairs of padding for padded zones.
        """

        # Get the name of the sample according to its ID
        custom_sample_name = self.getSampleNames(return_custom = True)[bw_idx]
        file_sample_name = self.file_sample_names[bw_idx]
        n_samples = len(self.sample_ids)

        if self.verbose > 1:
            message = f"Calculating statistics across {'merged' if use_merged else 'sample'} "

            if use_padded:
                message += f"padded {extend_depth}bp "
            else:
                message += "unpadded "

            message += f"zones for {custom_sample_name} {chromosome} ({bw_idx + 1}/{n_samples})"

            print(message)

        # Get signal for the samples across each zone in a single array
        zone_signal = self.getSampleZoneSignal(sample_name = custom_sample_name,
                                               chromosome = chromosome,
                                               zones = zones,
                                               signal_type = "original",
                                               exclude_zero = exclude_zero,
                                               zone_remove_percent = zone_remove_percent)
        # Calculate averages and deviations across the zones (or filler for empty signal)
        zone_stats = self.calculateAverages(signal = zone_signal)
        # Set file to save stats to
        signal_stats_file = os.path.join(self.output_directories["signal_stats"],
                                         chromosome, f"signal-stats_{file_sample_name}.csv.gz")

        if self.verbose > 1:
            print(f"Saving statistics across zones for {custom_sample_name} {chromosome} "
                  f"({bw_idx + 1}/{n_samples})")

        if use_padded:
            signal_type = f"signal_padded_{extend_depth}_"
        else:
            signal_type = "signal_unpadded_"

        if use_merged:
            signal_type += "merged_zones"
        else:
            signal_type += "sample_zones"

        self.saveSignalStats(bw_idx = bw_idx,
                             chromosome = chromosome,
                             signal_stats = zone_stats,
                             signal_type = signal_type,
                             file_name = signal_stats_file)

    def checkZoneType(self, zone_type):
        """
        Check if a given zone type corresponds to either unpadded or padded zones.

        params:
            zone_type: Value to check.
        """

        pad_bins_match = True
        error_zone_types = []

        if hasattr(self, "bin_size"):
            if self.pad_bin_size != self.bin_size:
                pad_bins_match = False

        if zone_type != "unpadded":
            if zone_type.startswith("padded"):
                if (not pad_bins_match) and (zone_type == "padded"):
                    # Raise error if integer wasn't specified for padded zones with two bin sizes
                    error_zone_types = ["unpadded", "padded_[int]"]

                else:
                    if zone_type == "padded":
                        # Set name of padded zones with extend depth
                        extend_depth = self.extend_n_bins * self.pad_bin_size
                        zone_type = f"{zone_type}_{extend_depth}"

                    else:
                        if not re.fullmatch(r"padded_\d+", zone_type):
                            # Raise error if doesn't end with integer
                            error_zone_types = ["unpadded"]

                            if pad_bins_match:
                                error_zone_types.append("padded")

                            error_zone_types.append("padded_[int]")

            else:
                # Raise error if neither unpadded or padded
                error_zone_types = ["unpadded"]

                if pad_bins_match:
                    error_zone_types.append("padded")

                error_zone_types.append("padded_[int]")

        if error_zone_types:
            allow_zone_types = ", ".join(f'"{z}"' for z in error_zone_types)
            raise ValueError(f"zone_type must be one of: {allow_zone_types}")

        return zone_type

    def createZoneBED(self, zone_type = "padded", create_bigbed = False, chrom_sizes_file = None,
                      name_postfix = "", desc_postfix = "", file_postfix = ""):
        """
        Save zones to BED file for visualisation in a genome browser.

        params:
            zone_type:        Set as either "unpadded", "padded" or "padded_[int]", e.g. "padded_1000".
            create_bigbed:    Set as True to also save a bigBed file.
            chrom_sizes_file: Path to file of tab separated chromosomes and sizes for creating bigBed.
            name_postfix:     Postfix text to add to end of name in BED header.
            desc_postfix:     Postfix text to add to end of description in BED header.
            file_postfix:     Postfix text to add to end of BED file name.
        """

        chrom_col, start_col, end_col = self.region_coords_cols
        sample_names = np.array(self.getSampleNames(return_custom = True))

        zone_type = str(zone_type).lower()
        zone_type = self.checkZoneType(zone_type)

        if create_bigbed:
            if chrom_sizes_file is None:
                chrom_sizes_file = os.path.join(self.output_directories["bed"],
                                                f'{self.analysis_name.replace(" ", "_")}.chrom.sizes')

                if not os.path.exists(chrom_sizes_file):
                    self.createChromSizes(chrom_sizes_file)

            else:
                if os.path.exists(chrom_sizes_file):
                    raise FileNotFoundError(f'chrom_sizes_file "{chrom_sizes_file}" does not exist')

            if self.verbose > 0:
                subprocess_verbose = None
            else:
                # Disable any printing
                subprocess_verbose = subprocess.DEVNULL


        if file_postfix:
            file_postfix = file_postfix.replace(" ", "_")

        if self.verbose > 0:
            if create_bigbed:
                print("Saving zones to BED and bigBed files")
            else:
                print("Saving zones to BED files")

        results_bed_dir = os.path.join(self.output_directories["bed"], "Zones")

        # Create new directory to store BED files
        os.makedirs(results_bed_dir, exist_ok = True)

        # Create empty dictionary to record each zone coordinates per sample
        all_sample_zones = {}
        all_sample_chroms = {}

        for bw_idx in self.sample_ids:
            all_sample_zones[bw_idx] = np.empty((0,2), dtype = np.uint32)
            all_sample_chroms[bw_idx] = {"chroms": [], "n_repeats": []}

        for chrom in self.chromosomes:
            chrom_signal_zones = self.getSampleZones(chromosome = chrom, return_df = False)[zone_type]

            if len(chrom_signal_zones) > 0:
                for bw_idx in self.sample_ids:
                    # Extract the zones for a specific sample for the chromosome
                    sample_name = sample_names[bw_idx]
                    sample_zones = chrom_signal_zones[sample_name]
                    n_sample_zones = len(sample_zones)

                    # Add zones to the dictionary
                    all_sample_zones[bw_idx] = np.concatenate((all_sample_zones[bw_idx], sample_zones))
                    # Record the chromosome name and the number of zones
                    all_sample_chroms[bw_idx]["chroms"].append(chrom)
                    all_sample_chroms[bw_idx]["n_repeats"].append(n_sample_zones)

            elif self.verbose > 0:
                print(f"Warning: No zones found for {chrom}")

        if all(zones.shape[0] == 0 for zones in all_sample_zones.values()):
            raise ValueError("No zones found for any chromosome")

        for bed_idx in self.sample_ids:
            # Only create a BED file if values are present
            write_bed = False
            # Use single sample's name
            sample_name = sample_names[bed_idx]
            # Get zone coordinates for the sample
            all_coords = all_sample_zones[bed_idx]

            if all_coords.shape[0] > 0:
                write_bed = True
                # Get values to create the chromosome column
                bed_chroms = all_sample_chroms[bed_idx]["chroms"]
                n_chrom_repeats = all_sample_chroms[bed_idx]["n_repeats"]

            if write_bed:
                # Set the file name to save to
                bed_file = f"{zone_type}_zones_{sample_name}"
                if file_postfix:
                    bed_file += f"_{file_postfix}.bed"
                else:
                    bed_file += ".bed"
                bed_file_path = os.path.join(results_bed_dir, bed_file)

                # Set the header
                track_name = sample_name

                if name_postfix:
                    track_name += f" {name_postfix}"

                description = f"{zone_type.title()} zones for {sample_name}"

                if desc_postfix:
                    description += f" {name_postfix}"

                # Format the coordinates as a DataFrame
                result_row_names = [f"{sample_name}_{zone_type}_zones_{i}" for
                                    i in range(1, all_coords.shape[0] + 1)]
                contents_df = pd.DataFrame({chrom_col: np.repeat(bed_chroms, n_chrom_repeats),
                                            start_col: all_coords[:,0],
                                            end_col: all_coords[:,1],
                                            "name": result_row_names})

                # Write results to BED file
                self.saveBED(file_name = bed_file_path,
                             contents_df = contents_df,
                             track_name = track_name,
                             description = description,
                             use_score = False)

                if create_bigbed:
                    self.saveBigBed(bed_file = bed_file_path,
                                    chrom_sizes_file = chrom_sizes_file,
                                    subprocess_verbose = subprocess_verbose)

            elif self.verbose > 0:
                print(f"Skipping creating BED file for {sample_name} as no {zone_type} zones were found")
