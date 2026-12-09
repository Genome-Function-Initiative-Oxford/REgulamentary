"""
Statistics saving, combining and result getters.
"""
import numpy as np
import pandas as pd
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from ._signal_stats import save_distribution_stats

class ZoneNormStatsMixin:
    __slots__ = ()
    def getBlacklist(self, blacklist_file = None, chromosome = None):
        """
        Opens the blacklist regions and returns them as a DataFrame.

        params:
            blacklist_file: File path to a zipped BED file of blacklist regions to exclude,
                            e.g. "hg38-blacklist.v2.bed.gz".
            chromosome:     Setting this as a chromosome will subset blacklist regions to those within
                            the chromosome.
        """

        if blacklist_file is None:
            if self.blacklist is None:
                print("No blacklist set")
                return None
            else:
                blacklist_file = self.blacklist

        blacklist_df = pd.read_csv(blacklist_file, sep = "\t", header = None,
                                   names = ["chrom", "start", "end", "class"])
        blacklist_df = blacklist_df.sort_values(by = ["chrom", "start"])

        if chromosome is not None:
            # Subset regions
            blacklist_df = blacklist_df.loc[blacklist_df["chrom"] == chromosome]

        blacklist_df.sort_values(by = "start")

        return blacklist_df

    def getScalingFactors(self):
        if self.norm_method == "ZEN":
            # Scaling factors missing for one or more samples
            if len(self.scaling_factors) != len(self.sample_names):
                try:
                    # Try to recalculate scaling factors from standard deviation
                    signal_stats = self.getStats(stats_type = "signal")
                    self.scaling_factors = {}

                    for sample in self.sample_names:
                        sample_stats = signal_stats.loc[(signal_stats["sample"] == sample)]
                        self.scaling_factors[sample] = 1 / float(np.nanmedian(sample_stats["SD"]))
                except:
                    if self.verbose > 0:
                        print("Cannot derive ZEN scaling factors as signal statistics not yet calculated")

            if len(self.scaling_factors) > 0:
                return self.scaling_factors
            elif self.verbose > 0:
                print("Scaling factors not yet set")

            self.scaling_factors = {}
            return self.scaling_factors

        elif self.norm_method == "Scalar":
            if isinstance(self.scaling_factors, float):
                return self.scaling_factors
            elif isinstance(self.scaling_factors, dict):
                return self.scaling_factors

            else:
                self.scaling_factors = {}
                return self.scaling_factors

        if self.verbose > 0:
            if self.norm_method == "No normalisation":
                print("No scaling factors as no normalisation method was set")
            else:
                print("No scaling factors")

        self.scaling_factors = {}
        return self.scaling_factors

    def getStats(self, stats_type, file_name = "", lock = None, replace_existing = False):
        """
        Read statistics about the signal or distribution fitting from CSV.

        params:
            stats_type:       Either 'signal' or 'distribution' statistics.
            file_name:        If provided, read directly from a file.
            lock:             Can be set as a multiprocessing lock to prevent parallel access
                              to the signal statistics.
            replace_existing: Whether to overwrite previously created files.
        """

        stats_type = stats_type.lower()
        get_mean_stats = False

        if stats_type.startswith("s"):
            stats_type = "signal"
        elif stats_type.startswith("d"):
            if stats_type.endswith("mean"):
                get_mean_stats = True
            stats_type = "distribution"
        else:
            raise ValueError('stats_type must be set as either "signal" or "distribution"')

        if len(file_name) == 0:
            if stats_type == "signal":
                # Set file as combined signal statistics
                file_name = os.path.join(self.output_directories["output_stats"],
                                         "combined-signal-stats.csv")
            else:
                if get_mean_stats:
                    # Set file as combined distribution statistics
                    file_name = os.path.join(self.output_directories["output_stats"],
                                             "mean-distribution-stats.csv")
                else:
                    # Set file as combined distribution statistics
                    file_name = os.path.join(self.output_directories["output_stats"],
                                             "combined-distribution-stats.csv")

        if not replace_existing and os.path.isfile(file_name):
            if file_name.endswith(".gz"):
                compression = "gzip"
            else:
                compression = None

            if lock is not None:
                with lock:
                    # Open the statistics
                    stats_df = pd.read_csv(file_name, compression = compression)
            else:
                try:
                    stats_df = pd.read_csv(file_name, compression = compression)
                except:
                    time.sleep(1)
                    try:
                        # Try read CSV again as exception could have occured due to race condition
                        stats_df = pd.read_csv(file_name, compression = compression)
                    except Exception as e:
                        raise Exception(f"Could not read {stats_type} statistics due to exception: {e}")

            if not get_mean_stats:
                # Ensure chromosome column is correct type
                stats_df["chrom"] = stats_df["chrom"].astype(str)

            if not stats_df.empty:
                return stats_df

        # Create the statistics
        if get_mean_stats:
            self.inferBestDistribution()
            if not os.path.exists(file_name):
                raise ValueError(f'Cannot find mean distribution statistics file "{file_name}"')

            # Get average statistics
            stats_df = pd.read_csv(file_name)

        else:
            # Get statistics per sample
            stats_df = self.combineStats(stats_type = stats_type, file_name = file_name, return_df = True)
            stats_df["chrom"] = stats_df["chrom"].astype(str)

        return stats_df

    def getSignalStats(self, file_name = "", lock = None, replace_existing = False):
        """
        Read signal statistics from CSV.

        params:
            file_name:        If provided, read directly from a file.
            lock:             Can be set as a multiprocessing lock to prevent parallel access to
                              the signal statistics.
            replace_existing: Whether to overwrite previously created files.
        """

        return self.getStats(stats_type = "signal", file_name = file_name, lock = lock,
                             replace_existing = replace_existing)

    def getDistributionStats(self, file_name = "", get_mean_stats = False, lock = None,
                             replace_existing = False):
        """
        Read distribution fitting statistics from CSV.

        params:
            file_name:        If provided, read directly from a file.
            lock:             Can be set as a multiprocessing lock to prevent parallel access to
                              the signal statistics.
            get_mean_stats:
            replace_existing: Whether to overwrite previously created files.
        """

        if get_mean_stats:
            return self.getStats(stats_type = "distribution_mean", file_name = file_name, lock = lock,
                                 replace_existing = replace_existing)
        else:
            return self.getStats(stats_type = "distribution", file_name = file_name, lock = lock,
                                 replace_existing = replace_existing)

    def getChromFragMean(self, chromosome, sample_ids = [], signal_type = "signal_non_zero",
                         file_name = ""):
        """
        Get the minimum and mean non-zero signal across a chromosome for a set of samples.

        params:
            chromosome:  The chromosome to get results for, e.g. "chr1".
            sample_ids:  The numerical IDs of samples to get results for.
                         If left empty, then results will be returned across all samples.
            signal_type: The name of the signal to get results for. Defaults to the original
                         signal excluding zeros.
            file_name:   File path to the signal statistics CSV. If not set, uses the default path.
        """

        if len(sample_ids) == 0:
            # Use all samples
            sample_ids = self.sample_ids

        elif isinstance(sample_ids, (int, np.integer)):
            # Format as array
            sample_ids = np.array([sample_ids], dtype = np.uint16)

        # Convert from sample ID to name
        sample_names = np.array(self.getSampleNames(return_custom = True))[sample_ids]

        if not file_name:
            file_name = os.path.join(self.output_directories["output_stats"], "combined-signal-stats.csv")

        # Open the combined statistics calculated for the signal
        stats_df = self.getSignalStats(file_name = file_name)

        # Repeat until all statisics found or errors persist after two attempts
        invalid_stats = True
        max_attemps = 2
        attempts = 0

        while invalid_stats and (attempts < max_attemps):
            if not isinstance(stats_df, pd.DataFrame):
                raise ValueError(f"stats_df was opened as a {type(stats_df)}, but should be a DataFrame")

            expected_cols = set(["sample", "chrom", "signal_type", "fragmentEstimate", "mean"])
            missing_cols = expected_cols - set(stats_df.columns)
            n_missing_cols = len(missing_cols)

            if n_missing_cols > 0:
                raise ValueError(f"Combined signal statistics is missing {n_missing_cols} "
                                 f"column{'s' if n_missing_cols != 1 else ''}: {missing_cols}")

            # Extract rows for the specified signal and samples
            stats_df = stats_df.loc[(stats_df["signal_type"] == signal_type) &
                                    (stats_df["sample"].isin(sample_names))]

            if len(stats_df) == 0:
                if attempts < max_attemps:
                    # Force recreation of file if missing rows
                    stats_df = self.getSignalStats(file_name = file_name, replace_existing = True)
                    # Repeat validation on new file
                    attempts += 1
                    continue
                else:
                    raise ValueError(f"No rows found in combined signal statistics with signal "
                                    f'type "{signal_type}"')

            try:
                # Calculate average mean across chromosomes per sample
                global_mean_df = pd.DataFrame(stats_df.groupby(["sample"])["mean"].mean())
                # Reorder to ensure samples match bigWig IDs
                global_mean_df = global_mean_df.reindex(sample_names).reset_index()
                global_means = np.array(global_mean_df["mean"])

                # Extract rows for the chromosome
                stats_df = stats_df.loc[stats_df["chrom"] == chromosome]
                # Keep only sample names, estimated fragment size and non-zero mean
                stats_df = stats_df[["sample", "fragmentEstimate", "mean"]]

            except Exception as e:
                print(f"Could not extract global and {chromosome} statistics from "
                    f'"{file_name}" due to exception: ')
                print(e)
                return None

            row_sample_names = np.array(stats_df["sample"])
            chrom_fragments = np.array(stats_df["fragmentEstimate"])
            chrom_means = np.array(stats_df["mean"])

            # Check if any samples missing in the stats data
            missing_samples = np.setdiff1d(sample_names, row_sample_names)
            n_missing = len(missing_samples)

            if n_missing > 0:
                if attempts < max_attemps:
                    stats_df = self.combineStats(stats_type = "signal", file_name = file_name, return_df = True)
                    # Repeat validation on new file
                    attempts += 1
                    continue

                else:
                    error_message = f"Cannot find {n_missing} sample{'s' if n_missing != 1 else ''} "
                    error_message += f"for {chromosome} in combined-signal-stats.csv: "
                    error_message += ", ".join(missing_samples)
                    raise ValueError(error_message)

            invalid_stats = False

        # Sort rows by sample to ensure stats align
        stats_df["sample"] = pd.Categorical(stats_df["sample"], categories = sample_names,
                                            ordered = True)
        stats_df = stats_df.sort_values("sample")

        # Extract statistics per sample
        chrom_fragments = np.array(stats_df["fragmentEstimate"])
        chrom_means = np.array(stats_df["mean"])

        return chrom_fragments, chrom_means, global_means
    def saveSignalStats(self, bw_idx, chromosome, signal_stats, signal_type, file_name = "",
                        compression = "gzip", return_df = False):
        """
        Save signal statistics to CSV for a sample.

        params:
            bw_idx:       Sample ID statistics were calculated for.
            chromosome:   Chromosome statistics were calculated for.
            signal_stats: Dictionary of statistics for the signal to save.
            signal_type:  Name for the new rows of signal statistics.
            file_name:    Optionally set this as a custom file name to save statistics to.
            compression:  Type of compression method to use.
            return_df:    Set as True to return the statistics DataFrame.
        """

        # Get the name of the sample according to its ID
        custom_sample_name = self.getSampleNames(return_custom = True)[bw_idx]
        file_sample_name = self.file_sample_names[bw_idx]

        if compression is not None:
            extension = self.compress_extensions[compression]
        else:
            extension = ""

        if file_name == "":
            file_name = os.path.join(self.output_directories["signal_stats"],
                                     chromosome,
                                     f"signal-stats_{file_sample_name}.csv{extension}")

        elif not file_name.endswith(f".csv{extension}"):
            # Add CSV and compression file extension
            file_name += f".csv{extension}"

        if signal_type == "signal":
            # Convert signal statistics dictionary to a dataframe
            stats_df = pd.DataFrame({"signal_type": [signal_type],
                                     "fragmentEstimate": [signal_stats["fragmentEstimate"]],
                                     "coverage": [signal_stats["coverage"]],
                                     "sum": [signal_stats["sum"]],
                                     "mean": [signal_stats["mean"]],
                                     "median": [signal_stats["median"]],
                                     "SD": [signal_stats["SD"]],
                                     "MAD": [signal_stats["MAD"]],
                                     "meanAD": [signal_stats["meanAD"]]})
            # Cast the number of base pairs covered as an integer
            stats_df["coverage"] = stats_df["coverage"].astype(int)

        else:
            # Check that the file exists
            if not os.path.isfile(file_name):
                # Wait then try search for the file again
                time.sleep(3)

                if not os.path.isfile(file_name):
                    raise FileNotFoundError(f'Signal statistics file "{file_name}" does not exist for '
                                            f'{custom_sample_name} {chromosome}')

            # Check if the file is empty
            if os.path.getsize(file_name) == 0:
                # Delete an empty file as creation was likely interrupted
                os.remove(file_name)

                # Read original signal
                signal = self.signalReader(bw_idx = bw_idx,
                                           start_idx = 0,
                                           end_idx = -1,
                                           chromosome = chromosome,
                                           pad_end = True,
                                           verbose = 0)

                if self.blacklist is not None:
                    blacklist_coords = np.array(self.getBlacklist(chromosome = chromosome)[["start", "end"]])

                    if len(blacklist_coords) > 0:
                        # Remove blacklisted regions
                        keep_mask = np.ones(len(signal), dtype = bool)

                        for start, end in blacklist_coords:
                            keep_mask[start:end] = False

                        signal = signal[keep_mask]

                # Attempt to recreate the signal statistics for the original signal
                signal_stats = self.calculateAverages(signal = signal)
                self.saveSignalStats(bw_idx, chromosome, signal_stats, signal_type, file_name)

            if os.path.getsize(file_name) == 0:
                raise ValueError(f"Signal statistics for {custom_sample_name} {chromosome} are "
                                 f"missing.\n")

            try:
                # Read non-empty file
                stats_df = pd.read_csv(file_name)

            except:
                # Wait then try read the file again
                time.sleep(3)

                try:
                    stats_df = pd.read_csv(file_name)

                except Exception as e:
                    error_message = f'Could not read signal statistics for {custom_sample_name} {chromosome} '
                    error_message += f'from file "{file_name}" due to exception: "{e}"'

                    # Remove file due to persistent error
                    os.remove(file_name)
                    # Catch unexpected errors
                    raise Exception(error_message)

            # Check if entry already exists for the signal type
            if signal_type in np.array(stats_df["signal_type"]):
                if self.verbose > 1:
                    print(f"Warning: overwriting {signal_type} row for {custom_sample_name} "
                          f"{chromosome}")

                row_idx = stats_df.loc[stats_df["signal_type"] == signal_type].index[0]

                # Add values in the signal stats dictionary
                for col in signal_stats.keys():
                    stats_df.loc[row_idx, col] = signal_stats[col]

            else:
                # Create an empty row to add to the dataframe
                new_row = pd.DataFrame([np.nan] * len(stats_df.columns)).T
                new_row.columns = stats_df.columns
                new_row["signal_type"] = signal_type

                # Add values in the signal stats dictionary
                for col in signal_stats.keys():
                    new_row[col] = signal_stats[col]

                # Add the new row
                stats_df = pd.concat([stats_df, new_row], ignore_index = True)

        # Write signal stats to CSV
        stats_df.to_csv(file_name, header = True, index = False, compression = compression)

        if return_df:
            return stats_df

    def saveDistributionStats(self, distribution_stats, file_name=""):
        return save_distribution_stats(distribution_stats, file_name)

    def combineStats(self, stats_type, file_name = "", lock = None, return_df = False):
        """
        Combine statistics across samples into a CSV.

        params:
            stats_type: Set as either "signal" or "distribution".
            file_name:  Can specify a file name to read statistics CSV from. Otherwise uses default file.
            lock:       Can be set as a multiprocessing lock to prevent parallel access to the statistics.
            return_df:  Set as True to return the updated statistics DataFrame.
        """

        custom_sample_names = np.array(self.getSampleNames(return_custom = True))
        file_sample_names = self.file_sample_names

        if stats_type not in ["signal", "distribution"]:
            raise ValueError('stats_type must be set as either "signal" or "distribution"')

        if file_name == "" and (not return_df):
            if stats_type == "signal":
                # Set directory and part of name of file to output
                output_directory = self.output_directories["output_stats"]
                output_file = "combined-signal-stats.csv"
            else:
                output_directory = self.output_directories["output_stats"]
                output_file = "combined-distribution-stats.csv"

            file_name = os.path.join(output_directory, output_file)
        else:
            output_directory = os.path.dirname(file_name)

        if output_directory:
            # Create directory if does not yet exist
            os.makedirs(output_directory, exist_ok = True)

        if stats_type == "signal":
            input_directory = self.output_directories["signal_stats"]
            file_prefix = "signal-stats"
        else:
            input_directory = self.output_directories["dist_stats"]
            file_prefix = "distribution-stats"

        # Record the statistics per sample per chromosome
        combined_stats = []

        for bw_idx in self.sample_ids:
            file_sample_name = file_sample_names[bw_idx]
            custom_sample_name = custom_sample_names[bw_idx]

            for chrom in self.chromosomes:
                stats_file = os.path.join(input_directory, chrom, f"{file_prefix}_{file_sample_name}.csv.gz")

                if os.path.isfile(stats_file):
                    try:
                        # Attempt to read the statistics for the sample for a specific chromosome
                        stats_df = pd.read_csv(stats_file, compression = "gzip")

                    except:
                        time.sleep(1)

                        try:
                            # Try read CSV again as exception could have occured due to race condition
                            stats_df = pd.read_csv(stats_file, compression = "gzip")

                        except Exception as e:
                            # Delete the file as it is likely corrupted
                            os.remove(stats_file)

                            error_message = f'Could not read {stats_type} statistics for {custom_sample_name} '
                            error_message += f'{chrom} due to exception:\n"{e}".\n'
                            error_message += f'File "{stats_file}" has been removed and can be recreated by '

                            if stats_type == "signal":
                                error_message += 'running convolveSignals again.'
                            else:
                                error_message += 'running testDistributions again.'

                            raise error_message

                    n_rows = len(stats_df)

                    if n_rows > 0:
                        # Add columns for sample name and chromosome
                        stats_df.insert(0, "chrom", [chrom] * n_rows)
                        stats_df.insert(0, "sample", [custom_sample_name] * n_rows)
                        combined_stats.append(stats_df)

                    else:
                        raise ValueError(f"{stats_type} statistics are missing for {custom_sample_name} {chrom}")

                else:
                    if self.verbose > 0:
                        print(f"Warning: Could not read {stats_type} statistics for "
                              f"{custom_sample_name} {chrom} as file does not exist")

        if len(combined_stats) == 0:
            if stats_type == "signal":
                raise FileNotFoundError("Could not find signal statistics for any chromosome.\n"
                                        "These can be created with convolveSignals.")
            else:
                raise FileNotFoundError("Could not find distribution statistics for any chromosome.\n"
                                        "To produce distribution statistics, run testDistributions.")

        # Combine list of dataframes
        combined_stats_df = pd.concat(combined_stats)

        if file_name:
            if lock is not None:
                with lock:
                    combined_stats_df.to_csv(file_name, header = True, index = False)
            else:
                combined_stats_df.to_csv(file_name, header = True, index = False)

        if return_df:
            return combined_stats_df

    def mergeChromSignal(self, chromosome, sample_ids):
        """
        For each sample, sum signal across a chromosome]

        params:
            chromosome: Name of chromosome to combine signal across.
            sample_ids: List of sample IDs for samples to combine.
        """

        if self.verbose > 0:
            print(f"Merging {chromosome} signal across {len(sample_ids)} samples")

        # Create array to hold addition of chromosome signal across samples
        chrom_signal = np.zeros(self.chrom_sizes[chromosome], dtype = np.float32)

        for sample_id in sample_ids:
            # Add whole chromosome signal from the sample's bigWig
            chrom_signal += self.signalReader(bw_idx = sample_id,
                                              start_idx = 0,
                                              end_idx = -1,
                                              chromosome = chromosome,
                                              pad_end = True)

        return chrom_signal

    def saveMergedBigWig(self, samples, file_name, replace_existing = False):
        """
        Add signal across bigWigs and save to a new bigWig.

        params:
            samples:          List of samples to combine.
            file_name:        Name of output bigWig file.
            replace_existing: Whether to overwrite previously created files.
        """

        file_path = os.path.join(self.output_directories["merged_bigwig"], file_name)

        if os.path.exists(file_path):
            if replace_existing:
                # Delete pre-existing bigWig
                os.remove(file_path)

            elif os.path.getsize(file_path) == 0:
                # Delete empty bigWig
                os.remove(file_path)

            else:
                if self.verbose > 0:
                    print(f'Merged bigWig "{file_name}" already exists')

                return None

        # Get sample IDs from sample names
        sample_ids = [self.sampleToIndex(s) for s in samples]

        if (self.n_cores > 1) & self.interleave_sizes:
            chromosomes = self.interleaveChroms()
        else:
            chromosomes = self.chromosomes

        chrom_order_map = {chrom: idx for idx, chrom in enumerate(self.chromosomes)}

        # Record combined signal per chromosome
        signals = [None] * len(chromosomes)

        if self.n_cores > 1:
            with ProcessPoolExecutor(self.n_cores) as executor:
                signal_processes = {}

                for chrom in chromosomes:
                    process = executor.submit(self.mergeChromSignal,
                                              chromosome = chrom,
                                              sample_ids = sample_ids)
                    signal_processes[process] = chrom

                for process in as_completed(signal_processes):
                    chrom_signal = process.result()
                    chrom = signal_processes[process]
                    chrom_idx = chrom_order_map[chrom]
                    signals[chrom_idx] = chrom_signal

        else:
            for chrom in chromosomes:
                chrom_signal = self.mergeChromSignal(chromosome = chrom,
                                                     sample_ids = sample_ids)

                signals.append(chrom_signal)

        self.saveBigWig(file_name = file_name,
                        directory = self.output_directories["merged_bigwig"],
                        signals = signals)
