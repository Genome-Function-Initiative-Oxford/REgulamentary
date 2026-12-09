"""
Distribution fitting for zone call thresholds.
"""
import numpy as np
import os
import gc
from scipy import stats
from concurrent.futures import ProcessPoolExecutor
from ._signal_stats import calculate_averages, transform_signal, calculate_mean_scale, calculate_median_scale


class ZoneNormDistributionsMixin:
    __slots__ = ()
    def testDistributions(self, chromosomes = [], log_transform = None, downsample_size = None,
                          replace_existing = False):
        """
        Test which distributions fit the data best to use for signal zone prediction.

        params:
            chromosomes:      List of chromosomes.
            log_transform:    Whether to apply log transformation to signal before fitting
                              distribution(s).
            downsample_size:  Number of positions of signal to select.
            replace_existing: Whether to overwrite previously created files.
        """

        if len(chromosomes) == 0:
            chromosomes = self.chromosomes

        # Create tuples of chromosomes and samples to process
        process_chrom_bws = []
        signal_stats_folders = {}

        for chrom in chromosomes:
            chrom_stats_folder = os.path.join(self.output_directories["signal_stats"], chrom)
            signal_stats_folders[chrom] = chrom_stats_folder

            if not os.path.exists(chrom_stats_folder):
                # Cannot test distributions if signal statistics not yet created
                raise FileNotFoundError(f"No signal statistics yet calculated for {chrom}.\n"
                                        f"First run convolveSignals.")

            chrom_dist_stats_dir = os.path.join(self.output_directories["dist_stats"], chrom)

            # Find indexes of samples where distribution statistics are missing
            incomplete_bw_idxs = self.findCurrentFiles(directories = [chrom_dist_stats_dir],
                                                       file_names_regex = "^distribution-stats_*|" +
                                                                          r"\.csv.gz",
                                                       replace_existing = replace_existing)

            for bw_idx in incomplete_bw_idxs:
                process_chrom_bws.append((chrom, bw_idx))

        if len(process_chrom_bws) > 0:
            # Delete pre-existing distribution statistics
            combined_dist_stats_file = os.path.join(self.output_directories["output_stats"],
                                                    "combined-distribution-stats.csv")

            if os.path.exists(combined_dist_stats_file):
                # Delete combined statistics
                os.remove(combined_dist_stats_file)

            # Update attributes if different parameters given
            if downsample_size is None:
                downsample_size = self.downsample_size
            # No downsampling if set as zero
            elif downsample_size != 0:
                self.setDownsampleSize(downsample_size, verbose = self.verbose)

            if log_transform is None:
                log_transform = self.log_transform
            else:
                self.setLogTransform(log_transform, verbose = self.verbose)

            if (self.n_cores > 1) and (len(self.sample_ids) > 1):
                if self.interleave_sizes:
                    process_chrom_bws = self.interleaveChroms(process_chrom_bws)

                # Predict regions of signal per sample from the smoothed signal
                with ProcessPoolExecutor(self.n_cores) as executor:
                    test_processes = []
                    for chrom, bw_idx in process_chrom_bws:
                        # Set files
                        file_sample_name = self.file_sample_names[bw_idx]
                        signal_stats_file = os.path.join(signal_stats_folders[chrom],
                                                         f"signal-stats_{file_sample_name}.csv.gz")
                        dist_stats_file = os.path.join(self.output_directories["dist_stats"], chrom,
                                                       f"distribution-stats_{file_sample_name}.csv.gz")

                        if os.path.exists(dist_stats_file):
                            # Delete to overwrite file
                            os.remove(dist_stats_file)

                        # Run process
                        test_processes.append(executor.submit(self.testZoneCallDistributions,
                                                              bw_idx = bw_idx,
                                                              chromosome = chrom,
                                                              log_transform = log_transform,
                                                              downsample_size = downsample_size,
                                                              signal_stats_file = signal_stats_file,
                                                              dist_stats_file = dist_stats_file))

                    # Check for errors during multiprocessing
                    if self.checkParallelErrors(test_processes):
                        raise RuntimeError("testDistributions failed to complete. To debug, see trace above.")

            else:
                # Run sequentially rather than using parallelisation
                for chrom, bw_idx in process_chrom_bws:
                    file_sample_name = self.file_sample_names[bw_idx]
                    signal_stats_file = os.path.join(signal_stats_folders[chrom],
                                                     f"signal-stats_{file_sample_name}.csv.gz")
                    dist_stats_file = os.path.join(self.output_directories["dist_stats"], chrom,
                                                   f"distribution-stats_{file_sample_name}.csv.gz")

                    if os.path.exists(dist_stats_file):
                        # Delete to overwrite file
                        os.remove(dist_stats_file)

                    self.testZoneCallDistributions(bw_idx = bw_idx,
                                                   chromosome = chrom,
                                                   log_transform = log_transform,
                                                   downsample_size = downsample_size,
                                                   signal_stats_file = signal_stats_file,
                                                   dist_stats_file = dist_stats_file)

        elif self.verbose > 0:
            print("Distribution statistics already calculated for chromosomes")

    def calculateAverages(self, signal):
        return calculate_averages(signal)

    def transformSignal(self, signal, log_transform=True, downsample_size=0, calculate_stats=False):
        return transform_signal(signal, log_transform, downsample_size, calculate_stats,
                                self.downsample_seed)

    def calculateMeanScale(self, dist_name, sd):
        return calculate_mean_scale(dist_name, sd)

    def calculateMedianScale(self, dist_name, mad, meanAD):
        return calculate_median_scale(dist_name, mad, meanAD)

    def testZoneCallDistributions(self, bw_idx, chromosome, log_transform = True, downsample_size = 300,
                                  signal_stats_file = "", dist_stats_file = ""):
        """
        Tests fitted distributions on smoothed signal to later determine which to use to predict
        signal zones.

        params:
            bw_idx:               Sample ID to test distributions for.
            chromosome:           Chromosome to test.
            log_transform:        Whether to log transform the signal before distribution fitting.
            downsample_size:      Number of positions of signal to select.
            signal_stats_file:    Set as a file path to calculate signal statistics and save these
                                  to file.
            dist_stats_file:      Set as a file path to calculate distribution statistics and save
                                  these to file.
        """

        sample_name = np.array(self.getSampleNames(return_custom = True))[bw_idx]
        n_samples = len(self.sample_ids)

        # Check whether to return results or save to file
        if signal_stats_file or dist_stats_file:
            save_to_file = True

            if os.path.exists(dist_stats_file):
                # Delete to overwrite file
                os.remove(dist_stats_file)

        else:
            save_to_file = False

        # Test if smoothing was applied
        if self.kernel is not None:
            smoothed = True
            try:
                # Open smoothed signal for the sample's chromosome
                signal = self.getSmoothedSignal(sample = bw_idx, chromosome = chromosome)

            except Exception as e:
                print(f"Warning: Could not read smoothed signal for {chromosome} {sample_name} "
                      f"due to exception\n")
                raise e

        else:
            smoothed = False

            try:
                # Open full signal prior to normalisation
                signal = self.signalReader(bw_idx = bw_idx,
                                           start_idx = 0,
                                           end_idx = -1,
                                           chromosome = chromosome,
                                           pad_end = True,
                                           verbose = self.verbose)

                if self.blacklist is not None:
                    blacklist_coords = np.array(self.getBlacklist(chromosome = chromosome)[["start", "end"]])

                    if len(blacklist_coords) > 0:
                        # Remove blacklisted regions
                        keep_mask = np.ones(len(signal), dtype = bool)

                        for start, end in blacklist_coords:
                            keep_mask[start:end] = False

                        signal = signal[keep_mask]

            except Exception as e:
                # If signal is missing, analysis may not have been run on the sample's chromosome
                raise ValueError(f"Could not read signal for {chromosome} {sample_name} due to "
                                 f"exception\n{e}") from e

        if (self.verbose > 0):
            print(f'Transforming {"smoothed" if smoothed else ""} signal',
                  f"for {chromosome} {sample_name} ({bw_idx + 1}/{n_samples})")

        # Transform the signal before distribution fitting and calculate stats before downsampling
        signal_to_fit, transformed_stats = self.transformSignal(signal = signal,
                                                                log_transform = log_transform,
                                                                downsample_size = downsample_size,
                                                                calculate_stats = True)

        del signal
        gc.collect()

        if signal_stats_file:
            if self.verbose > 0:
                print(f'Saving transformed {"smoothed" if smoothed else ""} signal',
                      f"statistics for {chromosome} {sample_name} ({bw_idx + 1}/{n_samples})")
            # Save transformed signal stats to CSV
            self.saveSignalStats(bw_idx = bw_idx,
                                 chromosome = chromosome,
                                 signal_stats = transformed_stats,
                                 signal_type = "signal_transformed",
                                 file_name = signal_stats_file)

        if (self.verbose > 0):
            print(f"Fitting distributions to {chromosome} {sample_name} ({bw_idx + 1}/{n_samples})")

        if downsample_size is not None:
            if downsample_size > 0:
                # Update to get statistics for the downsampled statistics
                transformed_stats = self.calculateAverages(signal_to_fit)

        # Statistics for all fitted distributions
        distribution_stats = {}

        for dist_name in self.test_distributions:
            # Get the distribution class
            dist = self.scipy_distributions[dist_name]

            # Stats for the individual distribution
            dist_stats = {}

            # Test different combinations of parameters
            for param_type in self.param_types:
                try:
                    if param_type == "scipy_fit":
                        # Fit distribution to data to estimate parameters
                        params = dist.fit(signal_to_fit)

                    else:
                        if param_type == "mean_fit":
                            # Set estimated location
                            location = transformed_stats["mean"]
                            # Set estimated scale
                            scale = self.calculateMeanScale(dist_name = dist_name,
                                                            sd = transformed_stats["SD"])
                        else:
                            location = transformed_stats["median"]
                            scale = self.calculateMedianScale(dist_name = dist_name,
                                                              mad = transformed_stats["MAD"],
                                                              meanAD = transformed_stats["meanAD"])

                        # Set manual parameter estimates
                        params = (location, scale)

                    # Apply Kolmogorov-Smirnov goodness of fit test
                    ks_stat, ks_p_value = stats.kstest(signal_to_fit, dist.cdf, args = params)

                    # Compute log-likelihood, AIC and BIC
                    signal_prob = dist.pdf(signal_to_fit, *params)

                    if np.any(np.isin(signal_prob, 0)):
                        log_likelihood = - np.inf
                        aic = np.inf
                        bic = np.inf
                    else:
                        log_likelihood = np.sum(np.log(signal_prob))
                        n_params = len(params)
                        aic = 2 * n_params - 2 * log_likelihood
                        bic = n_params * np.log(len(signal_to_fit)) - 2 * log_likelihood

                    dist_stats[param_type] = {"location": params[0],
                                              "scale": params[1],
                                              "KS_stat": ks_stat,
                                              "KS_p_value": ks_p_value,
                                              "log_likelihood": log_likelihood,
                                              "AIC": aic,
                                              "BIC": bic}

                except Exception as e:
                    if self.verbose > 0:
                        print(f"Error fitting {dist_name} {param_type} parameters for {chromosome} "
                              f"{sample_name}")
                        print(e)

            if len(dist_stats) > 0:
                # Record only if the distribution was fitted
                distribution_stats[dist_name] = dist_stats

        if save_to_file:
            if dist_stats_file:
                if self.verbose > 0:
                    print(f"Saving distribution fitting statistics for {chromosome} {sample_name} "
                          f"({bw_idx + 1}/{n_samples})")
                # Save distribution stats to CSV
                self.saveDistributionStats(distribution_stats = distribution_stats,
                                           file_name = dist_stats_file)
        else:
            # Return dictionary of statistics
            return transformed_stats, distribution_stats
