"""
Signal smoothing and convolution (smoothSignal, convolveSignals).
"""
import numpy as np
import os
import gc
import re
import glob
import matplotlib.pyplot as plt
from concurrent.futures import ProcessPoolExecutor

class ZoneNormSmootherMixin:
    __slots__ = ()
    def smoothSignal(self, bw_idx, chromosome, blacklist_coords = np.array([]),
                     deletion_size = 500, kernel = np.array([]),
                     smooth_signal_file = "", missing_regions_file = "",
                     signal_stats_file = ""):
        """
        Save the original signal and smooth with a kernel.

        params:
            bw_idx:               ID of the sample to assess.
            chromosome:           The chromosome being analysed.
            blacklist_coords:     2D array of start and end coordinates to mask for the chromosome.
            deletion_size:        Min number of consecutive zeros in the signal for an area to be
                                  considered a gap.
            kernel:               Kernel for calculating convolutions across signal to create
                                  smoothing effect. Setting kernel as None will disabled smoothing.
                                  Defaults to the recommended kernel if not set.
            smooth_signal_file:   Optional file name to save the smoothed signals.
            missing_regions_file: Optional file name to save coordinates of the missing signal /
                                  potential deletions.
            signal_stats_file:    Set as a file to save signal statistics too. If not set, results
                                  are returned instead.

        returns:
            signal_stats:       Dictionary of statistics for the signal. i.e. the smallest
                                non-zero signal, number of base pairs with signal, signal sum,
                                averages and deviations.
            smooth_signal:      Signal smoothed by the kernel.
            missing_regions:    Coordinates of regions with all-zero signal.
        """

        sample_names = np.array(self.getSampleNames(return_custom = True))
        sample_name = sample_names[bw_idx]
        n_samples = len(sample_names)

        # Read whole chromosome signal
        signal = self.signalReader(bw_idx = bw_idx,
                                   start_idx = 0,
                                   end_idx = -1,
                                   chromosome = chromosome,
                                   pad_end = True,
                                   verbose = self.verbose)

        if len(blacklist_coords) > 0:
            # Mask blacklisted regions
            for start, end in blacklist_coords:
                signal[start:end] = 0

        # Check whether to return results or save to file
        if smooth_signal_file or missing_regions_file or signal_stats_file:
            save_to_file = True
        else:
            save_to_file = False

        # Get signal where not zero or missing
        non_zero_mask = (signal != 0) & (~np.isnan(signal))
        # Count the number of base pairs with non-zero signal
        n_non_zero = int(np.sum(non_zero_mask))

        # Placeholder stats
        signal_stats = {"fragmentEstimate": np.nan,
                        "coverage": n_non_zero,
                        "sum": 0,
                        "mean": 0,
                        "median": 0,
                        "SD": 0,
                        "MAD": 0,
                        "meanAD": 0}

        non_zero_signal_stats = {"fragmentEstimate": np.nan,
                                 "coverage": n_non_zero,
                                 "sum": 0,
                                 "mean": np.nan,
                                 "median": np.nan,
                                 "SD": np.nan,
                                 "MAD": np.nan,
                                 "meanAD": np.nan}

        # Set placeholder array rather than large array of zeros
        smooth_signal_full = np.array([], dtype = np.float32)

        if n_non_zero == 0:
            if self.verbose > 0:
                print(f"Warning: All signal was zero for {chromosome} {sample_name}")

            if save_to_file:
                return None

            else:
                # No non-zero signal exists so return placeholder stats
                results = {"smooth_signal": smooth_signal_full,
                           "missing_regions": np.empty((0, 2), dtype = np.uint32),
                           "signal_stats": signal_stats,
                           "non_zero_signal_stats": non_zero_signal_stats}
                return results

        # Statistics for the chromosome prior to normalisation
        signal_stats = self.calculateAverages(signal = signal)
        non_zero_signal_stats = self.calculateAverages(signal = signal[non_zero_mask])

        # Calculate further stats and free memory
        non_zero_max = np.max(signal[non_zero_mask])
        non_zero_min = non_zero_signal_stats["fragmentEstimate"]

        # If some signal is positive, ensure that no negative signal exists
        mean_genome_signal = self.mean_genome_signals[bw_idx]
        contains_pos = non_zero_max > 0
        contains_neg = non_zero_min < 0
        mixed_signal = contains_neg and (mean_genome_signal > 0)
        mixed_signal = mixed_signal or (contains_pos and (mean_genome_signal < 0))

        if mixed_signal:
            print(f"Error: Cannot work with signal that is both positive and negative.\n"
                  f"{sample_name} has a minimum value of {non_zero_min} "
                  f"and a maximum value of {non_zero_max} for {chromosome}.\n"
                  f"The mean genome signal for this sample is {mean_genome_signal}.")
            # Cannot proceed with mixed sign signal
            return None

        # Check if the signal is positive
        if contains_pos:
            negative = False

        # Otherwise signal must be negative
        else:
            negative = True

        if signal.dtype != "float32":
            # Convert to smaller dtype to speed up convolution
            signal = signal.astype(np.float32)

        if negative:
            # Flip the signal
            signal *= -1

        if kernel is not None:
            if len(kernel) == 0:
                # Use default kernel
                kernel = self.kernel

        if kernel is None:
            # Disable signal smoothing as user specified to not use a kernel
            apply_smoothing = False
        else:
            apply_smoothing = True
            # Centre index of kernel
            kernel_centre = int(len(kernel) / 2)

        # Find regions with consistent signal, i.e. mask consecutive runs of zeros
        signal_mask, missing_regions, non_missing_regions = self.numbaMaskMissing(signal = signal,
                                                                                  deletion_size = deletion_size)

        # Check if any regions detected
        if non_missing_regions.shape[0] > 0:
            if (self.verbose > 0) and apply_smoothing:
                print(f"Smoothing {chromosome} signal for {sample_name} ({bw_idx + 1}/{n_samples})")

            for region_idx in range(len(non_missing_regions)):
                # Get the region coordinates, e.g. [17035200, 17035653]
                region = non_missing_regions[region_idx]
                # Set the indexes to set smoothed signal the region
                region_size = np.diff(region)[0]

                if apply_smoothing:
                    try:
                        if region_size > len(kernel):
                            # Use full kernel to smooth signal
                            signal[region[0]:region[1]] = np.convolve(signal[region[0]:region[1]],
                                                                      kernel, mode = "same")
                        else:
                            # Trim the kernel to fit the signal
                            signal[region[0]:region[1]] = np.convolve(signal[region[0]:region[1]],
                                                                      kernel[int(kernel_centre - (region_size/2)):
                                                                             int(kernel_centre + (region_size/2))],
                                                                      mode = "same")
                    except Exception as e:
                        print(f"Error smoothing {chromosome} signal:{e}")

            if apply_smoothing:
                if negative:
                    # Make smoothed signal negative again
                    signal *= -1

            if save_to_file:
                if smooth_signal_file and apply_smoothing:
                    if self.verbose > 0:
                        print(f"Saving smoothed {chromosome} signal for {sample_name} "
                              f"({bw_idx + 1}/{n_samples})")
                    # Write smoothed signal to compressed file
                    self.saveGzip(file_name = smooth_signal_file,
                                  array = signal)

                del signal

                if missing_regions_file:
                    if self.verbose > 0:
                        print(f"Saving coordinates of missing {chromosome} signal for "
                              f"{sample_name} ({bw_idx + 1}/{n_samples})")
                    # Write missing signal regions to compressed file
                    self.saveGzip(file_name = missing_regions_file,
                                  array = missing_regions)

                del missing_regions

                if signal_stats_file:
                    if self.verbose > 0:
                        print(f"Saving {chromosome} signal statistics for {sample_name} "
                              f"({bw_idx + 1}/{n_samples})")
                    # Save signal stats to CSV
                    self.saveSignalStats(bw_idx = bw_idx,
                                         chromosome = chromosome,
                                         signal_stats = signal_stats,
                                         signal_type = "signal",
                                         compression = "gzip",
                                         file_name = signal_stats_file)
                    self.saveSignalStats(bw_idx = bw_idx,
                                         chromosome = chromosome,
                                         signal_stats = non_zero_signal_stats,
                                         signal_type = "signal_non_zero",
                                         compression = "gzip",
                                         file_name = signal_stats_file)

        else:
            del signal

            if (self.verbose > 0):
                print(f"No {chromosome} signal regions found for {sample_name} "
                      f"({bw_idx + 1}/{n_samples})")

        if not save_to_file:
            results = {"smooth_signal": signal,
                       "missing_regions": missing_regions,
                       "signal_stats": signal_stats,
                       "non_zero_signal_stats": non_zero_signal_stats}

            return results

    def findCurrentFiles(self, directories, file_names_regex, single_sample = True,
                         sample_names = [], sample_name_pairs = [], clear_dir_contents = False,
                         replace_existing = False):
        r"""
        Check one or more directories to see if desired files were already created.

        params:
            directories:        List of directories to search,
                                e.g. ['Erythroid_Donors/Temp/Smooth_Signal/chr20',
                                      'Erythroid_Donors/Temp/Normalised_Signals/chr20'].
            file_names_regex:   Regex to remove consistent parts of file names when extracting
                                unique sample names,
                                e.g. "^norm-signal_*|\.npy\.gz".
                                ^ precedes the start of the file name
                                * precedes a wildcard
                                | allows the regex to match multiple cases
            single_sample:      Set as True if file names mentions only one sample,
                                e.g. 'signals_Donor1.npy.gz'.
                                Otherwise set as False if file names mention two samples,
                                e.g. 'signals_Donor1_vs_Donor2.npy.gz'.
            sample_names:       If files names are for a single sample, optionally set as a list
                                of sample names to limit file search to these samples.
            sample_name_pairs:  If files names are for paired samples, optionally set as a list
                                of lists of paired sample names.
            clear_dir_contents: Whether to remove files in all pre-existing directories if one or
                                more directory is missing.
            replace_existing:   Whether to overwrite previously created files.
        """

        if len(directories) == 0:
            raise FileNotFoundError("Directories cannot be empty")

        # Check to see if all directories have already been created
        directories_exist = np.array([os.path.exists(dir) for dir in directories])
        any_directories_missing = np.any(~directories_exist)

        if any_directories_missing:
            # Recreate files for all samples as any existing ones could be corrupt or from a run
            # with different parameters
            replace_existing = True

        if not replace_existing:
            # Record pre-existing files in the output directories
            current_files = {}

        for directory, dir_idx in zip(directories, range(len(directories))):
            if directories_exist[dir_idx]:
                if clear_dir_contents and any_directories_missing:
                    # If the function is set to empty directories when only some directories exist,
                    # delete files inside the existing directory
                    for file in glob.glob(os.path.join(directory, "*")):
                        os.remove(file)

                elif not replace_existing:
                    # In the case where the directory exists but should not be cleared, record any
                    # pre-existing files and attempt to match these with the expected files to create
                    found_files = glob.glob(os.path.join(directory, ("*")))

                    # Extract the unique sample name(s) from the files,
                    # e.g. 'Donor1' from 'signals_Donor1.npy.gz' or
                    # 'Donor1_vs_Donor2' from 'signals_Donor1_vs_Donor2.npy.gz'
                    current_files[directory] = np.array([re.sub(file_names_regex, "",
                                                                "_".join(file.split(os.sep)[-1].split("_")))
                                                         for file in found_files])

            else:
                # Directory not found so create empty folder to store new files
                os.makedirs(directory, exist_ok = True)

        if single_sample:
            # Set indexes for files to read signal for
            if len(sample_names) > 0:
                incomplete_bw_idxs = [self.sampleToIndex(s) for s in sample_names]
            else:
                incomplete_bw_idxs = self.sample_ids

        else:
            if len(sample_name_pairs) > 0:
                # Convert sample names to IDs
                sample_id_pairs = np.array([[self.sampleToIndex(pair[0]), self.sampleToIndex(pair[1])] for
                                            pair in sample_name_pairs])
            else:
                sample_id_pairs = self.createPairs(self.sample_ids)

            incomplete_bw_idxs = np.arange(len(sample_id_pairs))

        if not replace_existing:
            # Set files to match
            if single_sample:
                target_files = self.file_sample_names
            else:
                target_files = np.array([f"{self.file_sample_names[pair[0]]}_vs_"
                                         f"{self.file_sample_names[pair[1]]}" for
                                         pair in sample_id_pairs])

            # Ensure names are agnostic between dashes and underscores
            target_files = [f.replace("-", "_") for f in target_files]
            # Set files to skip reading the signal for
            ignore_files = target_files.copy()

            for directory in current_files.keys():
                # Check to see if any of the files already exist
                check_files = [f.replace("-", "_") for f in current_files[directory]]
                ignore_files = np.intersect1d(ignore_files, check_files)

            # Set files to create as those that could not be found
            # e.g. with samples "treatment_s1.bw", "treatment_s2.bw", "control_s1.bw",
            # if files have already been created for the normalised signal as
            # "signal_treatment-s1.npy.gz", "signal_treatment-s2.npy.gz"],
            # then only a file named "signal_control-s1.npy.gz" needs to be created
            incomplete_bw_idxs = np.setdiff1d(incomplete_bw_idxs,
                                              np.isin(target_files, ignore_files).nonzero()[0])

        return incomplete_bw_idxs

    def interleaveChroms(self, chromosomes = []):
        """
        Create a list of chromosomes or (chromosome, sample_id) pairs to optimise process running order.
        Chromosomes are interleaved by size, so that the remaining largest is followed by
        the remaining smallest, which is then followed by the next remaining largest etc.

        e.g. ["chr1", "chrY", "chr2"] for list of chromosomes

        or [("chr1", 1), ("chrY", 1"), ("chr1", 2), ("chrY", 2), ("chr2", 1), ("chr21", 1),
            ("chr2", 2), ("chr21", 2)] for tuple pairs

        params:
            chromosomes:       List of chromosome or (chromosome, sample_id) tuples process.

        returns:
            interleaved_chroms: List of (chromosome, sample_id) pairs in order to process.
        """

        if len(chromosomes) == 0:
            chromosomes = self.chromosomes

        # Sort chromosomes by size
        sorted_chroms = sorted(chromosomes,
                               key = lambda x: self.chrom_sizes.get(x[0], float("inf")))

        # Interleave largest and smallest chromosomes to reduce memory usage
        interleaved_chroms = []
        left = 0
        right = len(sorted_chroms) - 1
        use_largest = True

        while left <= right:
            if use_largest:
                # Add the largest remaining chromosome-sample tuple
                interleaved_chroms.append(sorted_chroms[right])
                right -= 1
            else:
                # Add the smallest remaining chromosome-sample tuple
                interleaved_chroms.append(sorted_chroms[left])
                left += 1

            # Flip order
            use_largest = not use_largest

        return interleaved_chroms

    def plotKernel(self, kernel = [], title = ""):
        """
        Create a plot of a smoothing kernel.

        params:
            kernel: List or array containing kernel to plot. By default, the set kernel is shown.
            title:  Set a custom title for the plot.
        """

        if len(kernel) == 0:
            kernel = self.kernel
        else:
            kernel = np.array(kernel)

        if len(title) == 0:
            title = f"{self.analysis_name.replace('_', ' ')} Smoothing Kernel"

        plt.figure(figsize = (4, 3))
        plt.plot(kernel)
        plt.title(title, fontweight = "bold")
        plt.xlabel("Position (Base Pairs)")
        plt.ylabel("Weight")
        plt.show()

    def convolveSignals(self, chromosomes = [], replace_existing = False):
        """
        Perform initial steps prior to signal zone prediction. These include reading signal
        from each bigWig, applying convolution to create a smoothed version of this signal,
        calculating summary statistics about the signal, identifying potential deletions and
        removal of blacklisted regions.

        params:
            chromosomes:      List of chromosomes to read signal from per bigWig.
            replace_existing: Whether to overwrite previously created files.
        """

        if len(chromosomes) == 0:
            chromosomes = self.chromosomes
        else:
            missing_chroms = [chrom for chrom in chromosomes if chrom not in self.chromosomes]

            if missing_chroms:
                raise ValueError(f"{len(missing_chroms)} chromosomes were not found: "
                                 f"{', '.join(missing_chroms)}")

        # Create tuples of chromosomes and samples to process
        process_chrom_bws = []

        for chrom in chromosomes:
            chrom_smooth_signal_dir = os.path.join(self.output_directories["smooth_signal"], chrom)
            chrom_sample_missing_dir = os.path.join(self.output_directories["missing_signal"], chrom)
            chrom_signal_stats_dir = os.path.join(self.output_directories["signal_stats"], chrom)

            # Find indexes of samples where signals, smoothed signal and deletions have not yet
            # been saved to file
            incomplete_bw_idxs = self.findCurrentFiles(directories = [chrom_smooth_signal_dir,
                                                                      chrom_sample_missing_dir,
                                                                      chrom_signal_stats_dir],
                                                       file_names_regex = "^smooth-signal_*|" +
                                                                          "^missing-regions_*|" +
                                                                          r"\.npy\.gz|" +
                                                                          "^signal-stats_*|" +
                                                                          r"\.csv.gz",
                                                       replace_existing = replace_existing)

            for bw_idx in incomplete_bw_idxs:
                process_chrom_bws.append((chrom, bw_idx))

        if len(process_chrom_bws) > 0:
            # Replace any underscores or dots as these are excluded from file names
            file_sample_names = self.file_sample_names

            # Blacklist coordinate arrays per chromosome
            blacklist_coords = {}

            for chrom in chromosomes:
                if self.blacklist is not None:
                    blacklist_coords[chrom] = np.array(self.getBlacklist(chromosome = chrom)[["start", "end"]])
                else:
                    blacklist_coords[chrom] = np.array([])

            if self.n_cores > 1:
                if self.interleave_sizes:
                    process_chrom_bws = self.interleaveChroms(process_chrom_bws)

                with ProcessPoolExecutor(self.n_cores) as executor:
                    smooth_processes = []
                    for chrom, bw_idx in process_chrom_bws:
                        # Smooth signal and fit distributions to identify regions of the chromosome with signal
                        smooth_processes.append(executor.submit(self.smoothSignal,
                                                                bw_idx = bw_idx,
                                                                chromosome = chrom,
                                                                blacklist_coords = blacklist_coords[chrom],
                                                                deletion_size = self.deletion_size,
                                                                smooth_signal_file = os.path.join(self.output_directories["smooth_signal"], chrom,
                                                                                                  f"smooth-signal_{file_sample_names[bw_idx]}"),
                                                                missing_regions_file = os.path.join(self.output_directories["missing_signal"], chrom,
                                                                                                    f"missing-regions_{file_sample_names[bw_idx]}"),
                                                                signal_stats_file = os.path.join(self.output_directories["signal_stats"], chrom,
                                                                                                 f"signal-stats_{file_sample_names[bw_idx]}")))

                    if self.checkParallelErrors(smooth_processes):
                        raise RuntimeError("convolveSignals failed to complete. To debug, see trace above.")

            else:
                for chrom, bw_idx in process_chrom_bws:
                    self.smoothSignal(bw_idx = bw_idx,
                                      chromosome = chrom,
                                      blacklist_coords = blacklist_coords[chrom],
                                      deletion_size = self.deletion_size,
                                      smooth_signal_file = os.path.join(self.output_directories["smooth_signal"], chrom,
                                                                        f"smooth-signal_{file_sample_names[bw_idx]}"),
                                      missing_regions_file = os.path.join(self.output_directories["missing_signal"], chrom,
                                                                          f"missing-regions_{file_sample_names[bw_idx]}"),
                                      signal_stats_file = os.path.join(self.output_directories["signal_stats"], chrom,
                                                                       f"signal-stats_{file_sample_names[bw_idx]}.csv.gz"))
                    gc.collect()

        elif self.verbose > 0:
            print("Signal, smoothed signal and missing signal already created for chromosomes")
