"""
Signal normalisation (normaliseChromSignal, normaliseSignal) and blacklist handling.
"""
import numpy as np
import pandas as pd
import os
import gc
from concurrent.futures import ProcessPoolExecutor

class ZoneNormNormaliserMixin:
    __slots__ = ()
    def normaliseChromSignal(self, bw_idx, chromosome, sample_norm_stats = None, file_name = ""):
        """
        Transform signal for a sample chromosome.

        params:
            bw_idx:            ID of the sample to normalise.
            chromosome:        Name of the chromosome, e.g. "chr1".
            sample_norm_stats: Dictionary of statistics to use for normalisation.
            file_name:         File name and path to save normalised signal to.
        """

        full_sample_name = np.array(self.getSampleNames(return_custom = False))[bw_idx]
        custom_sample_name = np.array(self.getSampleNames(return_custom = True))[bw_idx]

        # Open full signal prior to normalisation
        signal = self.signalReader(bw_idx = bw_idx,
                                   start_idx = 0,
                                   end_idx = -1,
                                   chromosome = chromosome,
                                   verbose = 0)

        if self.mask_blacklisted and (self.blacklist is not None):
            blacklist_coords = np.array(self.getBlacklist(chromosome = chromosome)[["start", "end"]])

            if len(blacklist_coords) > 0:
                # Mask blacklisted regions
                for start, end in blacklist_coords:
                    signal[start:end] = 0

        if self.norm_method == "Scalar":
            if isinstance(self.scaling_factors, float):
                scale_factor = self.scaling_factors
            elif isinstance(self.scaling_factors, dict):
                scale_factor = self.scaling_factors[full_sample_name]
            else:
                self.scaling_factors = {}
                raise ValueError("scaling_factors must be set as either a number or "
                                 "a dictionary mapping sample names to numbers")

        if self.verbose > 0:
            if self.norm_method in ["Scalar", "RRPM"]:
                norm_message = f"Multiplying signal by {scale_factor}"
            elif self.norm_method == "Power":
                norm_message = f"Raising signal to the power of {self.norm_power} for"
            elif self.norm_method == "Log":
                norm_message = "Log transforming"
            else:
                norm_message = f"{self.norm_method} normalising"

            print(f"{norm_message} {chromosome} {custom_sample_name} "
                  f"({bw_idx + 1}/{len(self.sample_ids)})")

        if self.norm_method == "ZEN":
            if len(sample_norm_stats) is None:
                raise ValueError("ZEN normalisation requires dictionary sample_norm_stats")

            sample_sd = sample_norm_stats["SD"]
            # Record scaling factor for the sample
            self.scaling_factors[full_sample_name] = 1 / sample_sd

            # Normalise the signal by variance
            signal = (signal / sample_sd).astype(np.float32)

        elif self.norm_method == "Scalar":
            # Multiple signal by a scaler
            signal = (signal * scale_factor).astype(np.float32)

        elif self.norm_method == "Power":
            # Raise signal to a power
            signal = (signal ** self.norm_power).astype(np.float32)

        elif self.norm_method == "Log":
            # Log transform signal
            signal = np.log(signal + 1).astype(np.float32)

        if file_name:
            if self.verbose > 0:
                if self.norm_method == "Scalar":
                    norm_message = f"signal multiplied by {scale_factor}"
                elif self.norm_method == "Power":
                    norm_message = f"signal raised to the power of {self.norm_power}"
                elif self.norm_method == "Log":
                    norm_message = "log transformed signal"
                else:
                    norm_message = f"{self.norm_method} normalised signal"

                print(f"Saving {norm_message} for {custom_sample_name} {chromosome} "
                      f"({bw_idx + 1}/{len(self.sample_ids)})")

            # Save to compressed numpy file
            self.saveGzip(file_name = file_name, array = signal)
        else:
            return signal

    def normaliseSignal(self, replace_existing = False):
        """
        Use an inbuilt normalisation method to rescale the bigWig signal.

        params:
            replace_existing: Whether to overwrite previously created files.
        """

        if self.norm_method == "No normalisation":
            if self.verbose > 0:
                print("No normalisation method was set")
            # Do nothing
            return None

        elif self.norm_method not in self.bigwig_norm_methods:
            if self.norm_method in self.bam_norm_methods:
                if self.verbose > 0:
                    print(f"{self.norm_method} normalisation is only supported to be run on BAM files")
                return None

            else:
                invalid_norm = self.norm_method
                # Disable normalisation if method not recognised
                self.norm_method = "No normalisation"
                # Warn user
                raise ValueError(f"Invalid bigWig normalisation method {invalid_norm}."
                                 f"\nDefaulting to no normalisation.")

        if self.norm_method == "Scalar":
            if len(self.bam_paths) > 0:
                if self.verbose > 0:
                    print("bigWigs created from BAMs were already scalar normalised")
                return None

        create_normalised_signal = True
        main_norm_dir = os.path.join(self.output_directories["norm_signal"], self.norm_method)
        norm_signal_bw_dirs = [os.path.join(main_norm_dir, chrom) for chrom in self.chromosomes]

        # Default to create signal for all samples
        incomplete_bw_idxs = self.sample_ids

        if not os.path.exists(main_norm_dir):
            # Create path if doesn't exist
            os.makedirs(main_norm_dir)

        elif not replace_existing:
            # Check if normalised signals already exist
            file_names_regex = "^" + self.norm_method + r"-norm-signal_*|\.npy\.gz"
            incomplete_bw_idxs = self.findCurrentFiles(directories = norm_signal_bw_dirs,
                                                       file_names_regex = file_names_regex,
                                                       replace_existing = replace_existing)

            if len(incomplete_bw_idxs) == 0:
                create_normalised_signal = False
                if self.verbose > 0:
                    print(f"Full {self.norm_method} normalised signal already created")

        custom_sample_names = np.array(self.getSampleNames(return_custom = True))

        if create_normalised_signal:
            # Set-up for multiprocessing
            if self.n_cores > 1:
                process_parallel = True
                executor = ProcessPoolExecutor(self.n_cores)
            else:
                process_parallel = False

            if self.norm_method in ["Scalar", "Power", "Log"]:
                use_signal_stats = False
                sample_norm_stats = None

            else:
                use_signal_stats = True
                sample_norm_stats = {}

                # Set name to locate type of statistics to use for ZEN normalisation
                norm_stats_type = "signal"

                if self.zen_from_zones:
                    if self.zen_padded_zones:
                        # Use zones rounded up to padding bins
                        extend_depth = self.extend_n_bins * self.pad_bin_size
                        norm_stats_type += f"_padded_{extend_depth}"
                    else:
                        # Use zones without rounding
                        norm_stats_type += "_unpadded"
                    if self.zen_sample_zones:
                        # Use sample-specific zone predictions
                        norm_stats_type += "_sample_zones"
                    else:
                        # Use zones merged across all samples
                        norm_stats_type += "_merged_zones"

                # Recreate signal statistics
                signal_stats = self.getSignalStats(replace_existing = True)

                # Get statistics for samples and chromosomes for which to create normalised signal
                signal_stats = signal_stats.loc[(np.isin(signal_stats["sample"],
                                                         custom_sample_names[incomplete_bw_idxs])) &
                                                (np.isin(signal_stats["chrom"], self.chromosomes)) &
                                                (signal_stats["signal_type"] == norm_stats_type) &
                                                (signal_stats["sum"] > 0)]

                # Check that statistics were calculated
                if len(signal_stats) == 0:
                    raise ValueError(f"Cannot perform {self.norm_method} normalisation as no "
                                     f"signal statistics were found for {norm_stats_type} for any "
                                     f"sample.\n"
                                     f"These can be created with extractZoneSignal.")

                # Check that all samples are present in signal statistics
                missing_samples = np.setdiff1d(np.unique(signal_stats["sample"]),
                                                         custom_sample_names[incomplete_bw_idxs])

                if len(missing_samples) > 0:
                    raise ValueError(f'Missing rows for sample(s) {", ".join(missing_samples)} within '
                                     f"signal statistics.\n"
                                     f'Samples include: {", ".join(missing_samples)}.\n'
                                     f"Remaining statistics can be created with extractZoneSignal.")

                # Warn user if any chromosomes are absent
                missing_chroms = np.setdiff1d(np.unique(signal_stats["chrom"]), self.chromosomes)

                if len(missing_chroms) > 0:
                    if self.verbose > 0:
                        print(f"Warning: Missing rows for {len(missing_chroms)} chromosome(s) within "
                              f"signal statistics.\n"
                              f'Chromosomes include: {", ".join(missing_chroms)}.\n'
                              f"Remaining statistics can be created with extractZoneSignal.")

            if process_parallel:
                # Keep record of processes for error checking
                normalise_processes = []

            for bw_idx in incomplete_bw_idxs:
                custom_sample_name = custom_sample_names[bw_idx]

                if use_signal_stats:
                    sample_stats = signal_stats.loc[(signal_stats["sample"] == custom_sample_name)]
                    sample_norm_stats = {}

                    # Zone Equalisation Normalisation
                    if self.norm_method == "ZEN":
                        sample_norm_stats["SD"] = float(np.nanmedian(sample_stats["SD"]))

                for chrom_idx, chrom in enumerate(self.chromosomes):
                    norm_signal_bw_dir = norm_signal_bw_dirs[chrom_idx]
                    norm_file_name = os.path.join(norm_signal_bw_dir,
                                                  f"{self.norm_method}-norm-signal_{self.file_sample_names[bw_idx]}")

                    os.makedirs(norm_signal_bw_dir, exist_ok = True)

                    if process_parallel:
                        # Run each process to normalise each chromosome signal per sample
                        normalise_processes.append(executor.submit(self.normaliseChromSignal,
                                                                   bw_idx = bw_idx,
                                                                   chromosome = chrom,
                                                                   sample_norm_stats = sample_norm_stats,
                                                                   file_name = norm_file_name))
                    else:
                        # Normalise each chromosome signal per sample sequentially
                        self.normaliseChromSignal(bw_idx = bw_idx,
                                                  chromosome = chrom,
                                                  sample_norm_stats = sample_norm_stats,
                                                  file_name = norm_file_name)
                        gc.collect()

            if process_parallel:
                # Check for errors during multiprocessing
                if self.checkParallelErrors(normalise_processes):
                    raise RuntimeError("normaliseSignal failed to complete. To debug, see trace above.")

                # Release memory
                del normalise_processes
                gc.collect()

            create_bws = incomplete_bw_idxs

        else:
            create_bws = []

            for bw_idx in self.sample_ids:
                # Check if normalised bigWigs exist
                norm_bw_file = os.path.join(self.output_directories["bigwig"], self.norm_method,
                                            f"{custom_sample_names[bw_idx]}_{self.norm_method}.bw")

                if not os.path.isfile(norm_bw_file):
                    create_bws.append(bw_idx)

        if len(create_bws) > 0:
            # Save normalised signal to bigWig files
            self.createNormalisedBigWigs(sample_ids = create_bws)

    def extractBlacklistRegions(self, blacklist_file):
        """
        Record blacklist regions per chromosome.

        params:
            blacklist_file: File path to a zipped BED file of blacklist regions to exclude,
                            e.g. "hg38-blacklist.v2.bed.gz".
        """

        blacklist_regions = {}

        if blacklist_file != "":
            # Open blacklist regions from BED file
            blacklist_df = pd.read_csv(blacklist_file, sep = "\t", header = None, usecols = range(3))

            # Convert regions to numpy arrays per chromosome
            for chrom in self.chromosomes:
                blacklist_regions[chrom] = np.array(blacklist_df.loc[blacklist_df[0] == chrom][[1,2]],
                                                    dtype = np.uint32)

        return blacklist_regions

    def createMissingRegionFiles(self, blacklist_file = ""):
        """
        Save CSV files per sample containing potential deletions.

        params:
            blacklist_file: File path to a zipped BED file of blacklist regions to exclude,
                            e.g. "hg38-blacklist.v2.bed.gz".
        """

        missing_regions_csv_dir = os.path.join(self.output_directories["missing_csv"],
                                               "Missing_Regions")

        # Create empty directory to store intermediate files
        os.makedirs(missing_regions_csv_dir, exist_ok = True)

        if blacklist_file != "":
            if os.path.exists(blacklist_file):
                blacklist_regions = self.extractBlacklistRegions(blacklist_file)
            else:
                raise FileNotFoundError(f"Black list file {blacklist_file} does not exist")
        else:
            blacklist_regions = {}


        if self.n_cores > 1:
            with ProcessPoolExecutor(self.n_cores) as executor:
                # Run each process to read the chunked signal
                processes = [executor.submit(self.saveMissingRegions,
                                             bw_idx = bw_idx,
                                             output_dir = missing_regions_csv_dir,
                                             blacklist_regions = blacklist_regions)
                                             for bw_idx in self.sample_ids]

                # Check for errors during multiprocessing
                if self.checkParallelErrors(processes):
                    raise RuntimeError("createMissingRegionFiles failed to complete. To debug, see trace above.")
        else:
            # No parallelisation
            for bw_idx in self.sample_ids:
                self.saveMissingRegions(bw_idx = bw_idx,
                                        output_dir = missing_regions_csv_dir,
                                        blacklist_regions = blacklist_regions)

    def saveMissingRegions(self, bw_idx, output_dir, blacklist_regions = {}):
        """
        Save all missing regions (potential deletions) for a sample to CSV.

        params:
            bw_idx:            Sample ID to save potential deletions for.
            blacklist_regions: Dictionary of chromosome coordinates to ignore.
            output_dir:        Directory to save CSV file to.
        """

        file_sample_name = self.file_sample_names[bw_idx]
        missing_dir = self.output_directories["missing_signal"]

        # Record all deletion coordinates across chromosomes in a single array
        missing_regions = []
        # Count number of rows corresponding to each chromosome
        chrom_rows = np.zeros((len(self.chromosomes)), dtype = np.uint32)

        for chrom_idx in range(len(self.chromosomes)):
            chrom = self.chromosomes[chrom_idx]

            # Open detected potential deletions
            regions_file = os.path.join(missing_dir, chrom,
                                        f"missing-regions_{file_sample_name}.npy.gz")
            chrom_missing_regions = self.loadGzip(file_name = regions_file)

            if chrom in blacklist_regions:
                # Check each blacklisted region for the chromosome
                chrom_blacklist_regions = blacklist_regions[chrom]
                region_mask = np.ones(len(chrom_missing_regions), dtype = bool)

                for region in chrom_blacklist_regions:
                    # Mask any regions that overlap a blacklisted region
                    region_mask &= ~((chrom_missing_regions[:,0] <= region[0]) &
                                     (chrom_missing_regions[:,1] >= region[1]))

                chrom_missing_regions = chrom_missing_regions[region_mask]

            missing_regions.append(chrom_missing_regions)
            chrom_rows[chrom_idx] = len(chrom_missing_regions)

        missing_regions = np.vstack(missing_regions, dtype = np.uint32)

        chrom_col, start_col, end_col = self.region_coords_cols
        missing_df = pd.DataFrame({chrom_col: np.repeat(self.chromosomes, repeats = chrom_rows),
                                   start_col: missing_regions[:,0],
                                   end_col: missing_regions[:,1]})

        missing_df.to_csv(os.path.join(output_dir,
                                       f"missing-regions_{self.getSampleNames(return_custom = True)[bw_idx]}.csv"),
                          header = True, index = False)
