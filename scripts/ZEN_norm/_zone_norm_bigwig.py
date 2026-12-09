"""
Output bigWig creation (normalised, binned, smooth, merged).
"""
import numpy as np
import pyBigWig
import os
from concurrent.futures import ProcessPoolExecutor

class ZoneNormBigWigMixin:
    __slots__ = ()
    def createmergedBigWigs(self, samples, file_name = "", replace_existing = False):
        """
        Combine two or more bigWigs into a single bigWig through addition of signal.

        params:
            samples:          List of samples to combine or name of a sample group.
            file_name:        Name of bigWig to save output to.
            replace_existing: Whether to overwrite previously created files.
        """

        if isinstance(samples, (list, np.ndarray)):
            full_sample_names = self.getSampleNames(return_custom = False)
            custom_sample_names = self.getSampleNames(return_custom = False)
            samples = []
            missing_samples = []

            for sample in samples:
                if (sample in full_sample_names) or (sample in custom_sample_names):
                    samples.append(sample)
                else:
                    missing_samples.append(sample)

            n_missing = len(missing_samples)

            if n_missing > 0:
                raise ValueError(f"{n_missing} sample{'s' if n_missing != 0 else ''} "
                                 f"could not be found: {', '.join(missing_samples)}")

        else:
            raise ValueError("samples must be set as a list of samples")

        n_samples = len(samples)

        if n_samples < 2:
            error_message = "Merging bigWigs requires two or more samples, "

            if n_samples == 0:
                error_message += "but none were given"
            else:
                error_message += "but only one was given"

            raise ValueError(error_message)

        # Classify samples by their signal as positive or negative
        sign_samples = self.getSampleSigns(samples)
        merge_signs = []

        for sign in sign_samples:
            if len(sign_samples[sign]) >= 2:
                merge_signs.append(sign)

        if not merge_signs:
            raise ValueError("Merging bigWigs requires two or more samples with the same sign (+ or -)")

        if len(merge_signs) == 2:
            split_signs = True
        else:
            split_signs = False

            if self.verbose > 0:
                print("All samples have the same sign")

        for sign in merge_signs:
            if self.verbose > 0:
                message = f"Creating merged bigWig from {len(sign_samples[sign])} "

                if sign == "Pos":
                    message += " + sign samples"
                else:
                    message += " - sign samples"

                print(message)

            sign_file_name = file_name

            if split_signs:
                # Set unique file names for postive and negative signal
                if sign_file_name.endswith(".bw"):
                    sign_file_name = f"{sign_file_name.replace('.bw', '')}_{sign}.bw"
                elif sign_file_name.endswith(".bigWig"):
                    sign_file_name = f"{sign_file_name.replace('.bigWig', '')}_{sign}.bigWig"
                else:
                    sign_file_name = f"{sign_file_name}_{sign}.bw"

            elif not (sign_file_name.endswith(".bw") or sign_file_name.endswith(".bigWig")):
                # Use set file name
                sign_file_name += ".bw"

            self.saveMergedBigWig(samples = sign_samples[sign],
                                  file_name = sign_file_name,
                                  replace_existing = replace_existing)

    def saveBinnedBigWig(self, bw_idx, file_name, directory, bin_width):
        """
        Create a bigWig of binned signal for a sample.

        params:
            bw_idx:       Sample ID for sample to bin signal for.
            file_name:    Name of bigWig file to save signal to.
            directory:    Full directory with folder to save the file to.
            bin_width:    Size of each bin to separate signal into.
        """

        if file_name == "":
            raise ValueError("saveBinnedBigWig requires a file name, but none was given")

        if directory == "":
            raise ValueError("saveBinnedBigWig requires a directory, but none was given")

        if not(file_name.endswith(".bw") or file_name.endswith(".bigWig")):
            file_name = file_name + ".bw"
        file_name = os.path.join(directory, file_name)

        # Open the bigWig and get chromosomes
        read_bigwig = pyBigWig.open(self.bigwig_paths[bw_idx])
        bigwig_chroms = read_bigwig.chroms()

        # Filter chromosomes
        bigwig_chroms = {c: bigwig_chroms[c] for c in self.chromosomes if c in bigwig_chroms}
        # Calculate chromosome sizes rounded up to a multiple of bin size
        chromosomes = np.array(list(bigwig_chroms.keys()))
        binned_chrom_sizes = np.array([int(np.ceil(s / bin_width)) * bin_width for
                                       s in bigwig_chroms.values()], dtype = np.uint32)

        # Create file if doesn't exist
        open(file_name, "w").close()

        if self.verbose > 0:
            sample_name = self.getSampleNames(return_custom = True)[bw_idx]
            print(f"Saving binned bigWig for {sample_name} with bin size {bin_width}")

        # Write signal to bigWig
        write_bigwig = pyBigWig.open(file_name, "w")

        # Add binned chromosome sizes to header
        write_bigwig.addHeader([(chrom, size) for chrom, size in zip(chromosomes, binned_chrom_sizes)])

        for chrom, chrom_size, binned_chrom_size in zip(chromosomes, bigwig_chroms.values(), binned_chrom_sizes):
            # Calculate number of bins for the chromosome
            n_bins = binned_chrom_size // bin_width

            # Get chromosome signal and pad
            chrom_signal = np.zeros(binned_chrom_size, dtype = np.float32)
            chrom_signal[:chrom_size] = read_bigwig.values(chrom, 0, chrom_size)

            # Ensure zeros are +0 not -0
            chrom_signal[(chrom_signal == 0) & np.signbit(chrom_signal)] = 0
            # Replace any nan values with zero
            chrom_signal[np.isnan(chrom_signal)] = 0

            # Bin the signal
            chrom_signal = chrom_signal.reshape(n_bins, bin_width).mean(axis = 1)

            # Remove adjacent duplicated values for saving bigWig intervals
            # e.g. for signal [0.1, 0.1, 0.1, 5.7, 5.7, 5.7, 3.4, 3.4, 3.4, 3.4, 3.4, 3.4, 5.7, ...],
            # extract the values [0.1, 5.7, 3.4, 5.7, ...] and coordinates [0, 3, 6, 12, ...]
            non_consecutive_idxs = np.ones(len(chrom_signal), dtype = bool)
            non_consecutive_idxs[1:] = chrom_signal[1:] != chrom_signal[:-1]
            interval_values = chrom_signal[non_consecutive_idxs]
            interval_coords = np.where(non_consecutive_idxs)[0] * bin_width

            # Add intervals of normalised signal to new bigWig
            write_bigwig.addEntries(np.repeat(chrom, len(interval_values)),
                                    starts = interval_coords,
                                    ends = np.append(interval_coords[1:], binned_chrom_size),
                                    values = interval_values)

        read_bigwig.close()
        # Close to save contents of file
        write_bigwig.close()

    def createBinnedBigWigs(self, bin_width, sample_names = []):
        """
        Bin bigWig signals by averaging signal across bins and save to new bigWigs.

        params:
            bin_width:    Size of each bin to separate signal into.
            sample_names: List of sample names. If not set, all samples are used.
        """

        bin_width = int(bin_width)

        if len(sample_names) > 0:
            # Get sample IDs for specified samples
            sample_ids = np.zeros(len(sample_names), dtype = np.uint16)

            for sample_idx, sample in enumerate(sample_names):
                sample_ids[sample_idx] = self.sampleToIndex(sample)

        else:
            # Use all samples
            sample_names = np.array(self.getSampleNames(return_custom = True))
            sample_ids = self.sample_ids

        directory = self.output_directories["binned_bigwig"]
        os.makedirs(directory, exist_ok = True)

        if (self.n_cores > 1) and len(sample_ids) > 1:
            processes = []

            with ProcessPoolExecutor(self.n_cores) as executor:
                for bw_idx, name in zip(sample_ids, sample_names):
                    processes.append(executor.submit(self.saveBinnedBigWig,
                                                     bw_idx = bw_idx,
                                                     file_name = f"{name}_{bin_width}_binned.bw",
                                                     directory = directory,
                                                     bin_width = bin_width))

        else:
            for bw_idx, name in zip(sample_ids, sample_names):
                self.saveBinnedBigWig(bw_idx = bw_idx,
                                      file_name = f"{name}_{bin_width}_binnned.bw",
                                      directory = directory,
                                      bin_width = bin_width)

    def createSmoothBigWigs(self, sample_names = [], replace_existing = False):
        """
        Save signal smoothed via convolution to bigWig files.

        params:
            sample_names:     Settable as a list of sample names. By default, all samples are used.
            replace_existing: Whether to overwrite previously created files.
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

        smooth_bigwigs_dir = self.output_directories["smooth_bigwig"]

        # Create new directory to store smoothed bigwig tracks
        os.makedirs(smooth_bigwigs_dir, exist_ok = True)

        if self.n_cores > 1:
            # Run multiple processes in parallel
            processes = []

            with ProcessPoolExecutor(self.n_cores) as executor:
                for bw_idx, name in zip(sample_ids, sample_names):
                    processes.append(executor.submit(self.saveBigWig,
                                                     bw_idx = bw_idx,
                                                     file_name = f"{name}_smooth.bw",
                                                     directory = smooth_bigwigs_dir,
                                                     signal_type = "smooth",
                                                     replace_existing = replace_existing))
                if self.checkParallelErrors(processes):
                    raise RuntimeError("createSmoothBigWigs failed to complete. To debug, see trace above.")

        else:
            for bw_idx, name in zip(sample_ids, sample_names):
                self.saveBigWig(bw_idx = bw_idx,
                                file_name = f"{name}_smooth.bw",
                                directory = smooth_bigwigs_dir,
                                signal_type = "smooth",
                                replace_existing = replace_existing)

    def createNormalisedBigWigs(self, sample_ids = []):
        """
        Save normalised signals to bigWig files.

        params:
            sample_ids: Same IDs to create bigWigs for.
        """

        if len(sample_ids) == 0:
            sample_ids = self.sample_ids
        elif max(sample_ids) > len(self.sample_ids):
            raise ValueError("Invalid sample IDs")

        if self.norm_method != "No normalisation":
            normalised_bigwigs_dir = os.path.join(self.output_directories["bigwig"], self.norm_method)

            # Create new directory to store normalised bigwig tracks
            os.makedirs(normalised_bigwigs_dir, exist_ok = True)

            sample_names = np.array(self.getSampleNames(return_custom = True))[sample_ids]

            if self.n_cores > 1:
                # Run multiple processes in parallel
                processes = []

                with ProcessPoolExecutor(self.n_cores) as executor:
                    for bw_idx, name in zip(self.sample_ids, sample_names):
                        processes.append(executor.submit(self.saveBigWig,
                                                         bw_idx = bw_idx,
                                                         file_name = f"{name}_{self.norm_method}.bw",
                                                         directory = normalised_bigwigs_dir,
                                                         signal_type = "norm",
                                                         replace_existing = False))
                    if self.checkParallelErrors(processes):
                        raise RuntimeError("createNormalisedBigWigs failed to complete. To debug, see trace above.")

            else:
                for bw_idx, name in zip(self.sample_ids, sample_names):
                    self.saveBigWig(bw_idx = bw_idx,
                                    file_name = f"{name}_{self.norm_method}.bw",
                                    directory = normalised_bigwigs_dir,
                                    signal_type = "norm",
                                    replace_existing = False)
        else:
            print(f"Cannot create new normalised bigWigs for {len(sample_ids)} "
                  f"samples as no normalisation was applied")
