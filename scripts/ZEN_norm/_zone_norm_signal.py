"""
Signal reading, masking, I/O helpers and signal getters.
"""
import numpy as np
import os
from ._io_utils import save_compressed, load_compressed, save_gzip, load_gzip, save_xz, load_xz
from ._signal_stats import numba_mask_missing
from ._bam_tools import save_bigbed


class ZoneNormSignalMixin:
    __slots__ = ()
    def getOriginalSignal(self, sample, chromosome):
        """
        Read original bigWig signal for a specific sample and chromsome into an array.

        params:
            sample_name: Name of sample to get signal for.
            chromosome: Chromosome to get signal for.
        """

        custom_sample_names = np.array(self.getSampleNames(return_custom = True))

        if isinstance(sample, str):
            bw_idx = self.sampleToIndex(sample)
        elif isinstance(sample, (int, np.integer)):
            bw_idx = sample
            sample = custom_sample_names[bw_idx]
        else:
            raise ValueError("Invalid type for sample")

        if self.verbose > 0:
            print(f"Reading {chromosome}:0-{self.chrom_sizes[chromosome]} for {sample}")

        # Read whole chromosome signal from bigWig
        signal = self.signalReader(bw_idx = bw_idx,
                                   start_idx = 0,
                                   end_idx = -1,
                                   chromosome = chromosome,
                                   pad_end = True)

        if self.blacklist is not None:
            blacklist_coords = np.array(self.getBlacklist(chromosome = chromosome)[["start", "end"]])

            if len(blacklist_coords) > 0:
                # Mask blacklisted regions
                for start, end in blacklist_coords:
                    signal[start:end] = 0

        return signal

    def getSmoothedSignal(self, sample, chromosome):
        """
        Read smoothed signal for a specific sample and chromsome into an array.

        params:
            sample_name: Name of sample to get signal for.
            chromosome: Chromosome to get signal for.
        """

        custom_sample_names = np.array(self.getSampleNames(return_custom = True))

        if isinstance(sample, str):
            bw_idx = self.sampleToIndex(sample)
        elif isinstance(sample, (int, np.integer)):
            bw_idx = sample
            sample = custom_sample_names[bw_idx]
        else:
            raise ValueError("Invalid type for sample")

        if self.verbose > 0:
            print(f"Reading {chromosome}:0-{self.chrom_sizes[chromosome]} for {sample}")

        # Read whole chromosome signal from array
        smooth_signal = self.readArrayFile(bw_idx = bw_idx,
                                           directory = self.output_directories["smooth_signal"],
                                           file_prefix = os.path.join(chromosome, "smooth-signal"))[1]

        return smooth_signal

    def getNormSignal(self, sample, chromosome):
        """
        Read normalised bigWig signal for a specific sample and chromsome into an array.

        params:
            sample_name: Name of sample to get signal for.
            chromosome: Chromosome to get signal for.
        """

        custom_sample_names = np.array(self.getSampleNames(return_custom = True))

        if isinstance(sample, str):
            bw_idx = self.sampleToIndex(sample)
        elif isinstance(sample, (int, np.integer)):
            bw_idx = sample
            sample = custom_sample_names[bw_idx]
        else:
            raise ValueError("Invalid type for sample")

        if self.verbose > 0:
            print(f"Reading {chromosome}:0-{self.chrom_sizes[chromosome]} for {sample}")

        # Read whole chromosome signal from bigWig
        norm_signal = self.signalReader(bw_idx = bw_idx,
                                        start_idx = 0,
                                        end_idx = -1,
                                        chromosome = chromosome,
                                        pad_end = True,
                                        read_normalised = True)

        return norm_signal
    def signalReader(self, bw_idx, chromosome, start_idx = 0, end_idx = -1, pad_end = False,
                     read_normalised = False, dtype = np.float32, verbose = 0):
        """
        Read bigWig signal into a numpy array.

        params:
            bw_idx:          Index of sample to read signal for.
            chromosome:      Chromosome to read signal for.
            start_idx:       Start base-pair position (zero indexed).
            end_idx:         End base-pair position (zero indexed).
            pad_end:         Whether to add zeros to end to ensure array size is consistent
                             across samples for a chromosome.
            read_normalised: If True, then attempt to read normalised signal.
            dtype:           Data type to store the signal as.
            verbose:         Set as a number > 0 to print progress.
        """

        sample_name = self.getSampleNames(return_custom = True)[bw_idx]

        if read_normalised:
            # Open the normalised bigWig for the sample
            bigwig_file = os.path.join(self.output_directories["bigwig"], self.norm_method,
                                       f"{sample_name}_{self.norm_method}.bw")
        else:
            # Open the original bigWig for the sample
            bigwig_file = self.bigwig_paths[bw_idx]

        # Split signal reading into separate function as these remain the same, but prior steps
        # can be overwritten
        return self.extractChunkSignal(bw_idx = bw_idx,
                                       bigwig_file = bigwig_file,
                                       sample_name = sample_name,
                                       chromosome = chromosome,
                                       start_idx = start_idx,
                                       end_idx = end_idx,
                                       pad_end = pad_end,
                                       dtype = dtype,
                                       verbose = verbose)

    def createSignalMask(self, bw_idx, chromosome, mask_size, missing_regions = None):
        """
        Create a boolean mask to hide regions of missing signal.

        params:
            bw_idx:          Index of sample to create mask for.
            chromosome:      Chromosome to create mask for.
            mask_size:       Signal length.
            missing_regions: Coordinates of signal regions with all-zero signal.
        """

        if missing_regions is None:
            try:
                missing_regions = self.readArrayFile(bw_idx = bw_idx,
                                                     directory = self.output_directories["missing_signal"],
                                                     file_prefix = os.path.join(chromosome,
                                                                                "missing-regions"))[1]
            except:
                if self.verbose > 0:
                    # Missing regions could be absent if the chromosome was sparse
                    sample_name = self.getSampleNames(return_custom = True)[bw_idx]
                    print(f"Warning: Could not find missing regions for {chromosome} {sample_name}")
                return None

        # Create mask of boolean values to select signal and exclude regions of zeros
        signal_mask = np.full(mask_size, True)

        for region in missing_regions:
            signal_mask[region[0]:region[1]] = False

        return signal_mask

    @staticmethod
    def numbaMaskMissing(signal, deletion_size):
        return numba_mask_missing(signal, deletion_size)

    def readArrayFile(self, bw_idx, directory, file_prefix, compression = "gzip"):
        """
        Read and return a numpy array from a file containing a sample name.

        params:
            bw_idx:      Index of the sample the file is linked to.
            directory:   Directory to read file from.
            file_prefix: Shared beginning of file name, e.g. "signal" in "signal_1.npy.gz".

        returns:
            bw_idx: Index of the sample the file is linked to (used as an identifier
                    during parallelisation).
            data:   The numpy array read from file.
        """

        if file_prefix:
            file_prefix += "_"

        if compression is not None:
            extension = self.compress_extensions[compression]
        else:
            extension = ""

        sample_file = os.path.join(directory, f"{file_prefix}{self.file_sample_names[bw_idx]}.npy{extension}")

        if os.path.isfile(sample_file):
            if os.path.getsize(sample_file) > 0:
                if compression is None:
                    data = np.load(file = sample_file, allow_pickle = True)
                else:
                    data = self.loadCompressed(file_name = sample_file,
                                               compression = compression)
            else:
                raise FileNotFoundError(f'File "{sample_file}" is empty')
        else:
            raise FileNotFoundError(f"Cannot find file {sample_file}")

        return bw_idx, data

    def readSignalFile(self, bw_idx, chromosome, signal_zones, read_normalised = True,
                       zone_type = None, verbose = 0, dtype = object):
        """
        Read regions of a chromosome signal from file.

        params:
            bw_idx:          Index of the sample the file is linked to.
            chromosome:      Chromosome to read signal from, e.g. "chr1".
            signal_zones:    List of coordinate pairs for regions to keep signal for.
            read_normalised: Whether to read the original signal for the sample (set as False) or
                             the normalised signal (set as True).
            zone_type:       Set as either 'padded' or 'unpadded' to match the type of signal_zones.
                             Not required, but can be used to print progress.
            verbose:         Set as a number > 0 to print progress.
            dtype:           Datatype to return results as.
        """

        # Get the name of the sample according to its ID
        custom_sample_name = self.getSampleNames(return_custom = True)[bw_idx]
        file_sample_name = self.file_sample_names[bw_idx]

        if verbose > 0:
            print(f"Extracting {self.norm_method + ' normalised' if read_normalised else 'original'} "
                  f'{zone_type + " " if zone_type is not None else ""}zones of signal '
                  f"for {chromosome} {custom_sample_name} ({bw_idx + 1}/{len(self.sample_names)})")

        if read_normalised:
            try:
                # Open normalised signal from file
                signal = self.loadGzip(file_name = os.path.join(self.output_directories["norm_signal"],
                                                                self.norm_method, chromosome,
                                                                f"{self.norm_method}-norm-signal_{file_sample_name}.npy.gz"))
            except Exception as e:
                print(f"Could not open {self.norm_method} normalised signal for {custom_sample_name} "
                      f"due to exception:\n{e}")
                return None, None
        else:
            try:
                # Read whole chromosome signal
                signal = self.signalReader(bw_idx = bw_idx,
                                           start_idx = 0,
                                           end_idx = -1,
                                           pad_end = True,
                                           chromosome = chromosome)
            except Exception as e:
                print(f"Could not open original signal for {custom_sample_name} due to exception:\n{e}")
                return None, None

        # Filter to get signal within ranges
        signal = np.array([signal[coords[0]:coords[1]] for coords in signal_zones], dtype = dtype)

        return bw_idx, signal

    def saveCompressed(self, file_name, array, compression, level=9):
        save_compressed(file_name, array, compression, level)

    def loadCompressed(self, file_name, compression):
        return load_compressed(file_name, compression)

    def saveGzip(self, file_name, array, level=9):
        save_gzip(file_name, array, level)

    def saveXZ(self, file_name, array, level=0):
        save_xz(file_name, array, level)

    def loadGzip(self, file_name):
        return load_gzip(file_name)

    def loadXZ(self, file_name):
        return load_xz(file_name)

    @staticmethod
    def saveBigBed(bed_file, chrom_sizes_file, subprocess_verbose=None):
        save_bigbed(bed_file, chrom_sizes_file, subprocess_verbose)
