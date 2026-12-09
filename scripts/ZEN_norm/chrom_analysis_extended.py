import numpy as np
import pandas as pd
import pyBigWig
import os
import glob
import math
import re
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import subprocess
from seaborn import color_palette
from concurrent.futures import ProcessPoolExecutor, as_completed
from ._chrom_utils import find_regions_in_range
from .chrom_analysis_core import ChromAnalysisCore

class ChromAnalysisExtended(ChromAnalysisCore):
    # Define attributes in slots to reduce RAM usage
    __slots__ = ("bam_paths", "bam_directory", "bigwig_paths", "bigwig_directory", "wig_paths",
                 "file_sample_names", "sample_chromosomes", "mean_genome_signals", "sample_ids",
                 "blacklist")
    def __init__(self, bam_paths = [], bigwig_paths = [], allow_bams = False, sample_names = [],
                 chromosomes = [], blacklist = "", n_cores = 1, analysis_name = "Analysis", verbose = 1):
        """
        Build upon the parent class to enable signal to be read from either bigWigs, wigs or BAMs.

        params:
            bam_paths:           List of paths of BAM files of interest. This takes priority over
                                 bam_directory, bigwig_paths and bigwig_directory.
            bigwig_paths:        List of paths of bigWig and/or wig files of interest. This takes
                                 priority over bigwig_directory.
            allow_bams:          Setting this as True allows BAMs to be supported as an input.
                                 Designed for setting up subclasses.
            sample_names:        Optionally set as a list of custom names corresponding to each file.
                                 e.g. 'cntrl_s1.bw' and 'flt3_inhibitor_s1.bw' could be set as
                                 ["Control Sample", "Treated Sample"].
                                 This will be converted to a dictionary mapping original file names
                                 to the provided custom names.
                                 e.g. accessing sample_names would return
                                 {"cntrl_s1": "Control Sample", "flt3_inhibitor_s1": "Treated Sample"}.
            chromosomes:         List of chromosomes to run analysis on.
            blacklist:           File path to blacklist file with chromosome coordinates to exclude.
            n_cores:             The number of cores / CPUs to use if using multiprocessing.
            analysis_name:       Custom name of folder to save results to. By default this will be set
                                 to "Analysis".
            verbose:             Set as an integer > 0 to display progress messages.
        """

        # Initialise the parent class
        super().__init__(n_cores = n_cores,
                         analysis_name = analysis_name,
                         verbose = verbose)

        # Set the directory or paths of input files and the sample names
        self.setSamples(bam_paths, bigwig_paths, allow_bams, sample_names)
        self.setBlacklist(blacklist)

        # Can only run straight away if bigWigs were input
        if not allow_bams:
            self.setChromAttributes(chromosomes)

    def __str__(self):
        """
        Format parameters in user readable way when print is called on an object.
        """

        n_chroms = len(self.chromosomes)
        if n_chroms == 0:
            chrom_msg = "Chromosomes: Not yet set"
        elif n_chroms == 1:
            chrom_msg = f"1 chromosome: {self.chromosomes[0]}"
        else:
            chrom_msg = f"{n_chroms} chromosome(s): {', '.join(self.chromosomes)}"

        if self.blacklist is None:
            blacklist_msg = "Not set"
        else:
            blacklist_msg = self.blacklist

        message = (f'{self.__class__.__name__} object for "{self.analysis_name}"\n'
                   f"   * Output directory: {self.getOutputDirectory()}\n"
                   f"   * {chrom_msg}\n"
                   f"   * Number of samples: {len(self.sample_ids)}\n"
                   f"   * Sample names: {', '.join(self.sample_names.values())}\n"
                   f"   * Blacklist: {blacklist_msg}\n"
                   f"   * Resources: {self.n_cores} cores\n")

        return message

    def setSamples(self, bam_paths, bigwig_paths, allow_bams, sample_names):
        """
        Check if BAM files (if allowed) or wigs/bigWigs were provided as either a path or directory.
        Then keep either a directory or path and extract the sample names for the files.
        """

        if allow_bams:
            self.bam_paths = np.array([], dtype = str)
            self.bam_directory = ""
            bam_directory = ""

        self.bigwig_paths = np.array([], dtype = str)
        self.bigwig_directory = ""
        self.wig_paths = np.array([], dtype = str)
        bigwig_directory = ""

        # Paths take priority over a directory
        if (allow_bams and (len(bam_paths) > 0)):
            if isinstance(bam_paths, str) and os.path.isdir(bam_paths):
                # Directory was given, so use this rather than list of file paths
                bam_directory = bam_paths
            else:
                self.bam_paths = np.array(list(bam_paths))

        elif (len(bigwig_paths) > 0):
            if isinstance(bigwig_paths, str) and os.path.isdir(bigwig_paths):
                bigwig_directory = bigwig_paths
            else:
                self.bigwig_paths = np.array(list(bigwig_paths))

        # BAM directory takes priority over bigWig directory
        if allow_bams and bam_directory and (len(self.bam_paths) == 0):
            # Check that directory exists and is not empty
            self.checkValidDirectory(bam_directory)

            # Get file paths of BAM files in the inputted directory
            self.bam_paths = np.array(glob.glob(os.path.join(bam_directory, "*.bam")))
            self.bam_directory = bam_directory

            if len(self.bam_paths) == 0:
                raise ValueError(f'No BAM files found in directory "{bam_directory}"')

        elif bigwig_directory and (len(self.bigwig_paths) == 0):
            self.checkValidDirectory(bigwig_directory)
            self.bigwig_directory = bigwig_directory
            # Check if any wig files were given
            wig_files = glob.glob(os.path.join(self.bigwig_directory, "*.wig"))

            if len(self.wig_paths) > 0:
                # Set wig files to convert to bigWig
                self.wig_paths = wig_files

            self.bigwig_paths = np.concatenate((glob.glob(os.path.join(self.bigwig_directory, "*.bw")),
                                                glob.glob(os.path.join(self.bigwig_directory, "*.bigWig"))))

            if (len(self.bigwig_paths) == 0) and (len(self.wig_paths) == 0):
                raise ValueError(f'No bigWig or wig files found in directory "{self.bigwig_directory}"')

        if (len(self.bigwig_paths) == 0) and (len(self.wig_paths) == 0):
            if allow_bams:
                if (len(self.bam_paths) == 0):
                    raise ValueError("Either BAM, bigWig or wig files need to be given by setting "
                                     "either bam_paths or bigwig_paths")
            else:
                raise ValueError("Either bigWig or wig files need to be given by setting bigwig_paths ")

        if allow_bams and (len(self.bam_paths) > 0):
            # Derive sample names from BAM files
            full_sample_names = []
            missing_bam_indexes = []
            # Validate BAM paths
            valid_bam_paths = []

            for path in self.bam_paths:
                if not path.endswith(".bam"):
                    continue

                # Extract sample name from file path
                split_path = path.split(os.sep)
                sample_name = split_path[-1].replace(".bai", "").replace(".csi", "").replace(".bam", "")

                full_sample_names.append(sample_name)
                valid_bam_paths.append(path)

                # Check for BAM index
                bam_index_path = os.path.join(os.sep.join(split_path[:-1]), f"{sample_name}.bam.bai")

                if not os.path.exists(bam_index_path):
                    # Check for alternative index
                    bam_index_path = os.path.join(os.sep.join(split_path[:-1]), f"{sample_name}.bam.csi")

                    if not os.path.exists(bam_index_path):
                        missing_bam_indexes.append(sample_name)

            if missing_bam_indexes:
                raise ValueError(f"BAM indexes missing for: {', '.join(missing_bam_indexes)}")

            self.bam_paths = np.array(valid_bam_paths)

        else:
            # Find all values in file path with a wig or bigWig extension
            wig_files = self.bigwig_paths[np.char.endswith(self.bigwig_paths, ".wig")]
            bigwig_files = np.concatenate((self.bigwig_paths[np.char.endswith(self.bigwig_paths, ".bw")],
                                           self.bigwig_paths[np.char.endswith(self.bigwig_paths, ".bigWig")]))

            # Check for invalid file types
            valid_files = np.concatenate((wig_files, bigwig_files))
            invalid_files = np.setdiff1d(self.bigwig_paths, valid_files)

            if len(invalid_files) > 0:
                invalid_files = [f'"{f}"' for f in invalid_files]
                raise ValueError(f"bigwig_paths contains files that are neither wig nor bigWig: "
                                 f'{", ".join(invalid_files)}')

            # Derive sample names from wig and bigWig files
            full_sample_names = []

            if len(wig_files) > 0:
                # Set wig files to convert to bigWig
                self.wig_paths = wig_files

                full_sample_names = [path.split(os.sep)[-1].replace(".wig", "") for
                                     path in wig_files]

            if len(bigwig_files) > 0:
                full_sample_names.extend([path.split(os.sep)[-1].replace(".bw", "").replace(".bigWig", "") for
                                          path in bigwig_files])

        # Sort names alphabetically and numerically
        full_sample_names, sort_idxs = self.naturalSort(full_sample_names, return_idxs = True)
        full_sample_names = [str(s) for s in full_sample_names]
        # Replace any underscores or dots as these are excluded from file names
        self.file_sample_names = [s.replace("_", "-").replace(".", "-") for s in full_sample_names]

        if len(full_sample_names) != len(np.unique(self.file_sample_names)):
            raise ValueError("Sample are named too similar as they need to be distinguishable without "
                             "_ and . characters. Please rename the sample files.")

        # Sort file paths to match order
        if len(self.bigwig_paths) > 0:
            self.bigwig_paths = self.bigwig_paths[sort_idxs]
        if allow_bams:
            if len(self.bam_paths) > 0:
                self.bam_paths = self.bam_paths[sort_idxs]

        if len(sample_names) == len(full_sample_names):
            # Match custom names with file names
            self.sample_names = dict(zip(full_sample_names, sample_names[sort_idxs]))
            if self.verbose > 1:
                print(f"Custom sample names were mapped as follows: {self.sample_names}")

        elif len(sample_names) > 0:
            raise ValueError(f"Could not match custom sample names with files found.\n"
                             f"{len(full_sample_names)} files were found, but sample_names "
                             f"is of length {len(sample_names)}.")

        else:
            # Use the full file names
            self.sample_names = dict(zip(full_sample_names, full_sample_names))

        # Generate numerical ID / index for each sample
        # e.g. [0,1,2] for samples named ["Patient_1", "Patient_2", "Control"]
        self.sample_ids = np.arange(len(self.sample_names), dtype = np.uint16)

    def setBlacklist(self, blacklist):
        if (blacklist is None) or (blacklist == ""):
            self.blacklist = None
        else:
            # Check blacklist is valid file
            self.blacklist = str(blacklist)
            if not os.path.exists(blacklist):
                raise ValueError(f'Could not find blacklist file "{blacklist}"')

    def setChromAttributes(self, chromosomes):
        """
        Set chromosome sizes and mean genome signal per bigWig for quality filtering.

        params:
            chromosomes: List of chromosomes.
        """

        if len(self.bigwig_paths) > 0:
            # Open each bigWig file in the list of paths
            bigwigs, self.bigwig_paths = self.openFiles(file_paths = self.bigwig_paths,
                                                        min_files = 1, verbose = self.verbose)
        elif len(self.bigwig_directory) > 0:
            # Open each bigWig file in the directory
            bigwigs, self.bigwig_paths = self.openFiles(directory = self.bigwig_directory,
                                                        min_files = 1, verbose = self.verbose)
        else:
            raise ValueError("Could not determine which bigWig files to run analysis on. "
                             "Please specify bigWigs of interest by setting either:\n"
                             "(a) bigwig_paths as a list/array of bigWig file paths\n"
                             "(b) bigwig_directory as a path to a folder containing the bigWig files")

        # Convert chromosomes to a set to prevent duplicates
        if isinstance(chromosomes, str):
            self.chromosomes = {chromosomes}
        else:
            self.chromosomes = set(chromosomes)

        # Set chromosome sizes
        self.checkChromosomes(bigwigs, chromosomes)
        self.chromosomes = np.array(list(self.chrom_sizes.keys()))
        # Calculate the global mean signal per sample
        self.mean_genome_signals = self.calculateMeanGenomeSignal(bigwigs)

    def getBamPaths(self):
        return self.bam_paths

    def getBigWigPaths(self):
        return self.bigwig_paths

    def getChromosomes(self):
        return self.chromosomes

    def getSampleNames(self, return_custom = True):
        """
        Returns list of sample names.

        params:
            return_custom: Set as True to return the user settable sample names, or False to return the
                           names derived from the input files. If the user did not set specific names,
                           these will be equivalent.
        """

        if return_custom:
            # Use set names
            return list(self.sample_names.values())
        else:
            # File derived names
            return list(self.sample_names.keys())

    def getSampleSigns(self, samples = []):
        """
        Classify samples by their signal as positive or negative.

        params:
            samples: List of sample names.
        """

        if len(samples) == 0:
            samples = self.getSampleNames(return_custom = False)

        # Classify samples by their signal as positive or negative
        sign_samples = {"Pos": [], "Neg": []}

        for sample in samples:
            sample_id = self.sampleToIndex(sample)

            if self.mean_genome_signals[sample_id] >= 0:
                sign_samples["Pos"].append(sample)
            else:
                sign_samples["Neg"].append(sample)

        sign_samples["Pos"] = np.array(sign_samples["Pos"])
        sign_samples["Neg"] = np.array(sign_samples["Neg"])

        return sign_samples

    @staticmethod
    def findBamChroms(bam_file):
        """
        Get a list of chromosomes from the BAM header.

        params:
            bam_file: BAM file to process.
        """

        # Get chromosomes from header
        command = ["samtools", "view", "-H", bam_file]
        result = subprocess.run(command, capture_output = True, text = True, check = True)

        chromosomes = []

        for line in result.stdout.splitlines():
            # Find sequence entry
            if line.startswith("@SQ"):
                fields = line.split("\t")
                for field in fields:
                    # Locate sequence name
                    if field.startswith("SN:"):
                        # Record chromosome name
                        chromosomes.append(field[3:])

        return chromosomes

    def sampleToIndex(self, sample_name):
        """
        Convert a sample name to a sample index
        """

        full_sample_names = self.getSampleNames(return_custom = False)
        custom_sample_names = self.getSampleNames(return_custom = True)

        if isinstance(sample_name, str):
            if sample_name in full_sample_names:
                bw_idx = np.where(np.array(full_sample_names) == sample_name)[0][0]
            elif sample_name in custom_sample_names:
                bw_idx = np.where(np.array(custom_sample_names) == sample_name)[0][0]
            else:
                raise ValueError(f'Invalid sample name "{sample_name}"')
        else:
            raise ValueError("Sample name must be a string")

        return bw_idx

    def checkChromosomes(self, bigwigs, chromosomes):
        """
        Check that all chromosomes set by the user to analyse are valid and present within
        the bigWig files.

        params:
            bigwigs: List of pyBigWig bigwig files.
            chromosomes: List of chromosomes.

        returns:
            chrom_lengths: Dictionary of valid chromosomes and their lengths.
        """

        if self.verbose > 0:
            if len(chromosomes) > 0:
                print("Checking provided chromosomes are valid")
            else:
                print("Setting chromosomes as autosomal and sex chromosomes")

        # Get the names of all chromosomes within the bigWigs
        all_found_chroms = set()

        for i in range(len(bigwigs)):
            all_found_chroms.update(set(bigwigs[i].chroms()))

        if len(chromosomes) > 0:
            chromosomes = set(chromosomes)
            # Check if any of the provided chromosomes to query are absent
            missing_chroms = np.array(list(chromosomes.difference(all_found_chroms)))
            # Record which were successfully found
            query_chroms = chromosomes & all_found_chroms
            raise_error = False

            if len(missing_chroms) > 0:
                if np.all(np.char.startswith(missing_chroms, "chr") == False):
                    # Add prefix to names and test to see if chromosome was named incorrectly
                    missing_chroms_renamed = set(["chr" + str(chrom) for chrom in missing_chroms])

                    if len(np.array(list(missing_chroms_renamed.difference(all_found_chroms)))) == 0:
                        # Update the chromosomes to query if successfully found matching names for
                        # them all
                        query_chroms.update(missing_chroms_renamed)
                    else:
                        raise_error = True
                else:
                    raise_error = True

            if raise_error:
                all_found_chroms = np.array(list(all_found_chroms))
                all_found_chroms.sort()

                raise ValueError(f"The following chromosomes were not found in the bigWig files: "
                                 f"{', '.join(missing_chroms)}.\n"
                                 f"Ensure they are named correctly and that you have provided the "
                                 f"right files.\n"
                                 f"The names of valid chromosomes found across the files are:"
                                 f"\n{', '.join(all_found_chroms)}")
        else:
            # Find all autosomal and sex chromosomes
            chromosomes = np.array([chrom for chrom in all_found_chroms if re.match(r'\Achr(\d+|o|w|x|y|z)$',
                                                                                    chrom, re.IGNORECASE)])
            if len(chromosomes) == 0:
                # Try again without the chr prefix
                chromosomes = np.array([chrom for chrom in all_found_chroms if re.match(r'\A(\d+|o|w|x|y|z)$',
                                                                                        chrom, re.IGNORECASE)])

            query_chroms = chromosomes

        # Reorder the chromosomes by name
        ordered_chromosomes = self.orderChroms(chromosomes = query_chroms)

        # Get size of each chromosome and determine what chromosomes each sample has
        chrom_sizes, sample_chromosomes = self.calculateChromSizes(bigwigs = bigwigs,
                                                                   chromosomes = ordered_chromosomes,
                                                                   get_sample_chroms = True)

        self.chrom_sizes = chrom_sizes
        self.sample_chromosomes = sample_chromosomes

    def calculateMeanGenomeSignal(self, bigwigs):
        """
        Calculate the mean signal across the genome per bigWig.

        params:
            bigwigs: List of opened bigWig files to extract stats from.
        """

        # Global mean signal per sample
        mean_genome_signals = np.zeros(len(bigwigs))

        for bw_idx in range(len(bigwigs)):
            # Calculate the average signal across all chromosomes in the bigWig
            bigwig = bigwigs[bw_idx]
            sum_data = bigwig.header()["sumData"]
            n_bases_covered = bigwig.header()["nBasesCovered"]

            if (sum_data == 0) or (n_bases_covered == 0):
                mean_genome_signals[bw_idx] = 0
            else:
                mean_genome_signals[bw_idx] = bigwig.header()["sumData"] / bigwig.header()["nBasesCovered"]

        return mean_genome_signals

    def updateSampleName(self, full_name, custom_name):
        """ Set a custom name for a sample.

        params:
            full_name:   The sample name matching the bigWig,
                         e.g. "b_cell_rep_1_1.bw" becomes "b_cell_rep_1_1".
            custom_name: Alternative name for the sample.
        """
        if full_name in self.sample_names.keys():
            self.sample_names[full_name] = custom_name
        else:
            raise IndexError(f"Sample {full_name} not found in sample_names")

        if self.verbose > 1:
            print(f"{full_name} was given the custom name {custom_name}")

    def regexFindSamples(self, regex, second_regex = "", ignore_case = False,
                         return_custom_names = True, exclude_samples = np.array([])):
        """
        Find all sample names that match regular expressions.

        params:
            regex:               Regex to match to sample names. For example, "b_cell" will match
                                 "treated_b_cell_1" and "b_cell_control" but not "t_cell_control_1".
            second_regex:        Optional additional regex to match to sample names. Setting this
                                 will enable pairs of sample names to be returned formed comparing
                                 the first and second regex. If this is set as the same value as
                                 regex, all paired combination of samples that match regex are returned.
            ignore_case:         Set as True to make the search case-insensitive.
            return_custom_names: Set as True to return custom set sample names, or False to return
                                 full sample names.
            exclude_samples:     Optionally set list of sample names to ignore.
        """

        if ignore_case:
            # Make case-insensitive
            re_case = re.IGNORECASE
        else:
            re_case = 0

        # Get sample name variants
        full_sample_names = self.getSampleNames(return_custom = False)
        custom_sample_names = self.getSampleNames(return_custom = True)
        exclude_samples = np.array(exclude_samples)
        n_exclude = 0

        if len(exclude_samples) > 0:
            # Find indexes of the sample names to ignore
            exclude_idxs = np.union1d(np.where(np.isin(full_sample_names, exclude_samples))[0],
                                      np.where(np.isin(custom_sample_names, exclude_samples))[0])
            n_exclude = len(exclude_idxs)

            if n_exclude > 0:
                # Remove names of samples
                full_sample_names = np.delete(full_sample_names, exclude_idxs)
                custom_sample_names = np.delete(custom_sample_names, exclude_idxs)

        # Record sample names that match the first regex
        regex_samples = []
        unique_second_regex = False

        if second_regex != "":
            create_pairs = True
            if regex != second_regex:
                # If second unique regex is given, record sample names that match it
                second_regex_samples = []
                unique_second_regex = True
        else:
            create_pairs = False

        # Check each sample name to see if it falls within either regular expression
        for full_name, custom_name in zip(full_sample_names, custom_sample_names):
            check_1 = re.search(regex, full_name, re_case)
            check_2 = re.search(regex, custom_name, re_case)
            if check_1 or check_2:
                if return_custom_names:
                    regex_samples.append(custom_name)
                else:
                    regex_samples.append(full_name)

            elif unique_second_regex:
                check_1 = re.search(second_regex, full_name, re_case)
                check_2 = re.search(second_regex, custom_name, re_case)
                if check_1 or check_2:
                    if return_custom_names:
                        second_regex_samples.append(custom_name)
                    else:
                        second_regex_samples.append(full_name)

        if len(regex_samples) == 0:
            if self.verbose > 0:
                print(f"No samples found with regex '{regex}'"
                      f'{(" after excluding " + str(n_exclude)) if n_exclude > 0 else ""}')
            # Nothing found so return empty array
            return np.array([])

        if create_pairs:
            # Combine sample names into pairs
            regex_sample_pairs = []

            if unique_second_regex:
                if len(second_regex_samples) == 0:
                    if self.verbose > 0:
                        print("No samples found with second regex '" + second_regex + "'")
                    return np.array([])

                for sample_1 in regex_samples:
                    for sample_2 in second_regex_samples:
                        if sample_1 != sample_2:
                            regex_sample_pairs.append([sample_1, sample_2])
            else:
                if len(regex_samples) == 1:
                    if self.verbose > 0:
                        print("Cannot form pairs for regex '" + regex + "' as only one sample found")
                    return np.empty((0, 2))
                else:
                    for i, sample_1 in enumerate(regex_samples):
                        for sample_2 in regex_samples[(i + 1):]:
                            regex_sample_pairs.append([sample_1, sample_2])

            return np.array(regex_sample_pairs)
        else:
            return np.array(regex_samples)

    def findCurrentFiles(self, directories, file_names_regex, clear_dir_contents = False,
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
            clear_dir_contents: Whether to remove files in all pre-existing directories if one or
                                more directory is missing.
            replace_existing:   Whether to overwrite previously created files.
        """

        if len(directories) == 0:
            raise ValueError("Directories cannot be empty")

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

        incomplete_bw_idxs = self.sample_ids

        if not replace_existing:
            # Set files to match
            target_files = self.file_sample_names
            # Ensure names are agnostic between dashes, underscores and dots
            target_files = [f.replace("-", "_").replace(".", "_") for f in target_files]
            # Set files to skip reading the signal for
            ignore_files = target_files.copy()

            for directory in current_files.keys():
                # Check to see if any of the files already exist
                check_files = [f.replace("-", "_").replace(".", "_")  for f in current_files[directory]]
                ignore_files = np.intersect1d(ignore_files, check_files)

            # Set files to create as those that could not be found
            # e.g. with samples "treatment_s1.bw", "treatment_s2.bw", "control_s1.bw",
            # if files have already been created for the normalised signal as
            # "signal_treatment-s1.npy.gz", "signal_treatment-s2.npy.gz"],
            # then only a file named "signal_control-s1.npy.gz" needs to be created
            incomplete_bw_idxs = np.setdiff1d(incomplete_bw_idxs,
                                              np.isin(target_files, ignore_files).nonzero()[0])

        return incomplete_bw_idxs

    def openDefaultSignal(self, bw_idx, chromosome, signal_type = ""):
        raise ValueError("openDefaultSignal not specified")

    def saveBigWig(self, file_name, directory, bw_idx = None, custom_sample_name = "", signal_type = "",
                   signals = [], chrom_sizes = {}, resize_signal = True, replace_existing = True):
        """
        Save a signal to a bigWig file.

        params:
            bw_idx:             Sample ID to save to file.
            custom_sample_name: If file name not set, can specify an alternative name for the same.
            file_name:          Name of bigWig file to save signal to.
            directory:          Full directory with folder to save the file to.
            signal_type:        Can be set to specify which type of signal to read.
            signals:            Allows specific signals to be saved to bigWig if specified.
                                If this parameter is set, it must be formatted as a list of signal
                                arrays/lists per chromosome. e.g. for chromosomes
                                "chr1", "chr6", "chrX", then signals could be set as
                                [np.array([0.5, 0.8, 0.7, ... , 4.5, 0, 0.1]), # chr1
                                 np.array([0.0, 0.0, 1.5, ... , 0.3, 0, 0.0]) # chr6
                                 np.array([8.2, 3.5, 3.5, ... , 2.7, 4.6, 6.6]])] # chrX
            chrom_sizes:        A dictionary of chromosomes to save signal for, along with their length.
                                e.g. for hg19 {"chr1": 249250621, "chr6": 171115067, "chrX": 155270560}.
            resize_signal:      If True, then chromosome signal will be padded or cropped if there is a
                                mismatch in length between it and the expected chromosome size.
                                If False, an error is raised if a mismatch occurs.
            replace_existing:   Whether to overwrite previously created files.
        """

        n_signals = len(signals)

        if file_name == "":
            raise ValueError("saveBigWig requires a file name, but none was given")

        if directory == "":
            raise ValueError("saveBigWig requires a directory, but none was given")

        if not(file_name.endswith(".bw") or file_name.endswith(".bigWig")):
            file_name = file_name + ".bw"
        file_name = os.path.join(directory, file_name)

        # Create output directory if it doesn't exist
        os.makedirs(directory, exist_ok = True)

        if (bw_idx is None):
            if n_signals == 0:
                raise ValueError("bw_idx must be specified to know which sample to save signal for")
            if custom_sample_name == "":
                # Unknown sample name
                custom_sample_name = "sample"

            # Check to see if user specified specific chromosomes to save
            if len(chrom_sizes) == 0:
                # Default to use chromosomes set initially
                chrom_sizes = self.chrom_sizes

        elif len(chrom_sizes) == 0:
            # Get sample specific chromosome sizes
            bigwig = pyBigWig.open(self.bigwig_paths[bw_idx])
            chrom_sizes = bigwig.chroms()
            chrom_sizes = {c: chrom_sizes[c] for c in self.chromosomes if c in chrom_sizes}

        if custom_sample_name == "":
            sample_name = self.getSampleNames(return_custom = True)[bw_idx]
        else:
            sample_name = custom_sample_name

        if not replace_existing:
            if os.path.isfile(file_name):
                file_size = os.path.getsize(file_name)

                if file_size < 1000:
                    if self.verbose > 1:
                        print(f"bigWig {file_name} was less than 1000 bytes so will be recreated")

                    # File is small, so likely missing signal
                    replace_existing = True

                else:
                    try:
                        # Attempt to open the bigWig if it already exists
                        bigwig = pyBigWig.open(file_name)

                    except:
                        if self.verbose > 1:
                            print(f"bigWig {file_name} could not be opened so will be recreated")

                        # If bigWig failed to open, then recreate it
                        replace_existing = True

            else:
                # File did not exist, so create it
                replace_existing = True

        if not replace_existing:
            if self.verbose > 1:
                print(f'bigWig "{file_name}" already exists')

            return None

        if self.verbose > 0:
            print(f'Saving signal for {sample_name} to bigWig "{file_name}"')

        # Create file if doesn't exist
        open(file_name, "w").close()

        # Write signal to bigWig
        bigwig = pyBigWig.open(file_name, "w")

        # Add chromosome sizes to header
        bigwig.addHeader([(chrom, size) for chrom, size in chrom_sizes.items()])
        chromosomes = np.array(list(chrom_sizes.keys()))
        n_chroms = len(chromosomes)

        if n_signals > 0:
            if n_chroms != n_signals:
                raise ValueError(f"{n_signals} signals could not be matched to {n_chroms} chromosomes")

        chroms_added = []

        for chrom_idx in range(n_chroms):
            chrom = chromosomes[chrom_idx]

            if n_signals == 0:
                chrom_signal = self.openDefaultSignal(bw_idx = bw_idx,
                                                      chromosome = chrom,
                                                      signal_type = signal_type)

                if len(chrom_signal) == 0:
                    # Skip the chromosome if signal not found
                    continue
            else:
                try:
                    # Use the signal a user has specified and index the array matching the chromosome
                    chrom_signal = np.array(signals[chrom_idx], dtype = np.float32)
                except:
                    raise ValueError(f"Could not find signal for {chrom} in provided signal list")

            chrom_signal_size = len(chrom_signal)
            expected_size = chrom_sizes[chrom]

            if chrom_signal_size == 0:
                if self.verbose > 0:
                    print(f"Signal is missing for {sample_name} at {chrom}")
                continue

            elif chrom_signal_size != expected_size:
                if not resize_signal:
                    raise ValueError(f"{chrom} has length {expected_size}, but signal has length "
                                    f"{chrom_signal_size}")

                elif chrom_signal_size > expected_size:
                    # Crop signal to fit expected size
                    chrom_signal = chrom_signal[:expected_size]
                else:
                    # Pad signal to expected size
                    padded_signal = np.zeros(expected_size, dtype = np.float32)
                    padded_signal[:chrom_signal_size] = chrom_signal
                    chrom_signal = padded_signal
                    del padded_signal

            # Remove adjacent duplicated values for saving bigWig intervals
            # e.g. for signal [0.1, 0.1, 0.1, 5.7, 5.7, 5.7, 3.4, 3.4, 3.4, 3.4, 3.4, 3.4, 5.7, ...],
            # extract the values [0.1, 5.7, 3.4, 5.7, ...] and coordinates [0, 3, 6, 12, ...]
            non_consecutive_idxs = np.ones(expected_size, dtype = bool)
            non_consecutive_idxs[1:] = chrom_signal[1:] != chrom_signal[:-1]
            interval_values = chrom_signal[non_consecutive_idxs]
            interval_coords = np.where(non_consecutive_idxs)[0]
            # Add intervals of normalised signal to new bigWig
            bigwig.addEntries(np.repeat(chrom, len(interval_values)),
                              starts = interval_coords,
                              ends = np.append(interval_coords[1:], len(chrom_signal)),
                              values = interval_values)

            chroms_added.append(chrom)

        # Close to save contents of file
        bigwig.close()

        if (self.verbose > 0) and (len(chroms_added) == 0):
            print(f"Warning: No chromosome signal saved to bigWig {file_name}")

    @staticmethod
    def saveBED(file_name, contents_df, track_name, description, use_score = 0):
        """
        Write contents within a dataframe to BED file.

        params:
            file_name:   Name of BED file to save to.
            contents_df: DataFrame to write as BED.
            track_name:  Custom track name.
            description: Custom description.
            use_score:   Set as 0 for no score, or 1 to use score.
        """

        # Open the file and set to write
        bed_file = open(file_name, "w")

        # Add BED file header
        header = f'track name="{track_name}" '
        header += f'description="{description}" '
        header += f"useScore={use_score}\n"
        bed_file.write(header)
        bed_file.close()

        # Append lines to BED file
        contents_df.to_csv(file_name, sep = "\t", header = False, index = False, mode = "a")

    def createChromSizes(self, chrom_sizes_file = ""):
        """
        Create a tab separated file with chromosome names and their sizes.

        params:
            chrom_sizes_file: File name to save to.
        """

        if not chrom_sizes_file:
            os.makedirs(self.output_directories["bed"], exist_ok = True)
            chrom_sizes_file = os.path.join(self.output_directories["bed"],
                                            f'{self.analysis_name.replace(" ", "_")}.chrom.sizes')

        chrom_sizes_df = pd.DataFrame({"chrom": self.chrom_sizes.keys(),
                                       "size": self.chrom_sizes.values()})
        chrom_sizes_df.to_csv(chrom_sizes_file, header = False, index = False, sep = "\t")
        self.chrom_sizes_file = chrom_sizes_file

    def findRegionsInRange(self, regions, start_coord, end_coord, cap_regions=False):
        return find_regions_in_range(regions, start_coord, end_coord, cap_regions)

    def plotTracks(self, chromosome, start_coord, end_coord, signals = {},
                   bar_regions = [], bar_labels = None, y_intercept = None, y_intercept_labels = "",
                   overlay_plots = False, plot_samples = [], plot_bigwigs = [], plot_labels = [],
                   main_title = "", legend_title = None, custom_colours = [], y_intercept_colour = None,
                   bar_colour = "darkgrey", same_y_axis = True, share_y_intercepts = True, custom_y = [],
                   hide_multiple_x_axis = False, signal_transparency = 0.5, plot_width = 15,
                   plot_height = 0, pdf_name = ""):
        """
        Plot signal over a specified region for one or more samples.

        params:
            chromosome:           Chromosome to plot, e.g. "chr1".
            start_coord:          Position of first base pair to plot.
            end_coord:            Position of last base pair to plot.
            signals:              Whole chromosome signals can be provided manually by setting
                                  this as a dictionary of names and signal arrays, or read
                                  automatically if not set.
            bar_regions:          List of arrays of coordinates of peaks / zones / regions to plot as
                                  bars at the top.
            bar_labels:           Name to add to the legend to identify bar regions.
            y_intercept:          Set as a number or list of numbers to plot y-intercepts (horizontal line).
            y_intercept_labels:   A string or list of names for y axis intercepts (if provided).
            overlay_plots:        Set as True to plot sample signals on top of one another, or False
                                  for sub-plots.
            plot_samples:         List of samples to plot if custom signals not given.
            plot_bigwigs:         List of bigWigs to plot if custom signals and samples not given.
            plot_labels:          List of custom names for samples.
            main_title:           Custom title to display above plot.
            legend_title:         Custom title for legend.
            custom_colours:       List of colours to map to samples, or string to use same colour for
                                  all samples.
            bar_colour:           Colour of peak / zone / region bars (if bar_regions given).
            y_intercept_colour:   A string or list of colours for y axis intercepts (if provided).
            same_y_axis:          Whether to plot all samples with the same y-axis range.
            share_y_intercepts:   Whether to plot all y-intercepts on every sub-plot.
            custom_y:             Optionally specify the y-axis range in format [first, last],
                                  e.g. [0, 200].
            hide_multiple_x_axis: Set as True to only display the x-axis labels for the last sub-plot.
            signal_transparency:  Opacity of the sample's signal.
            plot_width:           Length of the plot.
            plot_height:          Can be used to manually set the height of the plot.
                                  By default, this is determined by the number of sub-plots.
            pdf_name:             To save plot to PDF, set this as a file name.
        """

        custom_bigwigs = False

        if len(signals) == 0:
            custom_sample_names = []

            if len(self.bigwig_paths) == 0:
                raise ValueError("Cannot plot sample signals as bigwig_paths was not set")

            # Get names of all samples
            if isinstance(self.sample_names, dict):
                sample_names = self.getSampleNames(return_custom = False)
                custom_sample_names = self.getSampleNames(return_custom = True)

            elif isinstance(self.sample_names, np.ndarray):
                sample_names = self.sample_names
            elif self.sample_names is None:
                raise ValueError("sample_names was not set")
            else:
                raise ValueError(f"sample_names has unsupported type {type(self.sample_names)}")

            if len(plot_samples) > 0:
                if isinstance(plot_samples, str):
                    plot_signals = np.array([plot_samples])
                else:
                    plot_signals = np.array(plot_samples)

                # Check that samples to plot match samples
                if len(np.setdiff1d(plot_samples, sample_names)) > 0:
                    # If avaliable, check custom sample names too
                    custom_names_set = len(custom_sample_names) != 0
                    custom_names_set &= len(np.setdiff1d(custom_sample_names, plot_samples)) == 0

                    if custom_names_set:
                        if len(custom_sample_names) != len(sample_names):
                            raise ValueError("Custom sample names must be unique")

                        # Convert custom sample names to original names
                        sample_name_map = {v: k for k, v in self.sample_names.items()}
                        plot_signals = np.array([sample_name_map[s] for s in plot_samples])

                    else:
                        raise Exception("Cannot find samples specified in plot_samples")

            elif len(plot_bigwigs) > 0:
                custom_bigwigs = True

                if isinstance(plot_bigwigs, str):
                    plot_bigwigs = np.array([])
                else:
                    plot_bigwigs = np.array(plot_bigwigs)

                plot_signals = []

                for file in plot_bigwigs:
                    if not (file.endswith(".bw") or file.endswith(".bigWig")):
                        raise ValueError(f'"{file}" is not a bigWig')
                    elif not os.path.exists(file):
                        raise FileNotFoundError(f'bigWig "{file}" does not exist')
                    else:
                        # Get sample name from file path
                        name = file.split(os.sep)[-1].replace(".bw", "").replace(".bigwig", "")
                        plot_signals.append(name)

                if len(plot_labels) != len(plot_signals):
                    plot_labels = plot_signals

                plot_bw_idxs = np.arange(len(plot_bigwigs))
                bigwig_row_map = dict(zip(plot_bigwigs, plot_bw_idxs))

            else:
                # Default to plot all samples
                plot_signals = sample_names

            # Remove potential duplicates
            plot_signals = np.unique(plot_signals)

            if len(plot_bigwigs) == 0:
                custom_bigwigs = False

                # Record bigWig paths of samples to plot
                plot_bigwigs = []
                # Convert to indexes to match samples to bigWigs
                plot_bw_idxs = np.zeros(len(plot_signals), dtype = np.uint16)
                missing_samples = []

                for i, s in enumerate(plot_signals):
                    sample_idxs = np.where(np.atleast_1d(sample_names) == s)[0]

                    if len(sample_idxs) == 1:
                        bw_idx = sample_idxs[0]
                        plot_bw_idxs[i] = bw_idx
                        plot_bigwigs.append(self.bigwig_paths[bw_idx])
                    else:
                        missing_samples.append(s)

                if len(missing_samples) > 0:
                    raise ValueError(f"Unknown sample name{'s' if len(missing_samples) != 1 else ''}: "
                                     f"{', '.join(chr(34) + s + chr(34) for s in missing_samples)}")

                if len(plot_labels) != len(plot_signals):
                    if custom_sample_names:
                        plot_labels = np.array(custom_sample_names)[plot_bw_idxs]
                    else:
                        plot_labels = np.array(sample_names)[plot_bw_idxs]

        elif not isinstance(signals, dict):
            raise ValueError("signals must be set as a dictionary of signal names and arrays, or "
                             "left empty.\n"
                             'For example, signals = {"signal_a": [0,1,2,...,1], "signal_b": '
                             "[1,2,2,...,0]}.")

        else:
            # Derive signal names from signals dictionary
            plot_signals = list(signals.keys())

            if len(plot_labels) != len(plot_signals):
                plot_labels = plot_signals

        n_samples = len(plot_signals)
        plot_signal_idxs = np.arange(n_samples)

        if not isinstance(self.chrom_sizes, dict):
            raise ValueError("chrom_sizes was not set")

        # Cast coordinates as integers
        start_coord = int(start_coord)
        end_coord = int(end_coord)

        # Error checks for coordinates
        if start_coord > end_coord:
            raise Exception("Start coordinate cannot exceed the end coordinate")
        elif end_coord > self.chrom_sizes[chromosome]:
            raise Exception(f"Cannot create plot as {chromosome} has length "
                            f"{self.chrom_sizes[chromosome]}, but the given end coordinate "
                            f"{end_coord} exceeds this.")

        n_bar_regions = len(bar_regions)

        if n_bar_regions > 0:
            if np.any([isinstance(p, pd.DataFrame) for p in bar_regions]):
                print("DataFrame bar_regions not supported")
                return None
            if not isinstance(bar_regions, list):
                raise ValueError("bar_regions must be given as a list of arrays")
            elif n_bar_regions > 1:
                if (not same_y_axis) or (len(bar_regions) != n_samples):
                    raise ValueError("Number of bar regions and number of samples to plot does not match")

            if bar_labels is None:
                bar_labels = [f"Regions {i}" for i in range(1, n_bar_regions + 1)]
            elif isinstance(bar_labels, str):
                bar_labels = [bar_labels]
            elif isinstance(bar_labels, (list, np.ndarray)):
                bar_labels = list(bar_labels)
                n_bar_labels = len(bar_labels)

                if n_bar_labels != n_bar_regions:
                    if n_bar_labels == 1:
                        # Use the same label
                        bar_labels = bar_labels * n_bar_regions
                    else:
                        raise ValueError("Number of bar labels and bar regions don't match")
            else:
                raise ValueError("bar_labels must be set as a string or a list")

        plot_y_intercept = True

        if isinstance(y_intercept, (int, np.integer, float, np.floating)):
            # Plot a y-axis line
            y_intercepts = np.array([y_intercept])
        elif isinstance(y_intercept, (list, np.ndarray)):
            # Plot multiple y-axis lines
            y_intercepts = np.array(y_intercept)
        else:
            plot_y_intercept = False

        if plot_y_intercept:
            n_intercepts = len(y_intercepts)
            y_intercept_colours = []

            if isinstance(y_intercept_labels, str):
                if (len(y_intercept_labels) > 0) and (n_intercepts == 1):
                    # Match single label to single y intercept value
                    y_intercept_labels = np.array([y_intercept_labels])
                else:
                    y_intercept_labels = []

            elif isinstance(y_intercept_labels, (list, np.array)):
                if len(y_intercept_labels) != n_intercepts:
                    raise ValueError(f"Could not match y intercepts to labels.\n"
                                     f"{n_intercepts} y intercept{' was' if n_intercepts == 1 else 's were'}"
                                     f" given with {len(y_intercept_labels)} labels.")
                else:
                    y_intercept_labels = np.array(y_intercept_labels)

            else:
                raise ValueError("y_intercept_labels must be either a string, list or array")

            if isinstance(y_intercept_colour, str):
                if (n_intercepts == 1) and (len(y_intercept_colour) > 0):
                    y_intercept_colours = np.array([y_intercept_colour])

            elif isinstance(y_intercept_colour, (list, np.ndarray)):
                if len(y_intercept_colour) != n_intercepts:
                    raise ValueError(f"Could not match y intercept colours to labels."
                                     f"{n_intercepts} y intercepts were given "
                                     f"with {len(y_intercept_colour)} colours.")
                else:
                    y_intercept_colours = np.array(y_intercept_colour)

            elif y_intercept_colour is not None:
                raise ValueError("y_intercept_colour must be either a string, list or array")

            if overlay_plots:
                # Plot all y-axis intercepts onto the same sub-plot
                share_y_intercepts = True
            else:
                share_y_intercepts = bool(share_y_intercepts)

                if not share_y_intercepts:
                    if n_intercepts != n_samples:
                        raise ValueError(f"Cannot determine which y-intercept to match to which "
                                         f"signal as the number of y-intercepts ({n_intercepts}) "
                                         f"does not match the number of signals ({n_samples})")

        trace_colour_dict = {}

        if isinstance(custom_colours, str):
            # Map same colour to samples
            trace_colour_dict = dict(zip(plot_signals, [custom_colours] * len(plot_signals)))

        elif len(custom_colours) == n_samples:
            # Map custom colours to samples
            trace_colour_dict = dict(zip(plot_signals, custom_colours))

        elif len(custom_colours) > n_samples:
             # Map custom colours to samples
             trace_colour_dict = dict(zip(plot_signals, custom_colours[:n_samples]))

        elif (len(custom_colours) > 0) and (self.verbose > 0):
            print(f"Warning: cannot map {len(custom_colours)} "
                  f"custom colours to {n_samples} sample{'s' if n_samples != 1 else ''}")


        if len(trace_colour_dict) == 0:
            # Create list of hex colours to represent all samples
            trace_colours = np.array(list(color_palette("bright", len(plot_signals)).as_hex()))
            # Convert to dictionary mapping samples to plot with their colour
            trace_colour_dict = dict(zip(plot_signals, [trace_colours[i] for i in plot_signal_idxs]))

        if pdf_name:
            if not pdf_name.endswith(".pdf"):
                pdf_name = pdf_name + ".pdf"

            # Create directory to store plots
            os.makedirs(self.output_directories["plots"], exist_ok = True)

        coords_diff = end_coord - start_coord

        # If signals not provided, read signal from file
        if len(signals) == 0:
            signals = np.zeros((len(plot_signals), coords_diff))

            if (len(plot_signals) == 1) or (self.n_cores == 1):
                bw_idx = plot_bw_idxs[0]
                signals[0] = self.extractChunkSignal(bw_idx = bw_idx if not custom_bigwigs else None,
                                                     bigwig_file = plot_bigwigs[0],
                                                     chromosome = chromosome,
                                                     start_idx = start_coord,
                                                     end_idx = end_coord,
                                                     pad_end = True)

            else:
                with ProcessPoolExecutor(self.n_cores) as executor:
                    read_signal_processes = [executor.submit(self.extractChunkSignal,
                                                             bw_idx = bw_idx if not custom_bigwigs else None,
                                                             bigwig_file = plot_bigwigs[i],
                                                             chromosome = chromosome,
                                                             start_idx = start_coord,
                                                             end_idx = end_coord,
                                                             pad_end = True,
                                                             return_file = True) for i, bw_idx in enumerate(plot_bw_idxs)]

                    for process in as_completed(read_signal_processes):
                        # Get the signal and the file as an identifier
                        bigwig_file, signal = process.result()

                        # Convert file into signal index
                        if custom_bigwigs:
                            row_idx = bigwig_row_map[bigwig_file]
                        else:
                            bw_idx = np.where(self.bigwig_paths == bigwig_file)[0][0]
                            row_idx = np.where(plot_bw_idxs == bw_idx)[0][0]

                        signals[row_idx] = signal

                    if self.checkParallelErrors(read_signal_processes):
                        raise RuntimeError("plotTracks failed to complete. To debug, see trace above.")
        else:
            # Convert to numpy array
            signals = np.vstack(list(signals.values()))
            signal_length = signals.shape[1]

            if signal_length < coords_diff:
                raise ValueError(f"Signals are smaller than range {chromosome}:{start_coord}-{end_coord}")
            elif signal_length != end_coord - start_coord:
                # If full signal given, sub-set
                signals = signals[:, start_coord:end_coord]

        plot_bar_regions = False

        if len(bar_regions) > 0:
            # Filter to find those within the coordinates and cap their boundaries
            bar_regions = self.findRegionsInRange(regions = bar_regions,
                                                  start_coord = start_coord,
                                                  end_coord = end_coord,
                                                  cap_regions = True)

            for i in range(len(bar_regions)):
                bar_region_coords = bar_regions[i]
                if not plot_bar_regions:
                    if np.sum(bar_region_coords) > 0:
                        # Found one or more valid regions to plot
                        plot_bar_regions = True

        border_pad = 0
        use_global_y = True

        if isinstance(custom_y, int):
            if custom_y < 0:
                min_y, max_y = custom_y, 0
            else:
                min_y, max_y = 0, custom_y

        elif len(custom_y) == 2:
            min_y, max_y = custom_y

        elif overlay_plots or same_y_axis:
            # Calculate the global lowest and highest signal intensity
            min_y = np.nanmin(signals)
            max_y = np.nanmax(signals)
            # Round to nearest 5
            min_y = round(math.floor(min_y / 5)) * 5
            max_y = round(math.ceil(max_y / 5)) * 5
            # Add 1/10th whitespace to top/bottom of plot to prevent signal and boundary overlapping
            if min_y < 0:
                border_pad = np.abs(min_y / 10)
            if max_y > 0:
                border_pad = max((max_y / 10), border_pad)

            if max_y == 0 and min_y == 0:
                print("Warning: All signals were zero")

        else:
            # Each subplot has its own y-axis height
            use_global_y = False

        if use_global_y and plot_bar_regions:
            bar_boundary_height = max_y / 20

        # Set plot dimensions
        n_plots_above = 0

        if overlay_plots:
            # Plot single graph
            n_subplots = 1 + n_plots_above
            if plot_height <= 0:
                plot_height = 3 + (n_plots_above * 2.5)
            height_rations = (([1] * n_plots_above) + [2.5])
        else:
            # Make plot longer as including multiple subplots
            n_subplots = len(signals) + (len(signals) * n_plots_above)
            if plot_height <= 0:
                plot_height = (3 * len(signals)) + (n_plots_above * 2.5)
            height_rations = (([1] * n_plots_above) + [2.5]) * len(signals)

        # Create subplots
        fig, ax = plt.subplots(nrows = n_subplots,
                               ncols = 1,
                               figsize = (plot_width, plot_height),
                               gridspec_kw = {'height_ratios': height_rations},
                               constrained_layout = True)

        # Set the x-axis coordinates shared for all tracks
        x = np.arange(start_coord, end_coord)
        last_row_idx = len(signals) - 1

        # Iterate through samples
        for signal_name, label, row_idx in zip(plot_signals, plot_labels, plot_signal_idxs):
            row_signal = signals[row_idx]
            row_min_y = round(math.floor(min(row_signal) / 5)) * 5
            row_max_y = round(math.ceil(max(row_signal) / 5)) * 5

            # Set the axis to plot the track on
            if n_subplots == 1:
                plot_ax = ax
            else:
                if overlay_plots:
                    plot_ax = ax[n_plots_above]
                else:
                    plot_ax = ax[(n_plots_above * (row_idx + 1)) + row_idx]

            # Plot the y axis coordinates for the specific track
            plot_ax.plot(x,
                         row_signal,
                         color = trace_colour_dict[signal_name],
                         alpha = signal_transparency)

            try:
                if row_min_y < 0:
                    # Fill area above line
                    plot_ax.fill_between(x,
                                         row_signal,
                                         where = row_signal < 0,
                                         color = trace_colour_dict[signal_name],
                                         label = label,
                                         alpha = signal_transparency)
                if row_max_y > 0:
                    # Fill area below line
                    plot_ax.fill_between(x,
                                         row_signal,
                                         where = row_signal > 0,
                                         color = trace_colour_dict[signal_name],
                                         label = label,
                                         alpha = signal_transparency)

            except Exception as e:
                print(f"Error: Could not plot filled area under curve for sample {label}")
                print(e)

            if (len(custom_y) != 2) and (not same_y_axis) and (not overlay_plots):
                # Calculate local lowest and highest signal intensity
                min_y = row_min_y
                max_y = row_max_y

                if (self.verbose > 0) and (max_y == 0) and (min_y == 0):
                    print(f"Warning: the signal for {label} was zero for the region")
                elif min_y > 0:
                    min_y = 0
                elif max_y < 0:
                    max_y = 0

                # Add 1/10th whitespace to top of plot to prevent signal and boundary overlapping
                if min_y < 0:
                    border_pad = np.abs(min_y / 10)
                if max_y > 0:
                    border_pad = max((max_y / 10), border_pad)

            if plot_bar_regions:
                # Determine which bar regions to plot (if any)
                bar_region_coords = np.empty((0, 2))

                if overlay_plots:
                    if row_idx == 0:
                        # Only plot one lot of bar regions if all signal on same axis
                        bar_region_coords = bar_regions[0]
                else:
                    if len(bar_regions) == 1:
                        # Plot the same bar regions for each sample
                        bar_region_coords = bar_regions[0]
                    else:
                        # Plot bar regions specific to the sample
                        bar_region_coords = bar_regions[row_idx]

                if not use_global_y:
                    # Use individual y-axis height to set the boundary
                    bar_boundary_height = max_y / 20

                if bar_region_coords.shape[0] > 0:
                    bar_label = bar_labels[row_idx]

                    # Iterate over bar regions for the sample
                    for coords in bar_region_coords:
                        bar_region_x = coords[0]
                        bar_region_y = coords[1]

                        # Plot region bar boundary at the top of the plot
                        plot_ax.add_patch(patches.Rectangle((bar_region_x, # lower-left x-coord
                                                             max_y - bar_boundary_height + border_pad), # lower-left y-coord
                                                             bar_region_y - bar_region_x, # Width
                                                             bar_boundary_height + border_pad, # Height
                                                             color = bar_colour,
                                                             linewidth = 0,
                                                             label = bar_label))
                        # Ensure label is added only once
                        bar_label = ""

            if (overlay_plots and (row_idx == 0)) or (not overlay_plots):
                # Set the axis limits
                plot_ax.set_ylim([min_y, max_y + border_pad])
                plot_ax.set_xlim([start_coord, end_coord])
                # Set y-axis title
                plot_ax.set_ylabel("Signal")

            if hide_multiple_x_axis and row_idx != last_row_idx:
                # Hide x-axis labels for each sub-plot except the last
                plot_ax.get_xaxis().set_visible(False)

            if plot_y_intercept:
                label = ""
                colour = None

                if share_y_intercepts:
                    # Plot all y-axis intercept lines
                    for y_idx in range(n_intercepts):
                        y = y_intercepts[y_idx]

                        if isinstance(y_intercept_labels, np.ndarray):
                            label = y_intercept_labels[y_idx]
                        if len(y_intercept_colours) > 0:
                            colour = y_intercept_colours[y_idx]

                        plot_ax.axhline(y = y, color = colour, linestyle = "--", label = label)
                else:
                    # Plot one y-axis intercept line
                    y = y_intercepts[row_idx]

                    if isinstance(y_intercept_labels, np.ndarray):
                        label = y_intercept_labels[row_idx]
                    if len(y_intercept_colours) > 0:
                        colour = y_intercept_colours[row_idx]

                    plot_ax.axhline(y = y, color = colour, linestyle = "--", label = label)

            plot_ax.legend(title = legend_title, loc = "upper right")
            plot_ax.ticklabel_format(style = "plain", useOffset = False)

        if len(main_title) > 0:
            # Set a main title above the subplots
            fig.suptitle(main_title, fontweight = "bold")

        # Disable scientific notation
        plt.ticklabel_format(style = "plain", useOffset = False)

        if pdf_name:
            plt.savefig(os.path.join(self.output_directories["plots"], pdf_name),
                        format = "pdf", bbox_inches = "tight")

        plt.show()
