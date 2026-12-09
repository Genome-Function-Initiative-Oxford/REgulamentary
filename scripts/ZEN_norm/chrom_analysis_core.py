import numpy as np
import pyBigWig
import os
import glob
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from ._chrom_utils import order_chroms, calculate_chrom_sizes

class ChromAnalysisCore:
    # Define attributes in slots to reduce RAM usage
    __slots__ = ("sample_names", "chromosomes", "chrom_sizes", "output_directories", "n_cores",
                 "analysis_name", "verbose")
    def __init__(self, analysis_name = "Analysis", n_cores = 1, verbose = 1):
        """
        Core parent class for analysing bigWig signal.

        params:
            n_cores:             The number of cores / CPUs to use if using multiprocessing.
            analysis_name:       Custom name of folder to save results to. By default this will
                                 be set to "Analysis".
            verbose:             Set as an integer > 0 to display progress messages.
        """

        # Initialise output directories
        self.output_directories = {}

        # Set base parameters
        self.setNCores(n_cores)
        self.setAnalysisName(analysis_name)
        self.setVerbose(verbose)

        # Set directories to save intermediate files and results
        temp_dir = os.path.join(self.analysis_name, "Temp")
        results_dir = os.path.join(self.analysis_name, "Results")

        self.output_directories = {"temp": temp_dir,
                                   "results": results_dir,
                                   "plots": os.path.join(results_dir, "Plots")}

    def __str__(self):
        """ Format parameters in user readable way when print is called on an object """

        if self.verbose <= 0:
            verbose_msg = "(silent)"
        elif self.verbose == 1:
            verbose_msg = "(active)"
        else:
            verbose_msg = "(debugging mode)"

        message = (f'{self.__class__.__name__} object for "{self.analysis_name}"\n'
                   f"   * Output directory: {self.getOutputDirectory()}\n"
                   f"   * Resources: {self.n_cores} cores\n"
                   f"   * Verbose: {self.verbose} {verbose_msg}")

        return message

    def setNCores(self, n_cores):
        try:
            self.n_cores = max(int(n_cores), 1)
        except:
            raise ValueError("n_cores must be a non-negative integer as this is the number of "
                             "CPUs to use for parallelisation.")

    def setAnalysisName(self, analysis_name):
        if (analysis_name is None) or (analysis_name == ""):
            # Set a name for the analysis results folder
            self.analysis_name = "Analysis"
        else:
            self.analysis_name = str(analysis_name)

        if self.output_directories:
            # Rename directories to save to
            old_dirs = self.output_directories.values()
            new_dirs = [os.path.join(self.analysis_name,
                                     os.path.join(*i.split(os.sep)[1:])) for i in old_dirs]
            self.output_directories = dict(zip(self.output_directories.keys(), new_dirs))

    def setVerbose(self, verbose):
        try:
            self.verbose = int(verbose)
        except:
            self.verbose = 1

    def getAnalysisName(self):
        return self.analysis_name

    def getOutputDirectory(self):
        return os.path.join(os.getcwd(), self.analysis_name)

    @staticmethod
    def fileDownload(file_path, ftp_path):
        """
        Run wget to download a file.

        params:
            file_path: Path to save file to.
            ftp_path:  URL of BAM or bigWig file to download.
        """

        try:
            subprocess.run(["wget", "--progress=bar:force:noscroll", "-O", file_path, ftp_path],
                           check = True)
            return None
        except subprocess.CalledProcessError as e:
            return e

    @staticmethod
    def indexBAM(bam_file):
        command = ["samtools", "index", str(bam_file)]

        try:
            subprocess.run(command, check = True)
        except Exception as e:
            print(f'Failed to create BAM index file for "{bam_file}" due to exception {e}')

    @staticmethod
    def downloadFTP(ftp_paths, directory = None, n_threads = 1, replace_existing = False,
                    verbose = 1):
        """
        Download BAM, bigWig or BED files by FTP into a directory.

        params:
            ftp_paths:        List of URLs of BAM or bigWig files to download.
            directory:        Directory to store files into.
            n_threads:        The number of threads to use if using multithreading.
            replace_existing: Whether to overwrite previously created files.
            verbose:          Set as an integer > 0 to display progress messages.
        """

        if directory is None:
            # Use current directory
            directory = os.getcwd()
        else:
            # Create directory to download bigWigs into
            os.makedirs(directory, exist_ok = True)

        file_extensions = (".bam", ".bw", ".bigWig", ".bed")

        if n_threads > 1:
            executor = ThreadPoolExecutor(n_threads)

        download_threads = []
        bai_threads = []

        # Record downloaded files and BAM files to create indexes for
        downloaded_files = []
        bam_files = []
        bam_names = []

        for ftp_path in ftp_paths:
            # Get name of file to save contents to
            file = ftp_path.split(os.sep)[-1]
            file = file.split("file=")[-1]
            file = file.replace("%2E", ".").replace("%2", "-").replace("%5F", "_")
            file_path = os.path.join(directory, file)

            # Check file has a valid extension
            if file.endswith(file_extensions):
                if file.endswith("bam"):
                    file_type = "BAM"
                elif file.endswith("bed"):
                    file_type = "BED"
                else:
                    file_type = "bigWig"

                if not replace_existing:
                    if os.path.exists(file_path):
                        if os.path.getsize(file_path) > 0:
                            if file_type == "BAM":
                                # Check if the BAM index exists, and if not set to create it
                                bai_path = f"{file_path}.bai"

                                if not os.path.exists(bai_path):
                                    bam_files.append(file_path)
                                    bam_names.append(file)
                                elif os.path.getsize(bai_path) == 0:
                                    bam_files.append(file_path)
                                    bam_names.append(file)

                            # Skip download if the file already exists
                            continue

                if file_type == "BAM":
                    bam_files.append(file_path)
                    bam_names.append(file)

                downloaded_files.append(file_path)

                if verbose > 0:
                    print(f"Downloading {file_type} {file}")

                # Download the file
                if n_threads > 1:
                    download_threads.append(executor.submit(ChromAnalysisCore.fileDownload,
                                                            file_path = file_path,
                                                            ftp_path = ftp_path))
                else:
                    ChromAnalysisCore.fileDownload(file_path, ftp_path)

            elif verbose > 0:
                print(f"Cannot download file {file} as it is not a BAM, bigWig or BED")

        if download_threads:
            for thread in as_completed(download_threads):
                # Force threads to complete before continuing
                e = thread.result()

                if e is not None and verbose > 0:
                    print(e)

        for file_path in downloaded_files:
            # Check if files downloaded successfully
            if os.path.exists(file_path):
                if os.path.getsize(file_path) == 0:
                    if verbose > 0:
                        print(f"Warning: Removing empty {file_type} {file_path}")

                    # Remove empty file
                    os.remove(file_path)
                    continue

                elif file_path in bam_files:
                    # Create BAM indexes
                    if n_threads > 1:
                        bai_threads.append(executor.submit(ChromAnalysisCore.indexBAM,
                                                           bam_file = file_path))
                    else:
                        ChromAnalysisCore.indexBAM(file_path)

        if bai_threads:
            for thread in as_completed(bai_threads):
                # Force threads to complete before continuing
                thread.result()

        for file, bam_path in zip(bam_names, bam_files):
            bai_path = f"{bam_path}.bai"

            if os.path.exists(bai_path):
                if os.path.getsize(bai_path) == 0:
                    if verbose > 0:
                        print(f"Warning: Removing empty BAM index {bai_path}")

                    # Remove empty file
                    os.remove(bai_path)

            elif verbose > 0:
                print(f"Error occurred creating BAM index {bai_path.split(os.sep)[-1]}")

    @staticmethod
    def checkValidDirectory(directory):
        """
        Raises error if directory is missing or empty.
        """

        if not os.path.exists(directory):
            raise FileNotFoundError(f'Directory does not exist: "{directory}"')
        elif len(os.listdir(directory)) == 0:
            raise FileNotFoundError(f'Directory is empty: "{directory}"')

    @staticmethod
    def createPairs(samples, sample_groups = {}):
        """
        From an array of samples, create another array with all paired combinations without mirrored
        repeats. e.g. from ["a", "b", "c"] the pairs are [["a", "b"], ["a", "c"], ["b", "c"]]. If
        groups are specified, then a pair will only be created if both values belong to different
        groups.

        params:
            samples:       List or array of sample names / IDs to create pairs for.
            sample_groups: A dictionary where keys are group names and values are lists of samples
                           belonging to each group.
        """

        if isinstance(samples, np.ndarray):
            if samples.ndim > 1:
                samples = np.concatenate(samples)
        elif isinstance(samples, list):
            samples = np.array(samples)
        else:
            try:
                samples = np.array(list(samples))
            except:
                raise ValueError("samples must be given as a list or an array")

        # Create all paired combinations
        unfiltered_pairs = np.array(np.meshgrid(samples, samples)).T.reshape(-1, 2)
        unfiltered_pairs = unfiltered_pairs[unfiltered_pairs[:, 0] < unfiltered_pairs[:, 1]]

        if len(sample_groups) == 0:
            # No filtering required if groups not given
            sample_pairs = np.array(unfiltered_pairs)

        else:
            # Keep pairs of samples from different groups
            filtered_pairs = []
            group_per_sample = {}

            for group, values in sample_groups.items():
                for s in values:
                    group_per_sample[s] = group

            for pair in unfiltered_pairs:
                group_1 = group_per_sample[pair[0]]
                group_2 = group_per_sample[pair[1]]

                if group_1 != group_2:
                    filtered_pairs.append(pair)

            sample_pairs = np.array(filtered_pairs)

        return sample_pairs

    @staticmethod
    def naturalSort(values, return_idxs = False):
        """
        Sort strings with numbers inside,
        e.g. ["text_1", "text_100", "text_2"] to ["text_1", "text_2", "text_100"].

        params:
            values:      List or array of strings.
            return_idxs: Set as True to also return the indexes.

        returns:
            sorted_values: Array of sorted strings.
        """

        values = np.array(values)
        sorting_keys = []

        for val in values:
            sorting_keys.append([int(x) if x.isdigit() else x for x in re.split(r'(\d+)', val)])

        sorting_idxs = sorted(range(len(sorting_keys)), key = lambda i: sorting_keys[i])
        sorted_values = values[sorting_idxs]

        if return_idxs:
            return sorted_values, sorting_idxs
        else:
            return sorted_values

    @staticmethod
    def commaFormat(x, pos):
        """
        Format axis with commas
        """

        return f"{int(x):,}"

    @staticmethod
    def checkParallelErrors(parallel):
        """
        Check for unreported errors caused by multithreading or multiprocessing.

        params:
            parallel: List of threads / processes to check for errors.
        """

        # Detect any exceptions raised by threads / processes
        exceptions = [p.exception() for p in parallel]
        raised_exceptions = [e for e in exceptions if e is not None]

        if not raised_exceptions:
            return False

        n_failed = len(raised_exceptions)
        print(f"\nError {n_failed} process{'es' if n_failed != 1 else ''} failed:")

        # Count number of times each exception type occured
        exception_counts = {}

        for e in raised_exceptions:
            key = f"{e.__class__.__name__}: {e}"
            if key in exception_counts:
                exception_counts[key] += 1
            else:
                exception_counts[key] = 1

        for e, count in exception_counts.items():
            print(f"{count} process{'es' if count != 1 else ''} raised: {e}")

        if any(e.__class__.__name__ == "BrokenProcessPool" for e in raised_exceptions):
            print("'BrokenProcessPool' is sometimes caused by a lost connection or inadequate",
                  "resources. For example, requesting n_cores=10 when only 8 CPUs are avaliable to",
                  "the system, or running out of memory.\n")

        return True

    @staticmethod
    def openFiles(file_paths = np.array([]), directory = "", min_files = 1, verbose = 0):
        """
        Open all bigWig files in a directory.

        params:
            file_paths:     A list of paths to bigWig files of interest.
            directory:      The working directory containing the bigWig files of interest.
            min_files:      Throw an error if less files are found than this number.
            verbose:        Set as an integer > 0 to display progress messages.
        """

        files = []

        file_extensions = [".bw", ".bigWig"]

        if len(directory) != 0:
            # Find the files within the directory
            file_paths = np.array([])

            for extension in file_extensions:
                file_paths = np.concatenate((file_paths,
                                             glob.glob(os.path.join(directory, ("*" + extension)))))

            if len(file_paths) == 0:
                # Attempt to add working directory if cannot find files
                directory = os.path.join(os.getcwd(), directory)
                for extension in file_extensions:
                    file_paths = np.concatenate((file_paths,
                                                 glob.glob(os.path.join(directory, ("*" + extension)))))

            if len(file_paths) < max(min_files, 1):
                raise ValueError(f"{len(file_paths)} bigwig files found using extension"
                                 f"{'s ' if len(file_extensions) > 1 else ' '}"
                                 f"{', '.join(e for e in file_extensions)} "
                                 f'in directory "{directory}".\n'
                                 f"This is less than the minimum expected number of {min_files}.\n"
                                 f"You may alternatively set a list of files manually via file_paths.")

        elif len(file_paths) > 0:
            file_paths_filtered = np.array([])

            for extension in file_extensions:
                if isinstance(file_paths, str):
                    # If single file given as a string, check if it has the correct extension
                    if file_paths.endswith(extension):
                        file_paths_filtered = np.array([file_paths])

                else:
                    # If array of files given, keep only those with the correct extension
                    file_paths_filtered = np.concatenate((file_paths_filtered,
                                                          file_paths[np.char.endswith(file_paths,
                                                                                      extension)]))

            file_paths = file_paths_filtered

            if len(file_paths) < max(min_files, 1):
                raise ValueError(f"{len(file_paths)} bigWig files found in file_paths.\n"
                                 f"This is less than the minimum expected number of {min_files}.\n"
                                 f"Ensure this is set as a list of files with extension"
                                 f'{", ".join(e for e in file_extensions)}, '
                                 f"or alternatively set parameter directory as a directory containing "
                                 f"the files.")

        else:
            raise ValueError("Set parameter directory as a directory containing the files or "
                             "file_paths as a list of files to find.")

        if verbose > 0:
            print(f"Opening {len(file_paths)} bigWig files")

        for path in file_paths:
            if os.path.exists(path):
                try:
                    files.append(pyBigWig.open(path))
                except Exception as e:
                    print(e)
                    raise Exception(f'Could not open "{path}"')
            else:
                raise FileNotFoundError(f'Could not find "{path}"')

        return files, file_paths

    def orderChroms(self, chromosomes):
        return order_chroms(chromosomes)

    def calculateChromSizes(self, bigwigs, chromosomes, get_sample_chroms=False):
        return calculate_chrom_sizes(bigwigs, chromosomes, get_sample_chroms, self.verbose)

    def extractChunkSignal(self, bigwig_file, chromosome, start_idx, end_idx, pad_end = False,
                           dtype = np.float32, bw_idx = None, sample_name = "",
                           return_file = False, verbose = 0):
        """
        Read signal between given coordinates from bigWig.

        params:
            bigwig_file: File path to a bigWig to get signal from.
            chromosome:  Chromosome to read signal from.
            start_idx:   Start base-pair position (zero indexed).
            end_idx:     End base-pair position (zero indexed).
            pad_end:     Whether to add additonal zeros to end if reading full chromosome and
                         sample's chromosome size is smaller than for other samples.
            dtype:       Data type to store the signal as.
            bw_idx:      Sample ID optionally given for printing.
            sample_name: Sample name optionally given for printing.
            return file: Set as True to return the bigwig file alongside the signal.
            verbose:     Set as an integer > 0 to display progress messages.
        """

        if not os.path.exists(bigwig_file):
            raise ValueError(f'File "{bigwig_file}" does not exist')

        if sample_name:
            message_postfix = f" for {sample_name}"
        else:
            message_postfix = ""

        # Open the bigWig
        bigwig = pyBigWig.open(bigwig_file)
        bigwig_chroms = bigwig.chroms()

        # Check chromosomes are present
        if len(bigwig_chroms) == 0:
            raise ValueError(f"bigWig {chr(34)}{bigwig_file}{chr(34)} is empty as no chromosomes were found")

        if chromosome not in bigwig_chroms:
            raise ValueError(f"Chromosome {chromosome} was not found{message_postfix}")

        if (end_idx > 0) and (start_idx >= end_idx):
            if verbose > 0:
                print(f"End exceeded start{message_postfix} {chromosome}:{start_idx}-{end_idx}")
            return np.array([], dtype = dtype)

        elif start_idx >= self.chrom_sizes[chromosome]:
            if verbose > 0:
                print(f"Start exceeded chromosomes size of "
                      f"{self.chrom_sizes[chromosome]}{message_postfix} "
                      f"{chromosome}:{start_idx}-{end_idx}")
            return np.array([], dtype = dtype)

        bw_chrom_size = bigwig.chroms()[chromosome]
        array_end = end_idx

        if (end_idx < 0) or (end_idx > bw_chrom_size):
            # Cap size to fit chromosome
            end_idx = bw_chrom_size

            if pad_end and (chromosome in self.chrom_sizes):
                # Ensure array size is consistent across samples
                array_end = self.chrom_sizes[chromosome]
            else:
                array_end = end_idx

        if start_idx >= array_end:
            if verbose > 0:
                print(f"End exceeded start{message_postfix} {chromosome}:{start_idx}-{end_idx}")
            return np.array([], dtype = dtype)

        if verbose > 0:
            message = f"Reading {chromosome}:{start_idx}-{end_idx}{message_postfix}"

            if bw_idx is not None:
                message += f" ({bw_idx + 1}/{len(self.sample_names)})"

            print(message)

        # Create placeholder array of zeros
        chunk_signal = np.zeros(array_end - start_idx, dtype = dtype)
        # Extract signal directly as float32 array (37× less memory than list→np.array path)
        read_signal = bigwig.values(chromosome, start_idx, end_idx, numpy=True).astype(dtype)

        if len(read_signal) == 0:
            raise ValueError(f"Signal for {chromosome}:{start_idx}-{end_idx} is missing in bigWig "
                             f"{chr(34)}{bigwig_file}{chr(34)}")

        chunk_signal[:(end_idx - start_idx)] = read_signal
        del read_signal

        # Ensure zeros are +0 not -0
        chunk_signal[(chunk_signal == 0) & np.signbit(chunk_signal)] = 0
        # Replace any nan values with zero
        chunk_signal[np.isnan(chunk_signal)] = 0

        if return_file:
            # Return file as well as signal as identifier for multiprocessing
            return bigwig_file, chunk_signal
        else:
            return chunk_signal

