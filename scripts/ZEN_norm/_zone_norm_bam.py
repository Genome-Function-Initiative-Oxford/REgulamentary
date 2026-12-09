"""
BAM -> bigWig conversion via deepTools bamCoverage.
"""
import numpy as np
import pyBigWig
import os
import subprocess
import shutil
from concurrent.futures import ProcessPoolExecutor
from ._bam_tools import count_bam_reads, wig_to_bigwig

class ZoneNormBamMixin:
    __slots__ = ()
    def countBamReads(bam_file, subprocess_cores=1, chromosome="", unique_reads=True,
                      filter_strand=""):
        return count_bam_reads(bam_file, subprocess_cores, chromosome, unique_reads, filter_strand)

    def runBamCoverage(self, bam_file, bigwig_file, subprocess_cores, extend_reads, norm_method,
                       scale_factor = 1, effective_genome_size = 0, filter_strand = "",
                       spikein_prefix = "", bin_width = 1, sample_name = None,
                       subprocess_verbose = None):
        """
        Create a bigWig from a BAM using deepTools bamCoverage.

        params:
            bam_file:              BAM file to process.
            bigwig_file:           Name of output file.
            subprocess_cores:      Number of cores to use for multiprocessing.
            extend_reads:          Set as False to disable read extension.
            norm_method:           Set as either "No Normalisation" or a supported deepTools
                                   normalisation method.
            scale_factor:          Value to scale reads by.
            effective_genome_size: Size of mapped genome (required if using RPGC normalisation).
            filter_strand:         Leave empty to disable strand filtering, or set as "forward"
                                   or "reverse".
                                   Filtering by reverse signal will create negative signal (if
                                   scale_factor is not set).
            spikein_prefix:        If excluding spike-in chromosomes from normalisation, set as a
                                   prefix of spike-in chromosome names.
            bin_width:             Bin size, i.e. the base pair resolution of the coverage track.
            sample_name:           Sample name can be provided for printing progress message.
            subprocess_verbose:    Verbose of stdout when running subprocess.
        """

        # Set the bamCoverage command
        command = ["bamCoverage", "-b", str(bam_file), "-o", str(bigwig_file), "-bs", str(bin_width),
                   "--numberOfProcessors", str(subprocess_cores)]

        # Add additional parameters
        if extend_reads:
            command.append("--extendReads")

        if norm_method not in ["Scalar", "RRPM", "No Normalisation"]:
            if norm_method in self.deeptools_norm_methods:
                command.extend(["--normalizeUsing", str(norm_method)])

                if spikein_prefix:
                    bam_chroms = self.findBamChroms(bam_file)

                    if len(bam_chroms) == 0:
                        raise ValueError(f"BAM {bam_file} has no chromosomes in the header")

                    spikein_chroms = []

                    for chrom in bam_chroms:
                        if chrom.startswith(spikein_prefix):
                            spikein_chroms.append(chrom)

                    if len(spikein_chroms) > 0:
                        # Prevent chromosomes from the spike-in organism influencing normalisation
                        command.extend(["--ignoreForNormalization", ' '.join(spikein_chroms)])
                    else:
                        raise ValueError(f"No spike-in chromosomes found with prefix {spikein_prefix}")

            else:
                raise ValueError(f"Unknown normalisation method {norm_method}")

        if effective_genome_size > 0:
            command.extend(["--effectiveGenomeSize", str(effective_genome_size)])

        if filter_strand:
            command.extend(["--filterRNAstrand", str(filter_strand)])

            if filter_strand == "reverse":
                # Create negative signal for reverse stand
                if scale_factor > 0:
                    scale_factor *= -1

        if scale_factor != 1:
            command.extend(["--scaleFactor", str(scale_factor)])

        if self.verbose > 0:
            message = f"Creating {filter_strand}{' strand ' if filter_strand else ''}"
            message += "bigWig with deepTools"

            if scale_factor != 1:
                message += f" with scale factor {scale_factor}"

            if sample_name is not None:
                message += f" for {sample_name}"

            print(message)

        # Run bamCoverage
        subprocess.run(command, stdout = subprocess_verbose)

    def bamToBigWig(self, bam_paths = [], bin_width = 1, norm_method = "", subprocess_cores = 6,
                    effective_genome_size = None, extend_reads = None, filter_strand = False,
                    exclude_spikein = False, replace_existing = False):
        """
        Run deepTools to create bigWigs from one or more BAM files.

        params:
            bam_paths:             List of BAM file paths to create bigWigs for
            bin_width:             Bin size, i.e. the base pair resolution of the coverage track.
            norm_method:           Set as either "No Normalisation" or a supported deepTools
                                   normalisation method.
            subprocess_cores:      Number of cores to use per bigWig.
            effective_genome_size: Size of mapped genome (required if using RPGC normalisation).
            extend_reads:          Set as False to disable read extension.
            filter_strand:         Set as False to disable strand filtering, True to use both
                                   strands, or "forward" or "reverse" for a specific strand.
            exclude_spikein:       Set as True to disable spike-in chromosomes during normalisation
                                   with a deepTools method.
            replace_existing:      Whether to overwrite previously created files.
        """

        if len(norm_method) == 0:
            norm_method = self.norm_method

            if norm_method not in self.bam_norm_methods:
                # Normalisation will be applied later
                norm_method = "No Normalisation"

        elif norm_method not in self.bam_norm_methods:
            raise ValueError(f"{self.norm_method} is not supported for deepTools bamCoverage")

        if norm_method in ["Scalar", "RRPM"]:
            # Set sample specific scaling factors to multiple signal by
            set_scalars = True
        else:
            scale_factor = 1
            set_scalars = False

        if norm_method != "No Normalisation":
            if norm_method == "Scalar":
                # Allow a custom normalisation name to be used when saving bigWig
                norm_name = self.scalar_name
            else:
                norm_name = norm_method

            output_prefix = f"_{norm_name}"
            output_directory = os.path.join(self.output_directories["bigwig"], norm_name)

        else:
            output_prefix = ""
            output_directory = os.path.join(self.output_directories["bigwig"], "No_Normalisation")

        os.makedirs(output_directory, exist_ok = True)

        if effective_genome_size is None:
            if self.genome_size is not None:
                effective_genome_size = self.genome_size
            else:
                effective_genome_size = 0

        if filter_strand:
            filter_strand_dict = {"forward": "Pos",
                                  "reverse": "Neg"}
            if filter_strand in filter_strand_dict.keys():
                # Subset dictionary for specific strand
                filter_strand_dict = {filter_strand: filter_strand_dict[filter_strand]}
            elif filter_strand == True:
                pass
            else:
                raise ValueError(f'Unknown value "{filter_strand}" for filter_strand')
        else:
            filter_strand_dict = {}
            strand = ""

        if exclude_spikein:
            spikein_prefix = self.spikein_prefix
        else:
            spikein_prefix = ""

        if spikein_prefix:
            if norm_method not in ["Scalar", "RRPM", "No Normalisation"]:
                if norm_method in self.deeptools_norm_methods:
                    if shutil.which("samtools") is None:
                        raise ImportError("samtools is required to use spike-in and needs to be installed")

        if self.verbose > 0:
            subprocess_verbose = None
        else:
            # Disable any printing
            subprocess_verbose = subprocess.DEVNULL

        if len(bam_paths) == 0:
            set_attributes = True
            bam_paths = self.bam_paths
            bigwig_paths = []
            update_sample_names = []
        else:
            # Cannot update attributes if custom list was given as it may not map to samples
            set_attributes = False

        # Cap cores to not exceed total avaliable
        subprocess_cores = min(int(subprocess_cores), self.n_cores)

        # Record file names of BAMs to process and bigWigs to create
        process_bam_files = {}
        process_bigwig_files = {}
        create_n_bigwigs = 0

        check_scaling_factors = False
        scaling_factors = self.scaling_factors

        if set_scalars:
            if isinstance(scaling_factors, float):
                # Use constant value
                scale_factor = scaling_factors

            elif isinstance(scaling_factors, dict):
                # Use sample-specific scaling factors
                check_scaling_factors = True

        for bam_file in bam_paths:
            # Use BAM file path to set bigWig file names
            sample_name = bam_file.split(os.sep)[-1].replace(".bam", "")

            if check_scaling_factors:
                # Check scaling factors dictionary
                if sample_name not in scaling_factors:
                    raise ValueError(f"Normalisation was set as scalar, but scaling factor "
                                     f"for sample {sample_name} was not set.")

            if len(filter_strand_dict) > 0:
                bigwig_files = []
                for strand in filter_strand_dict:
                    # Set to create strand specific bigWigs
                    bigwig_files.append(os.path.join(output_directory,
                                                     f"{sample_name}_{filter_strand_dict[strand]}{output_prefix}.bw"))
            else:
                # Single bigWig
                bigwig_files = [os.path.join(output_directory, f"{sample_name}{output_prefix}.bw")]

            if set_attributes:
                bigwig_paths.extend(bigwig_files)
                update_sample_names.append(sample_name)

            if (not replace_existing) and (np.all([os.path.exists(f) for f in bigwig_files])):
                try:
                    for f in bigwig_files:
                        # Check if the bigWig can be opened without error
                        with pyBigWig.open(f):
                            pass
                    # Skip creating a bigWig that already exists
                    continue

                except (OSError, RuntimeError):
                    # Allow the bigWig(s) to be recreated if an error occured
                    pass

            # Record files to process
            process_bam_files[sample_name] = bam_file
            process_bigwig_files[sample_name] = bigwig_files
            create_n_bigwigs += len(bigwig_files)

        if create_n_bigwigs:
            if self.n_cores > 1:
                # Check if underutilising cores
                if create_n_bigwigs * subprocess_cores < self.n_cores:
                    # Increate cores per process
                    subprocess_cores = self.n_cores // create_n_bigwigs

                executor = ProcessPoolExecutor(self.n_cores // subprocess_cores)
                processes = []

            for sample_name, bigwig_files in process_bigwig_files.items():
                bam_file = process_bam_files[sample_name]

                if set_scalars:
                    # Get sample-specific scaling factor
                    scale_factor = scaling_factors[sample_name]

                for i, bigwig_file in enumerate(bigwig_files):
                    if len(filter_strand_dict) > 0:
                        # Get forward or reverse strand
                        strand = list(filter_strand_dict.keys())[i]

                    if self.n_cores > 1:
                        processes.append(executor.submit(self.runBamCoverage,
                                                         bam_file = bam_file,
                                                         bigwig_file = bigwig_file,
                                                         bin_width = bin_width,
                                                         subprocess_cores = subprocess_cores,
                                                         extend_reads = extend_reads,
                                                         filter_strand = strand,
                                                         spikein_prefix = spikein_prefix,
                                                         norm_method = norm_method,
                                                         scale_factor = scale_factor,
                                                         effective_genome_size = effective_genome_size,
                                                         sample_name = sample_name,
                                                         subprocess_verbose = subprocess_verbose))

                    else:
                        self.runBamCoverage(bam_file = bam_file,
                                            bigwig_file = bigwig_file,
                                            bin_width = bin_width,
                                            subprocess_cores = subprocess_cores,
                                            extend_reads = extend_reads,
                                            filter_strand = strand,
                                            spikein_prefix = spikein_prefix,
                                            norm_method = norm_method,
                                            scale_factor = scale_factor,
                                            effective_genome_size = effective_genome_size,
                                            sample_name = sample_name,
                                            subprocess_verbose = subprocess_verbose)

            if self.n_cores > 1:
                if self.checkParallelErrors(processes):
                    raise RuntimeError("bamToBigwig failed to complete. To debug, see trace above.")

        if set_attributes:
            self.bigwig_paths = np.array(bigwig_paths)

            if filter_strand:
                # Update sample names if split into positive and negative strands
                for sample_name in update_sample_names:
                    if sample_name in self.sample_names:
                        # Remove original name from sample names
                        custom_sample_name = self.sample_names[sample_name]
                        del self.sample_names[sample_name]
                    else:
                        custom_sample_name = sample_name

                    # Add positive and negative varients
                    if (filter_strand == "forward") or (filter_strand == True):
                        self.sample_names[f"{sample_name}_Pos"] = f"{custom_sample_name}_Pos"
                    if (filter_strand == "reverse") or (filter_strand == True):
                        self.sample_names[f"{sample_name}_Neg"] = f"{custom_sample_name}_Neg"

                self.file_sample_names = [s.replace("_", "-").replace(".", "-") for
                                          s in self.sample_names.keys()]
                # Update IDs
                self.sample_ids = np.arange(len(self.sample_names), dtype = np.uint16)

    @staticmethod
    def wigToBigWig(wig_file, chrom_sizes_file, subprocess_verbose=None):
        wig_to_bigwig(wig_file, chrom_sizes_file, subprocess_verbose)
