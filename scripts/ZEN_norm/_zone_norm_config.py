"""
Configuration, setters, kernel factory methods, __init__ and __str__ for ZoneNorm.
"""
import numpy as np
import os
import shutil


class ZoneNormConfigMixin:
    __slots__ = ()
    def __init__(self, bam_paths = [], bigwig_paths = [], chromosomes = [], chrom_sizes_file = None,
                 interleave_sizes = True, sample_names = [], blacklist = "", mask_blacklisted = True,
                 norm_method = "ZEN", genome_size = None, extend_reads = False, filter_strand = False,
                 spikein_prefix = "", exclude_zero = True, zone_remove_percent = 10, zen_from_zones = True,
                 zen_padded_zones = True, zen_sample_zones = True, scaling_factors = {},
                 scalar_name = "Scalar", norm_power = None, deletion_size = 500, downsample_size = 300,
                 downsample_seed = 0, kernel = [], test_distributions = ["laplace"], log_transform = True,
                 zone_distribution = "laplace", zone_param_type = "median_fit",
                 zone_probability = 0.995, pad_bin_size = 1000, extend_n_bins = 1, merge_depth = 5,
                 min_region_bps = 35, quality_filter = True, min_different_bps = 5,
                 n_cores = 1, analysis_name = "Analysis", verbose = 1):
        """
        Class for predicting zones of signal and normalise bigWigs or BAMs.

        params:
            bam_paths:           List of paths of BAM files of interest. This takes priority over
                                 bigwig_paths.
            bigwig_paths:        List of paths of bigWig and/or wig files of interest.
            chromosomes:         List of chromosomes to run analysis on.
            chrom_sizes_file:    Path to file of tab separated chromosomes and sizes for creating
                                 bigBed or converting wig to bigWig.
            interleave_sizes:    If True and using multiple cores, then process larger chromosomes
                                 alongside smaller ones to reduce memory usage. Otherwise process
                                 chromosomes from largest to smallest.
            sample_names:        Optionally set as a list of custom names corresponding to each file.
                                 e.g. 'cntrl_s1.bw' and 'flt3_inhibitor_s1.bw' could be set as
                                 ["Control Sample", "Treated Sample"].
                                 This will be converted to a dictionary mapping original file names
                                 to the provided custom names.
                                 e.g. accessing sample_names would return
                                 {"cntrl_s1": "Control Sample", "flt3_inhibitor_s1": "Treated Sample"}.
            blacklist:           File path to blacklist file with chromosome coordinates to exclude.
            mask_blacklisted:    Whether to mask blacklisted regions with zeros when saving normalised
                                 signal to bigWig.
            norm_method:         Signal Normalisation method to apply, i.e. "ZEN", "Scalar", "Power",
                                 "Log", "No normalisation" (bigWig/BAM) or "RPKM", "CPM", "BPM", "RPGC",
                                 "RRPM" (BAM).
            genome_size:         Required if using "RPGC" BAM normalisation. Can be set as either an
                                 integer, or "hg19", "grch37", "hg38", "grch38", "t2t", "chm13cat_v2",
                                 "mm9", "grcm37", "mm10", "grcm38", "mm39", "grcm39", "dm3", "dm6",
                                 "danrer10":, "grcz10", "danrer11", "grcz11", "wbcel235", "tair10" or
                                 "sacCer3".
            extend_reads:        Whether to enable read extension when creating bigWigs from BAMs with
                                 deepTools.
            filter_strand:       Specifies whether to separated reads by strand when creating bigWigs
                                 from BAMs with deepTools. Setting as True will create a forward and
                                 reverse strand bigWig per BAM (e.g. for nascent transcription).
                                 Leaving as False will disable strand filtering. Setting this as
                                 "forward" or "reverse" will extract the specified strand per BAM.
            spikein_prefix:      If spike-in was used in the experiment and BAMs mapped to a combined
                                 genome are given, this parameter can be set as the chromosome name
                                 prefix to separate the chromosomes by organism. For example, with a
                                 combined human ("chr1", "chr2", ...) and yeast genome
                                 ("sacCer3_chrI", "sacCer3_chrII", ...,), yeast chromosomes are
                                 identifiable by their prefix "sacCer3". This ensures spike-in
                                 reads are used for RRPM normalisation, or excluded from RPKM, CPM, BPM,
                                 RPGC.
            exclude_zero:        Whether to ignore zeros when calculating statistics within signal
                                 zones.
            zone_remove_percent: Set as a value greater than zero to ignore an upper and lower
                                 percentile when calculating statistics of signal in zones.
                                 e.g. zone_remove_percent = 100 for a signal of 1,000,000 and
                                 norm_method = "ZEN" allows the 100th upper and lower percentile to be
                                 removed when calculating mean and standard deviation. This prevents
                                 extreme values, such as those caused by technical artifacts in
                                 ATAC/ChIP-seq, from biasing the normalisation.
            zen_from_zones:      If running ZEN normalisation, set this as True to calculate statistics
                                 for rescaling signal from signal within zones, or False to use all
                                 signal.
            zen_padded_zones:    If running ZEN normalisation from zones, set as True to use statistics
                                 from padded zones, or False to use statistics from unpadded zones.
            zen_sample_zones:    If running ZEN normalisation from zones, set as True to use statistics
                                 from sample-specific zones, or False to use statistics from zones
                                 merged across all samples.
            scaling_factors:     If norm_method is set as "Scalar", set this as a number to multiple all
                                 samples signal by, or a dictionary mapping sample names to numbers.
            scalar_name:         Can be used to set a custom name for scalar normalisation, e.g. "TMM"
                                 if TMM scaling factors are given.
            norm_power:          If norm_method is set as "Power", set this as a number to raise
                                 signal to the power of.
            deletion_size:       Threshold number of consecutive zeros in the signal for a region to be
                                 considered a potential deletion.
            downsample_size:     Number of positions of signal to select when fitting distributions.
            downsample_seed:     Integer seed for random sampling of signal when fitting distributions.
            kernel:              Smoothing kernel applied to predict signal scores. Custom kernel can
                                 be given as an array.
            test_distributions:  List of distributions to test for signal zone prediction.
                                 Supported distributions include: "norm", "laplace", "logistic",
                                 "cauchy", "gumbel_l", "gumbel_r".
            log_transform:       Whether to apply logarithm before transforming the smoothed signal
                                 during distribution testing.
            zone_distribution:   The distribution to fit for signal zone prediction. Can be set as
                                 either a distribution name, or as "infer" to automatically set the
                                 best tested distribution.
            zone_param_type:     The distribution parameter type to fit for signal zone distribution.
                                 Can be set as either "mean_fit", "median_fit", "scipy_fit" or "infer"
                                 to automatically set the best tested parameter type.
            zone_probability:    Probabilty threshold (between 0 to 1) from which the signal cut off
                                 is dervied from the distribution fitted for signal zone prediction.
            pad_bin_size:        Number of base pairs to use as a bin size when creating padded zones.
            extend_n_bins:       An integer that that determines the amount of padding to add to
                                 predicted padded zones. E.g. if pad_bin_size = 1,000 and
                                 extend_n_bins = 2, an unpadded zone coordinate of [5,678, 6,789] is
                                 first rounded to [5,000, 7,000], then extended either side by
                                 (2 * 1,000) as [3,000, 9,000].
            merge_depth:         Minimum distance between two zones for them to be combined into one.
            min_region_bps:      Minimum size of an unpadded zone, i.e. the lowest number of base pairs
                                 that must consecutively exceed the zone threshold. Padded zones are
                                 likely to be larger than this if rounding coordinates to the nearest
                                 bins and adding one or more bins worth of padding.
            quality_filter:      Set as True to filter out regions of signal within zones with
                                 insufficient signal.
            min_different_bps:   If using the quality filter, set the minimum number of different
                                 base pairs that need to be found consecutively for a signal to be
                                 considered good quality.
            n_cores:             The number of cores / CPUs to use if using multiprocessing.
            analysis_name:       Custom name of folder to save results to. By default this will be
                                 set to "Analysis".
            verbose:             Set as an integer greater than 0 to display progress messages.
        """

        # Initialise the parent class
        super().__init__(bam_paths = bam_paths,
                         bigwig_paths = bigwig_paths,
                         allow_bams = True, # Allow bigWig, wig or BAM files to be input
                         sample_names = sample_names,
                         blacklist = blacklist,
                         n_cores = n_cores,
                         analysis_name = analysis_name,
                         verbose = verbose)

        # Set output folders
        temp_dir = self.output_directories["temp"]
        results_dir = self.output_directories["results"]

        self.output_directories = {"temp": temp_dir,
                                   "results": results_dir,
                                   "signal_zones": os.path.join(temp_dir, "Signal_Zones"),
                                   "norm_signal": os.path.join(temp_dir, "Normalised_Signals"),
                                   "smooth_signal": os.path.join(temp_dir, "Smooth_Signal"),
                                   "missing_signal": os.path.join(temp_dir, "Missing_Signal"),
                                   "signal_stats": os.path.join(temp_dir, "Signal_Stats"),
                                   "dist_stats": os.path.join(temp_dir, "Distribution_Stats"),
                                   "binned_stats": os.path.join(temp_dir, "Binned_Stats"),
                                   "bigwig": os.path.join(results_dir, "BigWigs"),
                                   "bed": os.path.join(results_dir, "BED"),
                                   "bigbed": os.path.join(results_dir, "BigBED"),
                                   "output_stats": os.path.join(results_dir, "Stats"),
                                   "merged_bigwig": os.path.join(results_dir, "BigWigs", "Merged"),
                                   "binned_bigwig": os.path.join(results_dir, "BigWigs", "Binned"),
                                   "smooth_bigwig": os.path.join(results_dir, "BigWigs", "Smooth"),
                                   "missing_csv": os.path.join(results_dir, "Missing_Signal"),
                                   "plots": os.path.join(results_dir, "Plots")}

        self.setInterleaveSizes(interleave_sizes)
        self.setMaskBlacklisted(mask_blacklisted)
        self.setGenomeSize(genome_size)
        self.setExtendReads(extend_reads)
        self.setFilterStrand(filter_strand)
        self.setSpikeInPrefix(spikein_prefix)
        self.setNormMethod(norm_method, norm_power, scaling_factors, scalar_name, zen_from_zones,
                           zen_padded_zones, zen_sample_zones)
        self.setExcludeZero(exclude_zero)
        self.setZoneRemovePercent(zone_remove_percent)
        self.setDeletionSize(deletion_size)
        self.setKernel(kernel)

        # Set distributions based on parameter
        self.setTestDistributions(test_distributions)
        self.setLogTransform(log_transform)
        self.setDownsampleSize(downsample_size)
        self.setDownsampleSeed(downsample_seed)
        self.setZoneDistribution(zone_distribution)
        self.setZoneParamType(zone_param_type)

        # Best distribution and parameter type to be inferred
        self.best_zone_distribution = None

        self.setZoneProbability(zone_probability)
        self.setPadBinSize(pad_bin_size)
        self.setExtendNBins(extend_n_bins)
        self.setMergeDepth(merge_depth)
        self.setMinRegionBPs(min_region_bps, min_different_bps)
        self.setQualityFilter(quality_filter)

        # Check whether any BAM files were given that need converting to bigWig
        if len(self.bam_paths) > 0:
            self.bamToBigWig(extend_reads = self.extend_reads, filter_strand = self.filter_strand)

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

        kernel_size = len(self.kernel)
        if np.all(self.kernel == self.createTriangleKernel(size = kernel_size)):
            kernel_msg = f"Triangle kernel of size {kernel_size}"
        else:
            kernel_msg = f"Custom kernel of size {kernel_size}"

        if self.blacklist is None:
            blacklist_msg = "Not set"
        else:
            blacklist_msg = self.blacklist

        if self.filter_strand:
            if self.filter_strand == True:
                filter_msg = "Set to convert BAMs into forward and reverse strand bigWigs"
            else:
                filter_msg = f"Set to convert BAMs into {self.filter_strand} strand bigWigs"
        else:
            filter_msg = "No strand filtering when converting BAMs to bigWigs"

        if self.spikein_prefix:
            spikein_msg = f"Spike-in chromosome prefix set as {self.spikein_prefix}"
        else:
            spikein_msg = "No spike-in"

        dist_msg = f"{self.zone_distribution.title()} with {self.zone_param_type.replace('_', ' ')} "
        dist_msg += "parameter type"

        if self.verbose >= 0:
            verbose_msg = "(silent)"
        elif self.verbose == 1:
            verbose_msg = "(active)"
        else:
            verbose_msg = "(debugging mode)"

        message = (f'{self.__class__.__name__} object for "{self.analysis_name}"\n'
                   f"   * Output directory: {self.getOutputDirectory()}\n"
                   f"   * {chrom_msg}\n"
                   f"   * Number of samples: {len(self.sample_ids)}\n"
                   f"   * Sample names: {', '.join(self.sample_names.values())}\n"
                   f"   * Blacklist: {blacklist_msg}\n"
                   f"   * Strand filtering: {filter_msg}\n"
                   f"   * Spike-in: {spikein_msg}\n"
                   f"   * Kernel: {kernel_msg}\n"
                   f"   * Test distributions: {', '.join(self.test_distributions).title().replace('_', ' ')}\n"
                   f"   * Set distribution: {dist_msg}\n"
                   f"   * Zone probabilty: {self.zone_probability}\n"
                   f"   * Resources: {self.n_cores} cores\n"
                   f"   * Verbose: {self.verbose} {verbose_msg}")

        return message
    def setInterleaveSizes(self, interleave_sizes):
        try:
            self.interleave_sizes = bool(interleave_sizes)
        except:
            raise ValueError("interleave_sizes must be set as either True or False")

    def setMaskBlacklisted(self, mask_blacklisted):
        try:
            self.mask_blacklisted = bool(mask_blacklisted)
        except:
            raise ValueError("mask_blacklisted must be set as either True or False")

    def setGenomeSize(self, genome_size):
        if genome_size is not None:
            if isinstance(genome_size, str):
                genome_size = genome_size.lower()

                genome_size_map = {"hg19": 2864785220,
                                   "grch37": 2864785220,
                                   "hg38": 2913022398,
                                   "grch38": 2913022398,
                                   "t2t": 3117292070,
                                   "chm13cat_v2": 3117292070,
                                   "mm9": 2620345972,
                                   "grcm37": 2620345972,
                                   "mm10": 2652783500,
                                   "grcm38": 2652783500,
                                   "mm39": 2654621783,
                                   "grcm39": 2654621783,
                                   "dm3": 162367812,
                                   "dm6": 142573017,
                                   "danrer10": 1369631918,
                                   "grcz10": 1369631918,
                                   "danrer11": 1368780147,
                                   "grcz11": 1368780147,
                                   "wbcel235": 100286401,
                                   "tair10": 119482012,
                                   "sacCer3": 12157105}

                if genome_size in genome_size_map:
                    self.genome_size = genome_size_map[genome_size]
            else:
                try:
                    self.genome_size = max(0, int(genome_size))
                except:
                    raise ValueError("genome_size must be set as a either a supported genome name "
                                     "or specified directly as a positive integer."
                                     "\nSupported organisms include: human (hg19/hg38), mouse "
                                     "(mm9/mm10/mm39), drosophila (dm3/dm6), "
                                     "zebrafish (danrer10/danrer11), c. elegans (wbcel235) "
                                     "and a. thaliana (tair10)")
        else:
            self.genome_size = None

    def setSpikeInPrefix(self, spikein_prefix):
        """
        Check the spike-in prefix is valid for identifying chromosomes.

        params:
            spikein_prefix: Chromosome name prefix of spike-in.
        """

        if not isinstance(spikein_prefix, str) or not spikein_prefix:
            self.spikein_prefix = None
            self.spikein_reads = {}
            return None

        if shutil.which("samtools") is None:
            raise ImportError("samtools is required to use spike-in and needs to be installed")

        if len(self.bam_paths) == 0:
            raise ValueError("BAMs must be given if using spike-in")

        spikein_chroms = {}
        missing_chroms = []
        missing_spikein = []

        for sample_id, bam_file in zip(self.sample_ids, self.bam_paths):
            # Find all chromosomes within the BAM
            bam_chroms = self.findBamChroms(bam_file)

            if len(bam_chroms) == 0:
                missing_chroms.append(bam_file)
                continue

            # Find spike-in chromosomes
            bam_spikein_chroms = []

            for chrom in bam_chroms:
                if chrom.startswith(spikein_prefix):
                    bam_spikein_chroms.append(chrom)

            if len(bam_spikein_chroms) == 0:
                missing_spikein.append(bam_file)
            else:
                spikein_chroms[sample_id] = bam_spikein_chroms

        # Validate that each BAM has spike-in chromosomes
        n_missing_chroms = len(missing_chroms)
        n_missing_spikein = len(missing_spikein)

        error_message = ""

        if n_missing_chroms > 0:
            if n_missing_chroms == 1:
                error_message = f"1 BAM has no chromosomes in the header:\n{missing_chroms[0]}"
            else:
                error_message = f"{n_missing_chroms} BAMs have no chromosomes in their headers:\n"
                error_message += ",\n".join(missing_chroms)

        if n_missing_spikein > 0:
            if error_message:
                error_message += "\n"

            if n_missing_spikein == 1:
                error_message += "1 BAM is missing spike-in chromosomes with prefix\n"
                error_message += f"{spikein_prefix}: {missing_spikein[0]}"
            else:
                error_message += f"{n_missing_spikein} BAMs are missing spike-in chromosomes "
                error_message += f"with prefix {chr(34)}{spikein_prefix}{chr(34)}:\n"
                error_message += ",\n".join(missing_spikein)

        if error_message:
            raise ValueError(error_message)

        if self.verbose > 0:
            print("Counting spike-in BAM reads")

        # Get set of chromosomes from the spike-in organism
        all_spikein_chroms = np.unique([chrom for chroms in spikein_chroms.values() for chrom in chroms])
        # Count reads per spike-in chromosome for each sample
        n_samples = len(self.sample_ids)
        spikein_reads = {chrom: np.zeros(n_samples, dtype = np.uint32) for chrom in all_spikein_chroms}

        for sample_id, bam_file in zip(self.sample_ids, self.bam_paths):
            for chrom in spikein_chroms[sample_id]:
                chrom_reads = self.countBamReads(bam_file = bam_file,
                                                 subprocess_cores = self.n_cores,
                                                 chromosome = chrom,
                                                 unique_reads = False,
                                                 filter_strand = self.filter_strand)
                spikein_reads[chrom][sample_id] = chrom_reads

        self.spikein_prefix = spikein_prefix
        self.spikein_reads = spikein_reads

    def setNormMethod(self, norm_method, norm_power = None, scaling_factors = {},
                      scalar_name = "Scalar", zen_from_zones = True, zen_padded_zones = True,
                      zen_sample_zones = True):
        """
        Set the normalisation method to apply and its parameters.

        params:
            norm_method:      Signal Normalisation method to apply, i.e. "ZEN", "Scalar", "Power",
                              "Log", "No normalisation" (bigWig/BAM) or "RPKM", "CPM", "BPM", "RPGC"
                              (BAM).
            norm_power:       If norm_method is set as "Power", set this as a number to raise
                              signal to the power of.
            scaling_factors:  If norm_method is set as "Scalar", set this as a number to multiple all
                              samples signal by, or a dictionary mapping sample names to numbers.
            scalar_name:      Can be used to set a custom name for scalar normalisation, e.g. "TMM"
                              if TMM scaling factors are given.
            zen_from_zones:   If running ZEN normalisation, set this as True to calculate statistics
                              for rescaling signal from signal within zones, or False to use all
                              signal.
            zen_padded_zones: If running ZEN normalisation from zones, set as True to use statistics
                              from padded zones, or False to use statistics from unpadded zones.
            zen_sample_zones: If running ZEN normalisation from zones, set as True to use statistics
                              from sample-specific zones, or False to use statistics from zones
                              merged across all samples.
        """

        # Scaling factors not yet set
        self.scaling_factors = {}
        # Set defaults for ZEN
        self.zen_from_zones = True
        self.zen_padded_zones = True
        self.zen_sample_zones = True

        # Set type of statistics to use for ZEN normalisation
        if not bool(zen_from_zones):
            self.zen_from_zones = False
        if not bool(zen_padded_zones):
            self.zen_padded_zones = False
        if not bool(zen_sample_zones):
            self.zen_sample_zones = False

        if isinstance(scalar_name, str):
            if scalar_name:
                # Set custom name for scalar normalisation
                self.scalar_name = scalar_name

        if (norm_method is None) or (norm_method == "") or (norm_method.lower()[:2] == "no"):
            self.norm_method = "No normalisation"
        else:
            # Remove special characters and convert to uppercase
            self.norm_method = "".join(filter(str.isalnum, norm_method)).upper()

            if self.norm_method == "RPGC":
                if self.genome_size is None:
                    raise ValueError("genome_size must be set to use RPGC normalisation with "
                                     "deepTools bamCoverage")

            if self.norm_method == "RRPM" or self.norm_method.startswith("SPIKE"):
                if self.spikein_prefix is None:
                    raise ValueError("spikein_prefix must be set to use RRPM spike-in normalisation")

                self.norm_method = "RRPM"

                # Count total read counts across spike-in chromosomes per sample
                total_spikein_reads = self.getTotalSpikeInReads()
                # Divide reads by 1 million
                rrpm_spikein_reads = 1000000 / total_spikein_reads

                # Set scaling factors as spike-in reference-adjusted reads per million (RRPM) read counts
                self.scaling_factors = dict(zip(self.getSampleNames(return_custom = False),
                                                rrpm_spikein_reads))

            if self.norm_method.startswith("SCAL"):
                self.norm_method = "Scalar"

                if isinstance(scaling_factors, dict):
                    self.scaling_factors = scaling_factors

                else:
                    try:
                        scaling_factors = float(scaling_factors)
                        self.scaling_factors = scaling_factors
                    except:
                        raise ValueError("To linearly transform signal by a scalar, scaling_factors "
                                         "must be set as either a number or a dictionary mapping sample "
                                         "names to scaling factors. "
                                         "e.g. to multiple all sample signal by 2, set scaling_factors = 2. "
                                         "For sample-specific scaling, e.g. scale one sample by 2.1 and "
                                         "another by 3.5, set scaling_factors = "
                                         "{{'sample_1': 2.1, 'sample_2': 3.5}}.")

            if self.norm_method.startswith("SQUARE"):
                self.norm_method = "Power"
                self.norm_power = 2

            elif self.norm_method.startswith("CUBE"):
                self.norm_method = "Power"
                self.norm_power = 3

            elif self.norm_method == "POWER":
                try:
                    self.norm_power = float(norm_power)
                except:
                    raise ValueError("To transform signal by a power, norm_power must be specified. "
                                     "e.g. to square signal, set norm_power = 2.")

                self.norm_method = "Power"

            elif self.norm_method == "LOG" or self.norm_method == "LOGARITHM":
                self.norm_method = "Log"

            if len(self.bam_paths) == 0:
                if (self.norm_method in self.bam_norm_methods) and (self.norm_method not in self.bigwig_norm_methods):
                    raise ValueError(f"{self.norm_method} is only supported for BAM files")

        if self.norm_method not in self.supported_norm_methods:
            raise ValueError(f'Normalisation method "{norm_method}" not supported.\n'
                             f"Set norm_method as one of the following: "
                             f'{", ".join(self.supported_norm_methods)}'
                             f", or leave as None to disable this step.")

    def setExtendReads(self, extend_reads):
        extend_reads = str(extend_reads).strip().lower()

        if extend_reads in ["false", "none", "no", "0"]:
            self.extend_reads = False
            return
        if extend_reads in ["true", "yes", "1"]:
            self.extend_reads = True
            return

        raise ValueError('extend_reads must be either "True" or "False", or "None" if not '
                         "being used")

    def setFilterStrand(self, filter_strand):
        if filter_strand is None:
            self.filter_strand = False
            return None

        elif isinstance(filter_strand, bool):
            self.filter_strand = filter_strand
            return None

        elif isinstance(filter_strand, str):
            filter_strand = filter_strand.strip().lower()
            if filter_strand in ["forward", "reverse"]:
                self.filter_strand = filter_strand
                return None
            if filter_strand in ["false", "none", "no", "0"]:
                self.filter_strand = False
                return None
            if filter_strand in ["true", "yes", "1"]:
                self.filter_strand = True
                return None

        raise ValueError('filter_strand must be set as either: "forward", "reverse", True or False')

    def setExcludeZero(self, exclude_zero):
        try:
            self.exclude_zero = bool(exclude_zero)
        except:
            raise ValueError("exclude_zero must be set as either True or False "
                             "for zone statistics calculations")

    def setZoneRemovePercent(self, zone_remove_percent):
        try:
            self.zone_remove_percent = max(int(zone_remove_percent), 0)
        except:
            raise ValueError("zone_remove_percent must be set as an integer value, e.g. 10")

    def setDeletionSize(self, deletion_size):
        try:
            # Set limit between 10 and 10000 base pairs
            self.deletion_size = min(10000, max(int(deletion_size), 10))
        except:
            raise ValueError("deletion_size must be set as an integer between 10 and 10000")

    def setKernel(self, kernel = []):
        try:
            # Allow no kernel to be used
            if kernel is not None:
                if len(kernel) == 0:
                    # Set default smoothing kernel
                    self.kernel = self.createTriangleKernel(size = 301)
                else:
                    # Use custom kernel
                    self.kernel = np.array(kernel, dtype = np.float32)
        except:
            raise ValueError("kernel must be set as a list/array."
                             "The default kernel will be used if this parameter is set as "
                             "an empty list, i.e. [].")


    def setTestDistributions(self, test_distributions):
        """
        Sets or updates the distributions to test for zone prediction.

        params:
            test_distributions: List of new distributions to test.
        """

        # Convert to list if not already
        test_distributions = list(test_distributions)
        supported_distributions = self.getSupportedDistributions()

        if len(test_distributions) > 0:
            # Check if given distributions are supported
            if np.all(np.isin(np.array(test_distributions), np.array(supported_distributions))):
                self.test_distributions = test_distributions

            else:
                raise ValueError(f"test_distributions must be set as a list of distribution names, "
                                 f"or a dictionary of SciPy distributions.\n"
                                 f"Supported distributions include: "
                                 f'{", ".join(supported_distributions)}')
        else:
            self.test_distributions = self.default_test_distributions

    def setLogTransform(self, log_transform, verbose = 0):
        try:
            self.log_transform = bool(log_transform)
        except:
            raise ValueError("log_transform must be set as True or False.")

        if verbose > 0:
            print(f"Updating log transformation as {log_transform}")

    def setDownsampleSize(self, downsample_size, verbose = 0):
        if downsample_size is None:
            self.downsample_size = None

            if verbose > 0:
                print("Set to disable downsampling")

        else:
            try:
                # Set downsample size
                downsample_size = int(downsample_size)

                if downsample_size < 100:
                    print("downsample_size is too small. Setting as the default of 300.")
                    downsample_size = 300

                self.downsample_size = downsample_size
            except:
                raise ValueError("downsample_size must be set as an integer 100 or more")

            if verbose > 0:
                print(f"Setting downsample size as {downsample_size}")

    def setDownsampleSeed(self, downsample_seed):
        try:
            # Set downsample seed
            self.downsample_seed = max(0, int(downsample_seed))
        except:
            raise ValueError("downsample_seed must be set as an integer")

    def setZoneDistribution(self, zone_distribution):
        supported_dists = self.getSupportedDistributions()

        if zone_distribution in supported_dists:
            self.zone_distribution = zone_distribution
        else:
            zone_distribution = zone_distribution.lower()
            if zone_distribution in ["best", "infer"]:
                self.zone_distribution = "infer"
            else:
                raise ValueError('zone_distribution must be set as either "infer" '
                                 "or the name of a distribution in test_distributions.\n"
                                 "Current options include: ",
                                 f"{', '.join(supported_dists)}")

        if zone_distribution not in self.test_distributions:
            if self.verbose > 0:
                print(f"Adding {zone_distribution} to test distributions")

            self.test_distributions.append(zone_distribution)

    def setZoneParamType(self, zone_param_type):
        zone_param_type = zone_param_type.lower().removesuffix("_fit")

        if zone_param_type in [p.removesuffix("_fit") for p in self.param_types]:
            self.zone_param_type = zone_param_type + "_fit"
        else:
            zone_param_type = zone_param_type.lower()
            if zone_param_type in ["best", "infer"]:
                self.zone_param_type = "infer"
            else:
                raise ValueError('zone_param_type must be set as either "infer", '
                                 '"scipy_fit", "mean_fit", or "median_fit"')

    def setZoneProbability(self, zone_probability):
        try:
            self.zone_probability = min(1, max(zone_probability, 0))
        except:
            raise ValueError("zone_probability must be set as a probability between 0 to 1")

    def setPadBinSize(self, pad_bin_size = None):
        try:
            # Set limit between 100 and 10000 base pairs
            self.pad_bin_size = min(10000, max(int(pad_bin_size), 100))
        except:
            raise ValueError("pad_bin_size must be set as an integer between 100 and 10000")

    def setExtendNBins(self, extend_n_bins):
        try:
            self.extend_n_bins = max(1, min(int(extend_n_bins), 100))
        except:
            raise ValueError("extend_n_bins must be set as an integer between 1 to 100")

    def setMergeDepth(self, merge_depth):
        try:
            self.merge_depth = max(0, min(int(merge_depth), 10000))
        except:
            raise ValueError("merge_depth must be set as an integer between 0 to 10000")

    def setMinRegionBPs(self, min_region_bps, min_different_bps):
        try:
            min_region_bps = max(10, min(int(min_region_bps), 10000))
        except:
            raise ValueError("min_region_bps must be set as an integer between 10 and 10000")

        try:
            min_different_bps = max(1, min(int(min_different_bps), 100))
        except:
            raise ValueError("min_different_bps must be set as an integer between 1 to 100")

        # Check that the number of base pairs that meet the quality threshold does not exceed
        # the minimum number required to call a region
        if min_different_bps > min_region_bps:
            min_different_bps = min_region_bps

        self.min_region_bps = min_region_bps
        self.min_different_bps = min_different_bps

    def setQualityFilter(self, quality_filter):
        if isinstance(quality_filter, bool):
            self.quality_filter = quality_filter
        else:
            quality_filter = str(quality_filter).lower()
            if (quality_filter[0] == "f") or (quality_filter[:2] == "no"):
                self.quality_filter = False
            else:
                # Default to applying a quality filter
                self.quality_filter = True
    def openDefaultSignal(self, bw_idx, chromosome, signal_type = ""):
        chrom_signal = np.array([])

        if signal_type and signal_type.lower()[0] == "s":
            signal_type = "Smoothed"
            directory = self.output_directories["smooth_signal"]
            file_prefix = os.path.join(chromosome, "smooth-signal")
        else:
            signal_type = "Normalised"
            directory = self.output_directories["norm_signal"]
            file_prefix = os.path.join(self.norm_method, chromosome, f"{self.norm_method}-norm-signal")

        try:
            # Open numpy array of normalised signal for the chromosome
            chrom_signal = self.readArrayFile(bw_idx = bw_idx,
                                              directory = directory,
                                              file_prefix = file_prefix)[1]
        except Exception as e:
            if self.verbose > 0:
                sample_name = self.getSampleNames(return_custom = True)[bw_idx]
                print(f"Warning: {signal_type} signal not found for {chromosome} {sample_name} "
                      f"due to exception:\n{e}")

        return chrom_signal
    @staticmethod
    def createTriangleKernel(size = 301):
        """
        Create a triangular smoothing kernel so that larger weight is given to the centre of the
        signal.

        params:
            size: Kernel length in base pairs.
        """

        left_size = np.ceil(size / 2)
        right_size = np.floor(size / 2)

        kernel = np.concatenate((np.arange(1, left_size + 1),
                                 np.flip(np.arange(1, right_size + 1)))).astype(np.float32)
        kernel = kernel / np.sum(kernel)

        return kernel

    @staticmethod
    def createGaussianKernel(mean = 0, sd = 1, size = 301):
        """
        Create a Gaussian smoothing kernel from a Normal distribution.

        params:
            size: Kernel length in base pairs.
            mean: Normal distribution mean.
            sd:   Normal distribution standard deviation.
        """

        kernel = (1 / (sd * np.sqrt(2 * np.pi)))
        kernel *= np.exp(-0.5 * ((np.linspace(mean - 4 * sd, mean + 4 * sd, size) - mean) / sd) ** 2)

        return kernel

    def getTotalSpikeInReads(self):
        """
        If a spike-in prefix was set, return the total spike-in reads across spike-in
        chromosomes per sample
        """

        if self.spikein_prefix is None:
            raise ValueError("Cannot count total spike-in reads as spike-in prefix was not given")
        if not self.spikein_reads:
            raise ValueError("Spike-in reads have not been calculated")

        total_spikein_reads = np.sum(np.array(list(self.spikein_reads.values())), axis = 0)

        return total_spikein_reads

    def getTestDistributions(self):
        """
        Returns distributions set to test for separating signal from background.
        """

        return self.test_distributions

    @classmethod
    def getSupportedDistributions(cls):
        """
        Return a list of distributions that can be used for signal zone prediction.
        """

        return list(cls.scipy_distributions.keys())

    @classmethod
    def getSupportedParamTypes(cls):
        """
        Return a list of distribution parameter types (ways to set location and scale)
        that can be used for signal zone prediction.
        """

        return cls.param_types

    def getZoneProbability(self):
        """
        Returns the set zone probability.
        """

        return self.zone_probability

    def getPadBinSize(self):
        """
        Returns the zone padding bin size.
        """

        return self.pad_bin_size
