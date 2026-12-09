"""
Distribution and signal plotting.
"""
import numpy as np
import pandas as pd
import os
import matplotlib.pyplot as plt
from scipy import stats

class ZoneNormPlotterMixin:
    __slots__ = ()
    def plotTransformedSignal(self, plot_sample, chromosome, n_bins = 30, title = "", plot_width = 9,
                              plot_height = 4, pdf_name = ""):
        """
        Create histograms of smooth signal before and after log-transformation.

        params:
            plot_sample: Name of sample to plot values for.
            chromosome:  The chromosome to get plot values for.
            n_bins:      Number of bins for the histogram.
            title:       Title to display at top of plot.
            plot_width:  Length of the plot.
            plot_height: Height of the plot.
            pdf_name:    To save plot to PDF, set this as a file name.
        """

        try:
            smooth_signal = self.getSmoothedSignal(plot_sample, chromosome)
        except:
            if self.verbose > 0:
                print(f"Cannot create transformed signal plot as smoothed signal not found for "
                      f"{plot_sample} {chromosome}")

        if not title:
            title = f"{plot_sample} {chromosome} Histograms"

        if pdf_name:
            if not pdf_name.endswith(".pdf"):
                pdf_name = pdf_name + ".pdf"

            # Create directory to store plots
            os.makedirs(self.output_directories["plots"], exist_ok = True)

        fig, axes = plt.subplots(1, 2, figsize = (plot_width, plot_height))

        for ax_idx, ax in enumerate(axes):
            if ax_idx == 0:
                signal = smooth_signal
                sub_title = f"Smooth Signal ($\\tilde{{y}}_{{{chromosome}}}$)"
            else:
                signal = np.log(smooth_signal[smooth_signal != 0])
                sub_title = f"Log-Transformed Non-Zero Signal ($y'_{{{chromosome}}}$)"

            ax.hist(signal, bins = n_bins, density = True, color = "whitesmoke",
                    edgecolor = "black", alpha = 0.4)
            ax.set_title(sub_title)
            plt.ylabel("Density")

            if ax_idx == 0:
                # Set shared y-axis label
                ax.set_ylabel("Density")
            else:
                # Hide the y-axis label
                ax.tick_params(left = False, labelleft = False)
                ax.set_ylabel("")

        plt.suptitle(title, fontweight = "bold")
        plt.tight_layout()

        if pdf_name:
            plt.savefig(os.path.join(self.output_directories["plots"], pdf_name),
                        format = "pdf", bbox_inches = "tight")

        plt.show()

    def createDistributionPlotValues(self, bw_idx, chromosome, signal = np.array([]),
                                     transform_signal = True, downsample = False,
                                     plot_distributions = [], calculate_stats = False):
        """
        Create a dictionary of distributions, signal and statistics for plotting fitted distributions.

        params:
            bw_idx:             The sample ID to get plot values for.
            chromosome:         The chromosome to get plot values for.
            signal:             Optionally provide a signal to optionally transform and then create
                                the plot across.
            transform_signal:   Whether to transform the signal, e.g. by log transformation and/or
                                downsampling.
            downsample:         Set as True to downsample the signal.
            plot_distributions: List of distributions to plot.
            calculate_stats:    Whether to include dictionary of signal statistics in output.
        """

        # Get the name of the sample according to its ID
        custom_sample_name = self.getSampleNames(return_custom = True)[bw_idx]
        file_sample_name = self.file_sample_names[bw_idx]

        # Open the fitted distribution statistics
        dist_stats_file = os.path.join(self.output_directories["dist_stats"],
                                       chromosome,
                                       f"distribution-stats_{file_sample_name}.csv.gz")

        if not os.path.isfile(dist_stats_file):
            raise FileNotFoundError(f"Distribution statistics are missing for {custom_sample_name}.\n"
                                    f"Run testDistributions to calculate distribution statistics.")
        else:
             # Read from file
            dist_stats_df = pd.read_csv(dist_stats_file)

        all_distributions = np.unique(dist_stats_df["distribution"])

        if len(plot_distributions) == 0:
            # If none specified, set to plot all distributions
            plot_distributions = all_distributions
        elif not (isinstance(plot_distributions, (list, np.ndarray))):
            raise ValueError("plot_distributions must be set as a list or array")
        else:
            keep_distributions = []

            for dist_name in plot_distributions:
                dist_name = dist_name.lower()
                if dist_name.startswith("norm"):
                    dist_name = "norm"
                keep_distributions.append(dist_name)

            plot_distributions = np.array(keep_distributions)
            missing_distributions = np.setdiff1d(plot_distributions, all_distributions)

            if len(missing_distributions) > 0:
                raise ValueError(f"Cannot plot the following distributions as no statistics were "
                                 f"calculated for them: {', '.join(missing_distributions)}")

            if len(plot_distributions) < len(all_distributions):
                # Subset specific distributions
                dist_stats_df = dist_stats_df[dist_stats_df["distribution"].isin(plot_distributions)]

        if len(signal) == 0:
            if self.kernel is None:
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

            else:
                # Read signal from array if not directly given
                chrom_signal_dir = os.path.join(self.output_directories["smooth_signal"], chromosome)
                signal = self.readArrayFile(bw_idx = bw_idx,
                                            directory = chrom_signal_dir,
                                            file_prefix = "smooth-signal")[1]

        if transform_signal:
            if downsample:
                # Plot downsampled signal in the histogram
                downsample_size = self.downsample_size
            else:
                # Plot all signal in the histogram
                downsample_size = 0

            if calculate_stats:
                signal_to_fit, signal_stats = self.transformSignal(signal,
                                                                   log_transform = self.log_transform,
                                                                   downsample_size = downsample_size,
                                                                   calculate_stats = True)
            else:
                signal_to_fit = self.transformSignal(signal,
                                                     log_transform = self.log_transform,
                                                     downsample_size = downsample_size,
                                                     calculate_stats = False)
            del signal
        else:
            signal_to_fit = signal

            if calculate_stats:
                # Calculate statistics to plot for the signal
                mean = np.mean(signal_to_fit)
                median = np.median(signal_to_fit)
                sd = np.std(signal_to_fit)
                mad = np.median(np.abs(signal_to_fit - median))

                signal_stats = {"mean": mean,
                                "median": median,
                                "SD": sd,
                                "MAD": mad}

        results = {"plot_distributions": plot_distributions,
                   "signal_to_fit": signal_to_fit,
                   "dist_stats_df": dist_stats_df}

        if calculate_stats:
            results["signal_stats"] = signal_stats

        return results

    def plotDistributionFit(self, plot_sample, chromosome, signal = np.array([]), transform_signal = True,
                            downsample = False, plot_distributions = [], plot_param_types = [],
                            n_bins = 30, plot_zone_threshold = True, zone_probability = None,
                            title = "", max_ncols = 3, x_limits = [], y_limits = [],
                            plot_width = 16, plot_height = 4, pdf_name = ""):
        """
        Create histograms of distributions fitted for signal zone prediction.
        These can help visually assess goodness-of-fit.

        params:
            plot_sample:         Name of sample to plot values for.
            chromosome:          The chromosome to get plot values for.
            signal:              Optionally provide a signal to optionally transform and then create
                                 the plot across.
            transform_signal:    Whether to transform the signal, e.g. by log transformation and/or
                                 downsampling.
            downsample:          Set as True to downsample the signal.
            plot_distributions:  List of distributions to plot.
            plot_param_types:    List of distribution fitting parameter types to plot,
                                 e.g. ["mean_fit", "median_fit", "scipy_fit"].
            n_bins:              Number of bins for the histogram.
            plot_zone_threshold: Set as True to include a line per histogram at the value of the zone
                                 threshold.
            zone_probability:    Probability threshold (between 0 to 1) from which the signal cut off
                                 is dervied from the distribution fitted for signal zone prediction.
            title:               Title to display at top of plot.
            max_ncols:           Maximum number of columns for the sub-plots. If number of sub-plots
                                 exceeds this, sub-plots are shown on separate rows.
            x_limits:            If set with two x-coordinates, e.g. [-10, 10], these will be used as
                                 the x-axis range per histogram.
            y_limits:            If set with two y-coordinates, e.g. [0, 10], these will be used as
                                 the x-axis range per histogram.
            plot_width:          Length of the plot.
            plot_height:         Height of the plot.
            pdf_name:            To save plot to PDF, set this as a file name.
        """

        custom_sample_names = self.getSampleNames(return_custom = True)

        if isinstance(plot_sample, str):
            bw_idx = self.sampleToIndex(plot_sample)

        elif isinstance(plot_sample, (int, np.integer)):
            # Use as sample ID
            bw_idx = plot_sample

            if bw_idx < 0 or bw_idx >= len(custom_sample_names):
                raise IndexError(f"Plot sample was set as a sample ID ({bw_idx}) that is out of range")

            plot_sample = custom_sample_names[bw_idx]

        sample_name = np.array(self.getSampleNames(return_custom = True))[bw_idx]
        plot_param_types = np.array(plot_param_types)

        if pdf_name:
            if not pdf_name.endswith(".pdf"):
                pdf_name = pdf_name + ".pdf"

            # Create directory to store plots
            os.makedirs(self.output_directories["plots"], exist_ok = True)

        plot_values = self.createDistributionPlotValues(bw_idx = bw_idx,
                                                        chromosome = chromosome,
                                                        signal = signal,
                                                        transform_signal = transform_signal,
                                                        downsample = downsample,
                                                        plot_distributions = plot_distributions,
                                                        calculate_stats = True)

        # Sanitised input distributions
        plot_distributions = plot_values["plot_distributions"]
        # The signal to plot a histogram of
        signal_to_fit = plot_values["signal_to_fit"]
        # Distribution statistics for the sample's chromosome
        dist_stats_df = plot_values["dist_stats_df"]
        del plot_values

        # Find the unique parameter combinations
        param_types = np.sort(np.unique(dist_stats_df["param_type"]))

        if len(plot_param_types) > 0:
            # Find specific parameter types
            param_types = np.intersect1d(param_types, plot_param_types)

            if len(param_types) == 0:
                raise ValueError("No rows in distribution statistics were found for any value in "
                                 "plot_param_types")

        # Create dictionary to map each parameter type to its own axis
        n_param_types = len(param_types)
        param_types_ax_idxs = dict(zip(param_types, np.arange(n_param_types)))

        max_ncols = max(1, min(max_ncols, n_param_types))
        nrows = n_param_types // max_ncols

        if n_param_types % max_ncols != 0:
            nrows += 1

        # Create the subpplots for fitted distributions
        fig, axes = plt.subplots(nrows, max_ncols, figsize = (plot_width, plot_height))
        x = np.linspace(min(signal_to_fit), max(signal_to_fit), 1000)

        # Set colours for plotting distributions
        dist_colours = {"norm": "#1f77b4",
                        "laplace": "#ff7f0e",
                        "logistic": "#2ca02c",
                        "gumbel_l": "#9467bd",
                        "gumbel_r": "#e377c2"}

        if plot_zone_threshold:
            if zone_probability is None:
                zone_probability = self.zone_probability

        if len(x_limits) == 2:
            set_x_lims = True
        else:
            set_x_lims = False
        if len(y_limits) == 2:
            set_y_lims = True
        else:
            set_y_lims = False

        # Line transparency
        line_alpha = 0.8

        alt_dist_titles = {"norm": "Normal",
                           "gumbel_l": "Gumbel Left",
                           "gumbel_r": "Gumbel Right"}

        axes = np.atleast_1d(axes).flatten()

        for ax_idx, ax in enumerate(axes):
            # Add the signal density
            ax.hist(signal_to_fit, bins = n_bins, density = True, color = "whitesmoke",
                    edgecolor = "black", alpha = 0.4)

            # Set the title as the parameter type
            param_type = param_types[ax_idx]
            sub_plot_title = param_type.replace("_", " ").title()
            sub_plot_title = sub_plot_title.replace("Scipy", "SciPy")
            ax.set_title(sub_plot_title)

            if set_x_lims:
                ax.set_xlim(x_limits[0], x_limits[1])
            if set_y_lims:
                ax.set_ylim(y_limits[0], y_limits[1])

            if ax_idx == 0:
                # Set shared y-axis label
                ax.set_ylabel("Density")
            else:
                # Hide the y-axis label
                ax.tick_params(left = False, labelleft = False)

        for dist_name in plot_distributions:
            # Get rows for the fitted distribution
            dist_rows = dist_stats_df[dist_stats_df["distribution"] == dist_name]
            # Find all parameter types (one per row)
            dist_param_types = np.intersect1d(np.unique(dist_rows["param_type"]), param_types)

            if dist_name in alt_dist_titles:
                dist_title = alt_dist_titles[dist_name]
            else:
                # Convert name to title case
                dist_title = dist_name.title()

            # Get the colour
            dist_colour = dist_colours[dist_name]

            for param_type in dist_param_types:
                # Select the axis to add the distribution to
                ax = axes[param_types_ax_idxs[param_type]]

                # Find stats for the distribution with specific parameters
                param_row = dist_rows[dist_rows["param_type"] == param_type]
                location = param_row["location"].iloc[0]
                scale = param_row["scale"].iloc[0]

                # Get the distribution's probabilty
                dist = self.scipy_distributions[dist_name]
                pdf = dist.pdf(x, loc = location, scale = scale)
                # Plot the fitted distribution
                ax.plot(x, pdf, label = f"{dist_title}({round(location, 3)}, {round(scale, 3)})",
                        linewidth = 1.5, color = dist_colour, alpha = 0.9)

                if plot_zone_threshold:
                    # Translate from probability to threshold to compare against signal
                    zone_threshold = self.calculateZoneThreshold(sample = bw_idx,
                                                                 dist_name = dist_name,
                                                                 location = location,
                                                                 scale = scale,
                                                                 zone_probability = zone_probability,
                                                                 reverse_transform = False)

                    # Add threshold line
                    ax.axvline(x = np.abs(zone_threshold), color = dist_colour, alpha = line_alpha,
                               linestyle = "--", label = None)

        for ax_idx, ax in enumerate(axes):
            if plot_zone_threshold:
                if self.log_transform:
                    threshold_name = rf"$\ln(\lambda_{{{chromosome}}})$"
                else:
                    threshold_name = rf"$\lambda_{{{chromosome}}}$"

                # Add the threshold line label
                ax.plot([], [], color = "black", alpha = line_alpha, linestyle = "--",
                        label = threshold_name)

            ax.legend()

        # Set title above plots
        if title:
            plt.suptitle(title, fontweight = "bold")
        else:
            plt.suptitle(f"Fitted Distributions for {sample_name} ({chromosome})",
                         fontweight = "bold")

        plt.legend()
        plt.tight_layout()

        if pdf_name:
            plt.savefig(os.path.join(self.output_directories["plots"], pdf_name),
                        format = "pdf", bbox_inches = "tight")

        plt.show()

    def plotQQPlot(self, plot_sample, chromosome, param_type = None, signal = np.array([]),
                   transform_signal = True, downsample = True, plot_distributions = [],
                   show_grid = True, title = "", plot_width = 15, plot_height = 3, pdf_name = ""):
        """
        Create quantile-quantile plot(s) per fitted distribution(s) for a specific parameter type.

        params:
            plot_sample:         Name of sample to plot values for.
            chromosome:          The chromosome to get plot values for.
            signal:              Optionally provide a signal to optionally transform and then create
                                 the plot across.
            transform_signal:    Whether to transform the signal, e.g. by log transformation and/or
                                 downsampling.
            downsample:          Set as True to downsample the signal.
            plot_distributions:  List of distributions to plot.
            param_type:          Distribution fitting parameter type to plot, e.g. "mean_fit" or "infer"
                                 to use the type that had the overall lowest KS statistic across samples.
            show_grid:           Set as True to show a grid in the background.
            title:               Title to display at top of plot.
            plot_width:          Length of the plot.
            plot_height:         Height of the plot.
            pdf_name:            To save plot to PDF, set this as a file name.
        """

        custom_sample_names = self.getSampleNames(return_custom = True)

        if isinstance(plot_sample, str):
            bw_idx = self.sampleToIndex(plot_sample)

        elif isinstance(plot_sample, (int, np.integer)):
            # Use as sample ID
            bw_idx = plot_sample

            if bw_idx < 0 or bw_idx >= len(custom_sample_names):
                raise IndexError(f"Plot sample was set as a sample ID ({bw_idx}) that is out of range")

            plot_sample = custom_sample_names[bw_idx]

        if pdf_name:
            if not pdf_name.endswith(".pdf"):
                pdf_name = pdf_name + ".pdf"

            # Create directory to store plots
            os.makedirs(self.output_directories["plots"], exist_ok = True)

        plot_values = self.createDistributionPlotValues(bw_idx = bw_idx,
                                                        chromosome = chromosome,
                                                        signal = signal,
                                                        transform_signal = transform_signal,
                                                        downsample = downsample,
                                                        plot_distributions = plot_distributions,
                                                        calculate_stats = False)

        # Sanitised input distributions
        plot_distributions = plot_values["plot_distributions"]
        # The signal to plot a histogram of
        signal_to_fit = plot_values["signal_to_fit"]
        # Distribution statistics for the sample's chromosome
        dist_stats_df = plot_values["dist_stats_df"]
        del plot_values

        if param_type is None:
            param_type = self.zone_param_type

        elif param_type == "infer":
            best_zone_distribution = self.best_zone_distribution

            if best_zone_distribution is None:
                try:
                    self.inferBestDistribution()
                    best_zone_distribution = self.best_zone_distribution
                except Exception as e:
                    print(f"Tried to infer best distribution parameters, but failed due to exception: "
                          f"{e}")
                    return None

            param_type = list(best_zone_distribution.values())[0][0]

            if self.verbose > 0:
                print(f'Using inferred param_type "{param_type}"')

        else:
            # Check if parameter type is supported (ignoring suffix)
            param_type = param_type.lower().removesuffix("_fit")
            supported_param_types = [p.removesuffix("_fit") for p in self.param_types]
            if param_type in supported_param_types:
                all_param_types = [p.removesuffix("_fit") for p in np.unique(dist_stats_df["param_type"])]
                if param_type not in all_param_types:
                    raise ValueError(f'param_type "{param_type}" was not found in the distribution '
                                     f"statistics for {chromosome} {plot_sample}")
            else:
                raise ValueError(f'param_type "{param_type}" is not supported.\n'
                                 f"Options include: {', '.join(self.param_types)}")

            # Add suffix back
            param_type += "_fit"

        # Create a subplot per distribution
        n_dists = len(plot_distributions)
        fig, axes = plt.subplots(1, n_dists, figsize = (plot_width, plot_height))

        if n_dists == 1:
            axes = [axes]
        else:
            axes = axes.flatten()

        alt_dist_titles = {"norm": "Normal",
                           "gumbel_l": "Gumbel Left",
                           "gumbel_r": "Gumbel Right"}

        for ax_idx, dist_name in enumerate(plot_distributions):
            # Get the axis to plot on
            ax = axes[ax_idx]

            # Get row for the fitted distribution with the specific parameters
            dist_row = dist_stats_df[(dist_stats_df["distribution"] == dist_name) &
                                     (dist_stats_df["param_type"] == param_type)]
            # Set the parameters
            location = dist_row["location"].iloc[0]
            scale = dist_row["scale"].iloc[0]
            params = (location, scale)

            # Create the Q-Q plot
            stats.probplot(signal_to_fit, dist = dist_name, sparams = params, plot = ax)

            if dist_name in alt_dist_titles:
                dist_title = alt_dist_titles[dist_name]
            else:
                # Convert name to title case
                dist_title = dist_name.title()

            ax.set_title(dist_title)
            ax.grid(show_grid)

            if ax_idx > 0:
                # Hide the y-axis label
                ax.tick_params(left = False, labelleft = False)
                ax.set_ylabel("")

        if title == "":
            title = f'Q-Q Plot{"s" if n_dists > 0 else ""} for {plot_sample} ({chromosome}) '
            title += f'- {param_type.title().replace("_", " ")}'

        plt.suptitle(title, fontweight = "bold")
        plt.tight_layout()

        if pdf_name:
            plt.savefig(os.path.join(self.output_directories["plots"], pdf_name),
                        format = "pdf", bbox_inches = "tight")

        plt.show()
