\name{NEWS}
\title{News for Package \pkg{sccomp}}

\section{News in version 2.5.8}{
\itemize{
    \item Fixed Stan model loading for \pkg{cmdstanr} \code{1.0.0}: \code{load_model()} now calls \code{cmdstanr::cmdstan_model()} directly instead of \code{instantiate::stan_package_model()}. instantiate \code{0.2.3} always forwards \code{compile=} (removed in cmdstanr 1.0.0) into \code{cmdstan_model()}, so omitting \code{compile=} from the sccomp call is not enough. \code{sample_safe()} recreates the model via \code{cmdstan_model()} instead of the removed \code{CmdStanModel} compile method. No instantiate version bump required.
    \item Cached Stan models are reused only when the Stan file and executable still exist and, on \pkg{cmdstanr} \code{1.0.0}, \code{model$is_current()} is true. A stale cache entry is reloaded with \code{force_recompile = FALSE}, so an executable that is already current is not rewritten. \code{force = TRUE} still forces a rebuild. \code{sample_safe()} reloads the same way when sampling reports that the model is not compiled or the executable is out of date. \pkg{cmdstanr} \code{0.9} has no \code{$is_current()} method, so that check is skipped there.
    \item Pathfinder in \code{vb_iterative()} now passes \code{threads=} instead of the deprecated \code{num_threads=} argument (\pkg{cmdstanr} \code{1.0.0}).
    \item Fixed variational Bayes for \pkg{cmdstanr} \code{1.0.0}: \code{vb_iterative()} now passes \code{draws=} into \code{CmdStanModel$variational()} instead of the removed \code{output_samples=} argument. The previous unused-argument error was misreported as \dQuote{variational Bayes did not converge after 5 attempts}.
    \item Stan fits and generated quantities now pass only the data names declared by the model being called. R-only fields such as \code{random_effect_design_terms} and \code{factor_parameter_dictionary} stay on the full model-input list. \pkg{cmdstanr} \code{1.0.0} rejects character data-frame columns even when the Stan program does not declare that variable.
    \item \pkg{cmdstanr} is listed in \code{Suggests}, matching the existing \code{cmdstanr::} calls.
    \item After each CmdStan run, sccomp calls \code{processx::supervisor_kill()} when that function is available. \pkg{cmdstanr} \code{1.0.0} starts CmdStan with \code{supervise = TRUE}, which leaves the processx supervisor fifos open. \code{R CMD check --as-cran} treats those leftover connections as an example error. The call is skipped when \pkg{processx} or \code{supervisor_kill()} is missing, including with \pkg{cmdstanr} \code{0.9}. \pkg{processx} is listed in \code{Suggests} because sccomp now calls it directly.
}}

\section{News in version 2.5.7}{
\itemize{
    \item Fixed Stan model compilation for \pkg{cmdstanr} \code{0.9.0.9000+} by compiling through \code{instantiate::stan_package_model(..., cpp_options = list(stan_threads = TRUE))} only. \code{load_model()} no longer calls \code{stan_package_compile(..., threads = ...)}, which forwarded the removed \code{threads} argument into \code{CmdStanModel$compile()}.
}}

\section{News in version 2.5.6}{
\itemize{
    \item Fixed NA handling in design matrices used by \code{sccomp_predict()} and \code{sccomp_replicate()} when \code{accept_NA_as_average_effect = TRUE}. Missing values were previously detected by matching the substring \code{"NA"} in column names, which incorrectly dropped or zeroed real levels and covariates whose names contain \code{"NA"} (for example \code{protocol = "snRNA"} or a level \code{"NAIVE"}). Missing values are now coded with a non-colliding sentinel, so only true missing-value columns are averaged and removed.
}}

\section{News in version 2.5.4}{
\itemize{
    \item Documentation now uses "centered log-ratio" (CLR) instead of "logit" to describe the unconstrained scale.
    \item \strong{Breaking:} the argument \code{test_composition_above_logit_fold_change} was renamed to \code{test_composition_above_CLR_fold_change} in \code{sccomp_estimate()}, \code{sccomp_test()}, \code{sccomp_test_smooth()}, \code{plot()}, \code{sccomp_boxplot()} and the interval plots. The old name is no longer accepted.
    \item New \code{sccomp_simulate()} for simulating counts from a fitted model. Abundance coefficients can be supplied as a cell-group by design-column table (\code{coefficients}), and the mean-variability association can be set with \code{mean_dispersion_slope} and \code{mean_dispersion_intercept}, either as one number for every variability term or as a vector named by term. Variability is derived from the abundance coefficients through the association, so changing the coefficients changes the simulated variability as the model expects. By default (\code{variability_scatter = TRUE}) each cell group also deviates from that trend by the fitted residual standard deviation, as real cell groups do.
    \item The simulation model was rebuilt on the current parameterisation (per-term \code{prec_intercept} and \code{prec_slope}, the variability-to-composition map, and six random-effect slots). The previous \code{simulate_data()} could no longer run against fits from recent versions.
    \item \code{simulate_data()} is deprecated in favour of \code{sccomp_simulate()} and now calls it. Its default \code{variability_multiplier} changed from 5 to 1, so the fitted variability is preserved unless asked otherwise.
    \item Documentation now uses "centered log-ratio" (CLR) instead of "logit" to describe the unconstrained effect scale. The argument \code{test_composition_above_logit_fold_change} was renamed to \code{test_composition_above_CLR_fold_change} (in \code{sccomp_estimate()}, \code{sccomp_test()}, \code{sccomp_test_smooth()} and the plotting functions); calls using the old name will no longer work.
}}

\section{News in version 2.5.3}{
\itemize{
    \item \strong{Clearer design-matrix reporting.} \code{sccomp_estimate()} and \code{sccomp_remove_outliers()} now report the composition and variability design matrices with their parameter count followed by a preview of the first 10 parameters, so wide designs no longer flood the console.
    \item Random-effect design matrices are now reported as well, one per line, each labelled with what it models: the clause the user wrote (e.g. \code{(1 + type | donor)}), a smooth term, or a single penalty block of a grouped smooth such as \code{s(x, group, bs = "fs")}. This makes it visible how many random-effect slots a formula consumes.
    \item \code{model_input} gained a \code{random_effect_design_terms} table mapping each occupied random-effect slot to the term it models.
}}

\section{News in version 2.5.2}{
\itemize{
    \item Increased the random-effect slot budget from 5 to 6. This admits models combining a factor-smooth with several explicit RE clauses, such as \code{s(x, g, bs = "fs")} (which alone expands into three penalty blocks, one per slot) together with three \code{(... | group)} terms.
}}

\section{News in version 2.5.1}{
\itemize{
     \item Increased the random-effect slot budget from 4 to 5 so multiple smooth terms (e.g. a global \code{s()} plus a factor-smooth \code{bs = "fs"}) can coexist with an explicit RE clause.
    \item Fixed the scaling of continuous covariates in \code{sccomp_predict()} and \code{sccomp_replicate()}. Continuous covariates were being z-scored using the fitted samples and the new data pooled together, so the prediction at a given covariate value shifted with the range and the density of the requested grid. The centre and scale of the fitted samples are now used, making predictions a function of the model and the covariate value alone. Smooth terms were never affected, as they are evaluated against the fit-time basis.
}}

\section{News in version 2.1.34}{
\itemize{
    \item Exported \code{sccomp_scatterplot()} for visualising cell-group proportions against a continuous covariate, complementing \code{sccomp_boxplot()} for discrete factors. The function accepts \code{.data}, \code{factor}, \code{significance_threshold}, and \code{remove_unwanted_effects}, and is used by the \code{plot()} method for numeric covariates.
    \item Documented \code{sccomp_scatterplot()} in the introduction vignette (Continuous Factor Analysis section).
}}

\section{News in version 2.1.33}{
\itemize{
    \item **New feature: smooth terms (splines) in formulas.** Added support for \code{s()} and \code{t2()} smooth terms in \code{sccomp} formulas, enabling flexible non-linear modelling of continuous covariates. Introduced utility functions for parsing smooth terms and a dedicated vignette demonstrating their use.
    \item Support for up to N random effects (currently up to 4), providing the foundation for spline modelling, which is implemented via random effects.
    \item Added random-effect draws extraction and improved contrast handling across sccomp functions.
    \item Modularised random-effect contributions in the \code{glm_multi_beta_binomial_generate_data} Stan model, and improved reproducibility and data handling.
    \item Between commits: f07b2b2..3201197 (PRs #276, #277, #278).
}}

\section{News in version 2.1.32}{
\itemize{
    \item Added \code{ggside} package support and a new \code{omit_ci} parameter for interval plots, giving finer control over credible-interval and density display.
    \item Replaced the Student's t likelihood with a Normal likelihood in the Stan model for improved numerical stability.
    \item Refactored parameter incorporation (\code{incorporate_parameters_into_fit_object()} and \code{incorporate_parameters_into_sccomp_object()}) to allow optional parameter loading, adding flexibility when handling Stan model parameters.
    \item Streamlined contrast calculation and \code{draws_to_tibble} handling for cleaner output and better performance.
    \item Added precision parameters to the parameter-incorporation functions.
    \item Between commits: 4d6d429..f07b2b2 (PR #275).
}}

\section{News in version 2.1.31}{
\itemize{
    \item Refactored the mean-variability association in the Stan model: replaced \code{prec_coeff} with separate \code{prec_intercept} and \code{prec_slope} parameters, consolidated intercepts into a single array, removed hyper priors, and limited \code{prec_sd} to a single parameter for both modes.
    \item Alpha normalisation now includes the intercept.
    \item New \code{plot_scatterplot()} function for visualising cell-group proportions, and a new \code{factor} argument to subset plotting results by factor.
    \item Added variability-to-composition mapping functionality.
    \item Replaced "unadjusted" terminology with "raw" in \code{plot_2D_intervals()} for clarity, and added support for intercept-only models in plotting.
    \item Refined portable caching and draw-extraction logic.
    \item Between commits: 5cdbc00..4d6d429.
}}

\section{News in version 2.1.30}{
\itemize{
    \item API update for draw-file cleanup control: use \code{portable} in \code{sccomp_estimate()} and \code{sccomp_remove_outliers()}.
    \item The old \code{cleanup_draw_files} argument has been deprecated in favour of \code{portable} and removed from the exported function signatures in this release.
}}

\section{News in version 2.1.29}{
\itemize{
    \item Version bump with no functional changes.
    \item Commit ID: 343b493
}}

\section{News in version 2.1.28}{
\itemize{
    \item Updates to the \code{glm_multi_beta_binomial} Stan model.
    \item Between commits: abe77bc..066d2d0
}}

\section{News in version 2.1.25}{
\itemize{
    \item \strong{Breaking plotting-default change: significance colouring now uses pH0 instead of FDR by default.} This applies consistently to \code{plot()}, \code{sccomp_plot_intervals_1D()}, \code{sccomp_plot_intervals_2D()}, and \code{sccomp_boxplot()}. In each plot, an effect is highlighted when its posterior null-hypothesis probability satisfies \code{pH0 < significance_threshold}.
    \item To retain the previous FDR-based colouring, explicitly set \code{significance_statistic = "FDR"}. The plot will then highlight effects satisfying \code{FDR < significance_threshold}. Set \code{significance_statistic = "pH0"} explicitly when reproducible plotting behaviour across package versions is required.
    \item Bayesian FDR explanatory text is shown only when \code{significance_statistic = "FDR"} (and \code{show_fdr_message = TRUE}); it is not shown for the default pH0-based colouring.
    \item Fixed the package version dot-numbering (\url{https://github.com/MangiolaLaboratory/sccomp/issues/256}).
}}

\section{News in version 2.1.27}{
\itemize{
    \item **Major enhancement: Added unconstrained predictors output in sccomp_predict and sccomp_calculate_residuals.** The functions now return columns for the unconstrained linear predictors (before softmax transformation) in addition to the transformed proportions. This provides users with direct access to the model's linear scale predictions, which can be useful for advanced analyses, debugging, and understanding model behavior.
    \item **New output columns in sccomp_predict():** When \code{summary_instead_of_draws = TRUE}, the output now includes three additional columns: \code{unconstrained_mean} (mean of unconstrained predictors), \code{unconstrained_lower} (2.5\% quantile), and \code{unconstrained_upper} (97.5\% quantile). When \code{summary_instead_of_draws = FALSE}, the output includes an \code{unconstrained} column containing individual draws of the unconstrained predictors. These values represent the linear combination of design matrix and coefficients before the softmax transformation is applied.
    \item **New output column in sccomp_calculate_residuals():** The residuals output now includes a \code{residuals_unconstrained} column containing the unconstrained predictors (before softmax transformation) alongside the standard residuals, exposure, sample, and cell_group columns. This allows users to examine both the transformed proportions and the underlying linear predictors when analyzing model fit.
    \item **Technical implementation:** Modified the Stan model \code{glm_multi_beta_binomial_generate_data.stan} to save the linear predictors as \code{mu_unconstrained} before applying the softmax transformation. Updated \code{sccomp_predict()} to extract these values using both summary and draw modes, and updated \code{sccomp_calculate_residuals()} to include them in the output. The implementation includes backward compatibility - if the unconstrained predictors are not available (e.g., with older cached models), the functions gracefully handle their absence.
    \item **Documentation and testing:** Updated function documentation to describe the new output columns. Added comprehensive unit tests in \code{test-unconstrained-predictors.R} covering all output modes (summary with robust/non-robust statistics, draws mode) and verifying that unconstrained predictors are distinct from proportions and properly formatted. All 43 unit tests passing.
    \item **Why this feature is useful:** The unconstrained predictors provide insight into the model's linear scale, which can be valuable for: (1) understanding effect sizes on the logit scale before transformation, (2) performing downstream analyses that require linear-scale values, (3) debugging model convergence issues, (4) comparing effect magnitudes across different cell types on a common scale, and (5) advanced statistical analyses that benefit from access to both transformed and untransformed predictions.
}}

\section{News in version 2.1.22}{
\itemize{
    \item Added automatic cleanup of Stan draw CSV files. New \code{cleanup_draw_files} parameter (default TRUE) in \code{sccomp_estimate()} and \code{sccomp_remove_outliers()} automatically removes large draw files after analysis completion, significantly reducing disk space usage.
    \item New \code{clear_draw_files()} function for manual cleanup of Stan draw CSV files. Provides flexible options to filter by age, size, with dry-run mode for preview and verbose output.
}}

\section{News in version 2.1.21}{
\itemize{
    \item NOTE: This version was developed on a feature branch (allow-FDR-text-in-boxplot) with a commit date of July 28, 2025, but version numbering occurred after v2.1.19 and v2.1.20 were created (October 27, 2025).
    \item Enhanced sccomp_boxplot flexibility. Added tests to ensure sccomp_boxplot can accept additional ggplot layers, improving flexibility for users. Updated vignettes to reflect changes in function usage and added examples for custom ggplot layers.
    \item Commit ID: 3d4a9ef72b64ecc2db81347f8b34e16ce67f6477
}}

\section{News in version 2.1.20}{
\itemize{
    \item Major enhancements to sccomp_proportional_fold_change function. Added support for random effects in composition and variability models. Enhanced handling of complex interaction categories in from/to parameters, supporting both two-factor and three-factor interactions.
    \item Improved interaction model support. Function now dynamically handles sample column names for interaction models and ensures correct new_data structure creation across various model types (simple, two-factor, and interaction models).
    \item Added extensive unit tests covering various scenarios, including complex random effects and error handling for invalid inputs. Improved parsing of random effects formulas and new_data creation for robustness.
    \item Bug fix: Fixed contrasts_to_parameter_list function handling of variables containing digits (PR #234, #240).
    \item Between commits: 6359065f9872bd9bafe69297c418778cb329dba7..896b9e50120aab4cca5c08ac2d776552fc6bd495
}}

\section{News in version 2.1.19}{
\itemize{
    \item Added package help man page for sccomp. Improved package documentation with comprehensive help page.
    \item Function naming updates. Renamed function references from remove_unwanted_variation to remove_unwanted_effects for consistency across documentation.
    \item Improved package man documentation.
    \item Between commits: 4c5774cdb1932ae02e4c17fe0387dff1f07dbccc..6359065f9872bd9bafe69297c418778cb329dba7
}}

\section{News in version 2.1.18, Bioconductor 3.22 Release}{
\itemize{
    \item **Major improvement:** Transitioned to using built-in sum_to_zero_vector in Stan for improved efficiency and clarity. Dropped post-model correction calculations in favor of native Stan implementation.
    \item Removed deprecated QR-based sum-to-zero functions and replaced with new implementation.
    \item Refactored random effect handling in Stan models. Updated from matrices to arrays for improved flexibility and applied proper sum-to-zero constraints.
    \item Updated cmdstanr version check to require version 0.9.0 or higher.
    \item Removed deprecated .sample argument handling. Cleaned up sccomp_estimate function by removing deprecated argument handling and added tests for old argument style compatibility.
    \item Commit ID: c6f2afe (tag v2.1.18)
}}

\section{News in version 2.1.17}{
\itemize{
    \item Added cache_stan_model parameter to relevant functions with updated documentation for better model caching control.
    \item Fixed vb_iterative functionality for variational inference.
    \item Comprehensive documentation improvements. Updated README and vignettes with new figures, corrected figure paths to use relative paths, removed obsolete images, and enhanced documentation clarity.
    \item Refactored README and plotting functions to enhance clarity and consistency. Updated table formatting, improved plot caption handling, and refined boxplot aesthetics.
    \item Adjusted parameter handling in plots for better visualization and consistency.
    \item Enhanced documentation for better user experience with corrected image rendering logic in RMarkdown.
    \item Between commits: e9f64e6272e466d188e64b28929450b980394d41..49574b41ea46a607c93d35263eb9b496aa352f46
}}

\section{News in version 2.1.16}{
\itemize{
    \item Major code cleanup and refactoring. Removed unused and deprecated functions from codebase and tests.
    \item Refactored data handling in multiple functions to replace deprecated as_matrix with column_to_rownames and pivot_wider for improved data manipulation.
    \item Updated import statements and enhanced data selection logic in add_formula_columns. Improved conditional handling in get_specific_annotation_columns.
    \item Enhanced NA handling. Improved tests to validate handling of NA values in various scenarios.
    \item Cache directory improvements. Refactored cache directory handling with dedicated function for cache directory retrieval. Updated global variable initialization.
    \item Enhanced comparison logic in validation functions for clarity and consistency.
    \item Fixed documentation warnings.
    \item Between commits: c369dbe0909376e1257792c85f21fc025780f0cc..e9f64e6272e466d188e64b28929450b980394d41
}}

\section{News in version 2.1.15}{
\itemize{
    \item Enhanced visualization capabilities. Major improvements to plot_2D_intervals function including addition of corrected/adjusted intercept as a new facet. Updated data processing to include corrected variability effects and adjusted facet ordering.
    \item Added regression lines to plot_2D_intervals based on prec_coeff parameters. Added calculations for intercept and slope, and updated plotting logic to display the regression line with improved aesthetics.
    \item Improved color scales in plot_1D_intervals for significance thresholds. Enhanced traceplot aesthetics in the introduction vignette.
    \item Replaced 'corrected' terminology with 'adjusted' for intercept data throughout documentation and code. Added horizontal line for the adjusted intercept facet.
    \item Documentation updates. Updated README with logo and video link. Removed outdated intro.Rmd file. Adjusted references to the package in badges and descriptions for clarity.
    \item Updated README figures to reflect recent changes in analysis results and improved plot aesthetics. Adjusted parameter handling in plot_2D_intervals to exclude intercepts from significance coloring.
    \item Data handling refactoring. Replaced deprecated as_matrix with column_to_rownames and pivot_wider for improved data manipulation across multiple functions.
    \item Added tests to verify the inclusion of the regression line in the generated plots. Enhanced tests to validate handling of NA values in various scenarios.
    \item Between commits: ae4c9a67064c119253aaf176513d2a9dcd0bf163..493b7ebbb6d2855fdee68f9a9458937ee0b7e43c
}}

\section{News in version 2.1.14, Bioconductor 3.22 Release}{
\itemize{
    \item Historical development note: this section was drafted during development, but the sum-to-zero Stan refactor and related cmdstanr updates were released in \code{v2.1.18}. See the \code{2.1.18} section for the release-level changelog.
    \item Between commits: 4c1b7541c18ad60806481e8d5d5fb97cac80fd9a..ae4c9a67064c119253aaf176513d2a9dcd0bf163
}}

\section{News in version 2.1.13}{
\itemize{
    \item Improved error handling in cmdstanr installation. Refactored error handling in check_and_install_cmdstanr function for better user experience.
    \item Commit ID: 4c1b7541c18ad60806481e8d5d5fb97cac80fd9a
}}

\section{News in version 2.1.12, Bioconductor 3.22 Release}{
\itemize{
    \item Completely removed the deprecated old framework (methods_OLD_framework), including all its functions and files.
    \item The function \code{sccomp_remove_unwanted_variation} is still present as it is a recent deprecation.
    \item Commit ID: f7df6ce1241bfc593b1a30a9559c8d8970835177
}}

\section{News in version 2.1.11}{
\itemize{
    \item Introduced create_multipanel_theme function for creating consistent multi-panel plot themes.
    \item Enhanced convergence metrics for random effects. Added convergence checking on random effects and comprehensive tests for convergence metrics in both fixed and random effects models.
    \item Improved plotting functionality. Enhanced plotting functions with significance_statistic parameter for flexible significance testing display. Added show_fdr_message parameter for better control over FDR messaging in visualizations.
    \item Documentation improvements. Updated introduction vignette with mixed linear models examples.
    \item Refactored tests for replicate_data to properly handle X_random_effect_unseen scenarios.
    \item Fixed tests and documentation for improved clarity and accuracy.
    \item Between commits: 4e21d30a21ef887d9a10b5d11904237951941370..a98d9ffb4c94b70149b63fe541679fb64d6ac3e9
}}

\section{News in version 2.1.10}{
\itemize{
    \item Enhanced sccomp_predict and summary_to_tibble functions to support robust statistics for more reliable predictions.
    \item Bug fixes. Fixed issues with unmodelled random effect combinations. Fixed design matrix with rownames for proper data handling.
    \item Function deprecation. Deprecated sccomp_remove_unwanted_variation function in favor of sccomp_remove_unwanted_effects for clearer terminology. Added comprehensive tests to ensure deprecation warning and result consistency between the two functions.
    \item Updated documentation with new Rd file for sccomp_remove_unwanted_effects and clarified usage examples.
    \item Removed redundant import of percent-dollar-percent from magrittr in NAMESPACE file for clarity and consistency.
    \item Solved CHECK issues for better package compliance.
    \item Between commits: f1005dde0020b0dce98dc00c13249ac0134770d3..4e21d30a21ef887d9a10b5d11904237951941370
}}

\section{News in version 2.1.0}{
\itemize{
    \item Bioconductor 3.21 Development Release. Version bumped for development following creation of RELEASE_3_21 branch.
    \item Commit ID: c8b900dc8d9498f9577514380d1d53f220b1f487
}}

\section{News in version 2.0.0}{
\itemize{
    \item Bioconductor 3.21 Release. Major version milestone for Bioconductor 3.21 release branch creation.
    \item Commit ID: a4668822705280dfc67d029e9b1faadfe504ca00
}}

\section{News in version 1.99.15}{
\itemize{
    \item Fixed parallel chains for pathfinder inference method. Improved pathfinder algorithm to properly support parallel chain execution for faster and more reliable inference.
    \item Commit ID: 505abc244e81bcc146284c3c464f15b0f273ac10
}}

\section{News in version 1.7.14}{
\itemize{
    \item Upgraded pathfinder with support for multiple chains. Enhanced the pathfinder variational inference method to allow for multiple chains, improving robustness and convergence assessment.
    \item Commit ID: db009538ee645febf33ff883c09b9a29daf5ab62
}}

\section{News in version 1.7.10}{
\itemize{
    \item **Major feature: Added pathfinder as an inference method.** Introduced pathfinder, a fast variational inference algorithm, as an alternative to HMC and variational Bayes. Pathfinder provides a good balance between speed and accuracy, offering faster inference than full HMC while maintaining better accuracy than traditional variational Bayes. Modified inference_method argument to support "hmc", "vb", and "pathfinder" options.
    \item Tweaked pathfinder algorithm parameters for improved performance and stability.
    \item Commit ID: 0018ea1759c29ef682dfc39d62158cdce57a0101 (initial), f77c9cd14fe69ff0cc8f62902904aedbe615f3c9 (tweaks)
}}

\section{News in version 1.7.4, Bioconductor 3.19 Release}{
\itemize{
    \item Single-cell transcriptomics allows the unbiased characterisation of the cellular composition of tissues. The cellular composition can be compared between biological or clinical conditions to identify potential cellular drivers. This strategy has been critical to unveil drivers of immune response in cancer and pathogen infection from single-cell data. Developing a robust statistical method for differential composition analyses from single-cell data is crucial for driving discoveries. The compositional data from single-cell experiments has four main properties. The data is in count form; counts underlie inversely correlated proportions that sum to one; larger cell groups are more variable across samples than small groups; real-world data is rich in outlier observation. A model that covers more than two of these properties is currently lacking. Here, we present a robust and outlier-aware method for testing differential tissue composition from single-cell data. This model can also transfer knowledge from a large set of integrated datasets to increase accuracy further. We present how this model can be applied to identify novel compositional and heterogeneity changes in existing studies.
    \item Commit ID: 1e0de5b229ddd9e95214a3097ff7650eb8bdfff4
}}

\section{News in version 1.0.0, Bioconductor 3.14 Release}{
\itemize{
    \item Introduction of a new modular, tidy framework. This modularise estimation |> outlier exclusion |> hypothesis testing |> visualisation |> simulation(). New functionalities have also been added such as, removal of unwanted variation.
    \item Commit ID: dcc1b2624aaba990b882ed9a2c0e5142bc9aa037
}}


