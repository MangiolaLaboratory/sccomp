#' sccomp_replicate
#'
#' @description This function replicates counts from a real-world dataset.
#'
#' @param fit The result of sccomp_estimate.
#' @param formula_composition A formula. The formula describing the model for differential abundance, for example ~treatment. This formula can be a sub-formula of your estimated model; in this case all other factor will be factored out.
#' @param formula_variability A formula. The formula describing the model for differential variability, for example ~treatment. In most cases, if differentially variability is of interest, the formula should only include the factor of interest as a large anount of data is needed to define variability depending to each factors. This formula can be a sub-formula of your estimated model; in this case all other factor will be factored out.
#' @param number_of_draws An integer. How may copies of the data you want to draw from the model joint posterior distribution.
#' @param mcmc_seed An integer. Used for Markov-chain Monte Carlo reproducibility. By default a random number is sampled from 1 to 999999. This itself can be controlled by set.seed()
#' @param cache_stan_model A character string specifying the cache directory for compiled Stan models. 
#'                        The sccomp version will be automatically appended to ensure version isolation.
#'                        Default is `sccomp_stan_models_cache_dir` which points to `~/.sccomp_models`.
#'
#' @return A tibble `tbl` with cell_group-wise statistics
#'
#' @return A tibble (`tbl`), with the following columns:
#' \itemize{
#'   \item \strong{cell_group} - A character column representing the cell group being tested.
#'   \item \strong{sample} - A factor column representing the sample name from which data was generated.
#'   \item \strong{generated_proportions} - A numeric column representing the proportions generated from the model.
#'   \item \strong{generated_counts} - An integer column representing the counts generated from the model.
#'   \item \strong{replicate} - An integer column representing the replicate number, where each row corresponds to a different replicate of the data.
#' }
#'
#' @references
#' S. Mangiola, A.J. Roth-Schulze, M. Trussart, E. Zozaya-Valdés, M. Ma, Z. Gao, A.F. Rubin, T.P. Speed, H. Shim, & A.T. Papenfuss, sccomp: Robust differential composition and variability analysis for single-cell data, Proc. Natl. Acad. Sci. U.S.A. 120 (33) e2203828120, https://doi.org/10.1073/pnas.2203828120 (2023).
#'
#' @importFrom tibble deframe
#' @importFrom tibble column_to_rownames
#' @export
#'
#' @examples
#'
#' print("cmdstanr is needed to run this example.")
#' # Note: Before running the example, ensure that the 'cmdstanr' package is installed:
#' # install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev/", getOption("repos")))
#'
#' \donttest{
#'   if (instantiate::stan_cmdstan_exists() && .Platform$OS.type == "unix") {
#'     data("counts_obj")
#'
#'     sccomp_estimate(
#'       counts_obj,
#'       ~ type, ~1, "sample", "cell_group", "count",
#'       cores = 1
#'     ) |>
#'     sccomp_replicate()
#'   }
#' }
sccomp_replicate <- function(fit,
                             formula_composition = NULL,
                             formula_variability = NULL,
                             number_of_draws = 1,
                             mcmc_seed = sample_seed(),
                             cache_stan_model = sccomp_stan_models_cache_dir) {
  
  # Run the function
  check_and_install_cmdstanr()
  
  UseMethod("sccomp_replicate", fit)
}

#' @export
#'
sccomp_replicate.sccomp_tbl = function(fit,
                                       formula_composition = NULL,
                                       formula_variability = NULL,
                                       number_of_draws = 1,
                                       mcmc_seed = sample_seed(),
                                       cache_stan_model = sccomp_stan_models_cache_dir){
  
  .sample = attr(fit, ".sample")
  .cell_group = attr(fit, ".cell_group")
  
  sample_names =
    fit |>
    attr("count_data") |>
    distinct(!!.sample) |> 
    pull(!!.sample)
  
  rng =
    replicate_data(
      fit,
      formula_composition = formula_composition,
      formula_variability = formula_variability,
      number_of_draws = number_of_draws,
      mcmc_seed = mcmc_seed,
      cache_stan_model = cache_stan_model
    )
  
  model_input = attr(fit, "model_input")
  
  # mean generated
  rng |>
    
    # Parse
    parse_generated_quantities(number_of_draws = number_of_draws) |>
    
    # Get sample name
    nest(data = -N) |>
    arrange(N) |>
    mutate(!!.sample := sample_names) |>
    unnest(data) |>
    
    # get cell type name
    nest(data = -M) |>
    mutate(!!.cell_group := colnames(model_input$y)) |>
    unnest(data) |>
    
    select(-N, -M) |>
    select(!!.cell_group, !!.sample, everything())
  
}


#' Prepare data for replicate_data function
#' 
#' @description
#' Internal function that prepares the data for the replicate_data function. It handles:
#' - Data validation and preprocessing
#' - Design matrix creation
#' - Random effects handling
#' - Unseen group handling
#' 
#' @param X Original design matrix
#' @param Xa Original variability design matrix
#' @param N Original number of samples
#' @param intercept_in_design Whether intercept is in design
#' @param X_random_effect_slots Length-5 list of original random-effect design
#'   matrices (one per slot). Empty slots are zero-column matrices.
#' @param .sample Quosure for the sample identifier column
#' @param .cell_group Quosure for the cell group column
#' @param .count Quosure for the count column
#' @param formula_composition Formula for the composition model
#' @param formula_variability Formula for the variability model
#' @param new_data New data to generate predictions for. If NULL, uses the original data
#' @param original_count_data Original count data from the model
#' @param smooth_results Optional named list of smooth-term metadata captured
#'   at fit time. In the standard call path this is read from
#'   `get_smooth_results(.data)` (an attribute on `model_input`, not Stan data).
#'   Contains
#'   `smooth_specs`, the `mgcv::smoothCon()` objects used to evaluate bases at
#'   `new_data`; `smooth_re_objs`, the parallel `mgcv::smooth2random()` results
#'   used to recover the fitted `Xf` / `Xr` parameterisation; and
#'   `smooth_labels`, the original term labels used to name generated smooth
#'   columns so they match the fit-time design. `NULL` when the composition
#'   formula has no smooths.
#' 
#' @return A list containing:
#' - model_input: The prepared model input data
#' - X_which: Indices for the composition design matrix
#' - XA_which: Indices for the variability design matrix
#' - X_random_effect_which_1..5: per-slot indices into the original RE design matrix
#' - create_intercept: Boolean indicating if intercept should be created
#' 
#' @importFrom purrr map_dbl
#' @noRd
prepare_replicate_data = function(X,
                                  Xa,
                                  N,
                                  intercept_in_design,
                                  X_random_effect_slots,
                                  .sample,
                                  .cell_group,
                                  .count,
                                  formula_composition,
                                  original_formula_composition,
                                  formula_variability,
                                  new_data = NULL,
                                  original_count_data,
                                  smooth_results = NULL) {
  
  
  .sample = enquo(.sample)
  .count = enquo(.count)
  
  # New data
  if(new_data |> is.null())
    new_data = original_count_data 
  
  # Check that original_count_data dont have duplicated sample names
  if(original_count_data |> count(!!.sample) |> pull(n) |> max() > 1)
    stop("sccomp says: your original_count_data has duplicated sample names. Please ensure that the sample names are unique.") 
  
  # Check that new_data dont have duplicated sample names
  if(new_data |> count(!!.sample) |> pull(n) |> max() > 1)
    stop("sccomp says: your new_data has duplicated sample names. Please ensure that the sample names are unique.") 
  
  
  # If seurat
  else if(methods::is(new_data, "Seurat")) new_data = new_data[[]]
  
  # Check if the input new data is not suitable
  if(!parse_formula(formula_composition) %in% colnames(new_data) |> all())
    stop("sccomp says: your `new_data` might be malformed. It might have the covariate columns with multiple values for some element of the \"%s\" column. As a generic example, a sample identifier (\"Sample_123\") might be associated with multiple treatment values, or age values.")
  
  # Match factors with old data
  nrow_new_data = nrow(new_data)
  
  new_exposure = new_data |>
    nest(data = -!!.sample) |>
    mutate(exposure = map_dbl(
      data,
      ~{
        if (quo_name(.count) %in% colnames(.x)) .x |> pull(!!.count) |> sum()
        else 5000
      })) |>
    select(!!.sample, exposure) |>
    deframe() |>
    as.array()
  
  # The fitted rows are the reference for the covariate level sets and for the
  # continuous centre and scale. They are deliberately not bound onto
  # `new_data`: every design below is built from the requested rows alone, one
  # row in and one row out, so nothing has to be recovered by position
  # afterwards.
  old_data = original_count_data
  
  new_data = new_data |> as_tibble()
  
  # This has to run before the levels are declared, because afterwards an
  # unrecognised value has already become NA and would pass unnoticed.
  # check that for each column of the old data. The new data has values that are found in the old data, omit NA , ignore !!.sample column
  map(
    old_data |>
      # Just apply to categorical
      select(where(~ is.factor(.x) || is.character(.x))) |>
      names() |>
      setdiff(quo_name(.sample)),
    ~ if (any(!new_data[[.x]][!is.na(new_data[[.x]])] %in% old_data[[.x]])) {
      stop(
        paste(
          "sccomp says: The values for column `",.x,"` in the new data must be among the factor levels in the original data. Please ensure that the factor levels are consistent between the two datasets."
        )
      )
    }
  )
  
  new_data = new_data |> declare_fitted_levels(old_data, exclude = quo_name(.sample))
  
  # One z-score for the whole prediction, centred and scaled on the fitted
  # rows. Done before the smooths are stripped so `s(age)` and `~ age` see the
  # same numbers, and it is the only scaling step: `get_design_matrix()` takes
  # its input as already scaled.
  new_data = new_data |>
    scale_numeric_covariates(
      formula_numeric_variables(formula_composition, formula_variability),
      reference = old_data
    )
  
  # Which smooths the caller asked for, read before they are stripped. A
  # sub-formula selects among the fitted smooths the same way it selects among
  # the `(... | g)` clauses: the ones it leaves out are set to zero rather than
  # silently rebuilt. Naming none of them drops them all, which is how a
  # parametric-only sub-formula stays parametric.
  smooth_keep_labels = formula_smooth_labels(formula_composition)

  # Smooth columns are evaluated separately via PredictMat below; keep the
  # random-effect clauses so the later RE parsing still sees the same formula.
  formula_composition = strip_smooth_terms(formula_composition)
  
  new_X =
    new_data |>
    get_design_matrix(
      # Drop random intercept
      formula_composition |>
        strip_random_effect_terms() |>
        as.character() |>
        paste(collapse="") |>
        as.formula(),
      !!.sample, 
      accept_NA_as_average_effect = TRUE
    )
  
  # Remove columns that are not in the original design matrix
  new_X = new_X[, colnames(new_X) %in% colnames(X), drop = FALSE]
  
  # Evaluate any smooth bases on the replicate rows and merge the resulting
  # design pieces (unpenalised columns appended to `new_X`, one RE slot per
  # penalised block) using the fit-time `smoothCon` / `smooth2random` objects.
  smooth_design = build_smooth_replicate_design(
    parametric_X   = new_X,
    new_data       = new_data,
    smooth_results = smooth_results,
    keep_labels    = smooth_keep_labels
  )
  new_X                  = smooth_design$new_X
  smooth_replicate_slots = smooth_design$smooth_replicate_slots
  
  # Check that all effect combination were present when the model was fitted
  check_missing_parameters(
    new_X |> colnames(), 
    X |> colnames()
  ) 
  
  X_which =
    colnames(new_X) |>
    match(colnames(X)) |>
    stats::na.omit() |>
    as.array()
  
  # Variability
  new_Xa =
    new_data |>
    get_design_matrix(
      # Drop random intercept
      formula_variability |>
        strip_random_effect_terms() |>
        as.character() |>
        paste(collapse="") |>
        as.formula(),
      !!.sample, 
      accept_NA_as_average_effect = TRUE
    )
  
  # Remove columns that are not in the original design matrix
  new_Xa = new_Xa[, colnames(new_Xa) %in% colnames(Xa), drop = FALSE]
  
  XA_which =
    colnames(new_Xa) |>
    match(colnames(Xa)) |>
    stats::na.omit() |>
    as.array()
  
  # If I want to replicate data with intercept and I don't have intercept in my fit
  create_intercept =
    !intercept_in_design &
    "(Intercept)" %in% colnames(new_X)
  if(create_intercept) warning("sccomp says: your estimated model is intercept free, while your desired replicated data do have an intercept term. The intercept estimate will be calculated averaging your first factor in your formula ~ 0 + <factor>. If you don't know the meaning of this warning, this is likely undesired, and please reconsider your formula for replicate_data()")
  
  # Original grouping (one entry per RE clause in the original formula)
  original_grouping_names = original_formula_composition |>
    formula_to_random_effect_formulae() |>
    pull(grouping)
  
  # Parse the (possibly new) composition formula to find RE clauses in new_data
  random_effect_elements = parse_formula_random_effect(formula_composition)
  random_effect_grouping =
    formula_composition |>
    formula_to_random_effect_formulae() |>
    mutate(design = map2(
      formula, grouping,
      ~ get_random_effect_design3(new_data, .x, .y, !!.sample,
                                  accept_NA_as_average_effect = TRUE)
    ))
  
  # ----------------------------------------------------------------------
  # Build the per-slot replicate design matrices.
  #
  # For each of the 5 slots: if the slot was active in the original fit
  # (original_grouping_names[k] exists) and the new formula references it,
  # build a new design matrix restricted to the columns the model saw, and
  # an index vector mapping new columns back to those of the original matrix.
  # Otherwise emit an empty placeholder.
  # ----------------------------------------------------------------------
  empty_mat_new   = matrix(rep(0, nrow_new_data))[, 0, drop = FALSE]
  empty_which_new = array()[0]
  
  build_replicate_slot = function(slot_idx) {
    grouping_for_slot = original_grouping_names[slot_idx]   # NA if slot wasn't used originally
    X_original_slot   = X_random_effect_slots[[slot_idx]]
    
    slot_is_active = !is.na(grouping_for_slot) &&
      any(random_effect_grouping$grouping %in% grouping_for_slot)
    
    if (!slot_is_active) {
      return(list(
        X        = empty_mat_new,
        X_unseen = empty_mat_new,
        which    = empty_which_new
      ))
    }
    
    # One slot per random-effect clause, so several slots can share the same
    # grouping variable, e.g. `(1 + sex | tissue) + (0 + ethnicity | tissue)`.
    # Pooling every clause on this grouping and then keeping only the columns
    # this slot was fitted with resolves each slot to its own clause; reading a
    # single clause instead would leave the later slots with no columns, which
    # silently drops their random effects from the prediction.
    slot_design_long = random_effect_grouping |>
      filter(grouping == grouping_for_slot) |>
      pull(design) |>
      map(~ .x |> select(!!.sample, group___label, value)) |>
      bind_rows() |>
      # Combinations not present in the original fit have no parameters
      filter(group___label %in% colnames(X_original_slot)) |>
      distinct(!!.sample, group___label, .keep_all = TRUE)
    
    # Joining onto the full sample list keeps one row per sample of `new_data`,
    # in the order of `new_data`. A sample contributes no row above when its
    # grouping level was never fitted, or when `new_data` leaves the grouping
    # column empty; without the join it would drop out of the design entirely
    # and shift every subsequent sample onto the wrong row.
    X_new = new_data |>
      distinct(!!.sample) |>
      left_join(
        slot_design_long |>
          pivot_wider(names_from = group___label, values_from = value),
        by = quo_name(.sample)
      ) |>
      mutate(across(everything(), ~ .x |> replace_na(0))) |>
      column_to_rownames(quo_name(.sample))
    
    # Keep every column the slot was fitted with, zero where no requested row
    # sits at that level. Such a column contributes nothing either way, but
    # dropping it changes the width of the slot, and a slot that narrows to zero
    # columns is a needless edge case to hand to Stan. This happens whenever the
    # grouping column of `new_data` is left empty.
    missing_fitted_columns = setdiff(colnames(X_original_slot), colnames(X_new))
    if (length(missing_fitted_columns) > 0)
      X_new[missing_fitted_columns] = 0
    
    is_NA_col = str_detect(colnames(X_new), "___NA$")
    X_new_unseen = X_new[,  is_NA_col, drop = FALSE]
    X_new        = X_new[, !is_NA_col, drop = FALSE]
    
    check_missing_parameters(colnames(X_new), colnames(X_original_slot))
    
    which_idx = colnames(X_new) |>
      match(colnames(X_original_slot)) |>
      as.array()
    
    list(X = X_new, X_unseen = X_new_unseen, which = which_idx)
  }
  
  replicate_slots = map(seq_len(N_RE_SLOTS), build_replicate_slot)
  
  # Append smooth-derived replicate slots (one per penalised block of the
  # fitted smooths). They occupy whichever slots come after the explicit RE
  # clauses, mirroring the slot ordering used at fit time. `n_explicit_re`
  # comes from the *original* formula, so the offset does not move when the
  # prediction sub-formula drops RE clauses.
  if (length(smooth_replicate_slots) > 0) {
    n_explicit_re = length(original_grouping_names)
    n_smooth      = length(smooth_replicate_slots)
    n_used        = n_explicit_re + n_smooth
    if (n_used > N_RE_SLOTS) {
      stop(sprintf(
        "sccomp says: the replicate model needs %d RE slot(s) but only %d are available.",
        n_used, N_RE_SLOTS
      ))
    }
    # Replace placeholder slots `[n_explicit_re + 1 .. n_used]` with smooths.
    # A NULL entry is a smooth the sub-formula dropped: its slot keeps the
    # empty placeholder built above, which is what zeroes that effect.
    for (k in seq_len(n_smooth)) {
      if (is.null(smooth_replicate_slots[[k]])) next
      replicate_slots[[n_explicit_re + k]] = smooth_replicate_slots[[k]]
    }
  }
  
  # setup default unknown_grouping variable for generated quantities
  unknown_grouping = rep(0L, N_RE_SLOTS)
  
  list(
    X        = new_X,
    Xa       = new_Xa,
    N        = nrow_new_data,
    exposure = new_exposure,
    
    # Per-slot design + unseen-column matrices + index vectors
    X_random_effect_1 = replicate_slots[[1]]$X,
    X_random_effect_2 = replicate_slots[[2]]$X,
    X_random_effect_3 = replicate_slots[[3]]$X,
    X_random_effect_4 = replicate_slots[[4]]$X,
    X_random_effect_5 = replicate_slots[[5]]$X,
    X_random_effect_6 = replicate_slots[[6]]$X,
    
    X_random_effect_1_unseen = replicate_slots[[1]]$X_unseen,
    X_random_effect_2_unseen = replicate_slots[[2]]$X_unseen,
    X_random_effect_3_unseen = replicate_slots[[3]]$X_unseen,
    X_random_effect_4_unseen = replicate_slots[[4]]$X_unseen,
    X_random_effect_5_unseen = replicate_slots[[5]]$X_unseen,
    X_random_effect_6_unseen = replicate_slots[[6]]$X_unseen,
    
    X_random_effect_which_1 = replicate_slots[[1]]$which,
    X_random_effect_which_2 = replicate_slots[[2]]$which,
    X_random_effect_which_3 = replicate_slots[[3]]$which,
    X_random_effect_which_4 = replicate_slots[[4]]$which,
    X_random_effect_which_5 = replicate_slots[[5]]$which,
    X_random_effect_which_6 = replicate_slots[[6]]$which,
    
    ncol_X_random_eff_new    = map_int(replicate_slots, ~ ncol(.x$X)),
    ncol_X_random_eff_unseen = map_int(replicate_slots, ~ ncol(.x$X_unseen)),
    unknown_grouping         = unknown_grouping,
    
    X_which          = X_which,
    XA_which         = XA_which,
    create_intercept = create_intercept
  )
  
}

#' Generate replicated data from a fitted sccomp model
#' 
#' @description
#' This function generates replicated data from a fitted sccomp model. It can be used to:
#' - Generate predictions for new data
#' - Simulate data from the fitted model
#' - Generate posterior predictive samples
#' 
#' @param .data A sccomp model object
#' @param formula_composition Formula for the composition model. If NULL, uses the formula from .data
#' @param formula_variability Formula for the variability model. If NULL, uses the formula from .data
#' @param new_data New data to generate predictions for. If NULL, uses the original data
#' @param number_of_draws Number of posterior draws to use for generation
#' @param mcmc_seed Random seed for reproducibility
#' @param cores Number of CPU cores to use
#' 
#' @return A cmdstanr model object containing the generated quantities
#' 
#' @examples
#' # Generate predictions for new data
#' replicate_data(fitted_model, new_data = new_samples)
#' 
#' # Generate 1000 posterior predictive samples
#' replicate_data(fitted_model, number_of_draws = 1000)
#' 
#' @noRd
replicate_data = function(.data,
                          formula_composition = NULL,
                          formula_variability = NULL,
                          new_data = NULL,
                          number_of_draws = 1,
                          mcmc_seed = sample(1e5, 1),
                          cores = detectCores(),
                          cache_stan_model = sccomp_stan_models_cache_dir){
  
  # Extract required components from .data
  .sample = attr(.data, ".sample")
  .cell_group = attr(.data, ".cell_group")
  .count = attr(.data, ".count")
  
  # Get formulas if not provided
  if(is.null(formula_composition)) formula_composition = attr(.data, "formula_composition")
  if(is.null(formula_variability)) formula_variability = attr(.data, "formula_variability")
  
  # create model input 
  model_input = attr(.data, "model_input")
  
  # Prepare data - pass the per-slot original RE design matrices as a list
  prepared_data = prepare_replicate_data(
    X = model_input$X,
    Xa = model_input$Xa,
    N = model_input$N,
    intercept_in_design = model_input$intercept_in_design,
    X_random_effect_slots = lapply(seq_len(N_RE_SLOTS), function(k)
      model_input[[paste0("X_random_effect_", k)]]),
    .sample = !!.sample,
    .cell_group = !!.cell_group,
    .count = !!.count,
    formula_composition = formula_composition,
    original_formula_composition = .data |> attr("formula_composition"),
    formula_variability = formula_variability,
    new_data = new_data,
    original_count_data =
      .data |>
      attr("count_data") |>
      .subset(!!.sample),
    smooth_results = get_smooth_results(.data)
  )
  
  # Original input
  model_input$X_original = model_input$X
  model_input$N_original = model_input$N
  
  # New input
  model_input$X        = prepared_data$X
  model_input$Xa       = prepared_data$Xa
  model_input$N        = prepared_data$N
  model_input$exposure = prepared_data$exposure
  
  # Per-slot RE design + unseen + which-indices
  for (k in seq_len(N_RE_SLOTS)) {
    model_input[[paste0("X_random_effect_", k)]]            = prepared_data[[paste0("X_random_effect_", k)]]
    model_input[[paste0("X_random_effect_", k, "_unseen")]] = prepared_data[[paste0("X_random_effect_", k, "_unseen")]]
    model_input[[paste0("X_random_effect_which_", k)]]      = prepared_data[[paste0("X_random_effect_which_", k)]]
  }
  model_input$ncol_X_random_eff_new    = prepared_data$ncol_X_random_eff_new
  model_input$ncol_X_random_eff_unseen = prepared_data$ncol_X_random_eff_unseen
  model_input$unknown_grouping         = prepared_data$unknown_grouping
  
  # Subset of coefficients
  model_input$length_X_which  = length(prepared_data$X_which)
  model_input$length_XA_which = length(prepared_data$XA_which)
  model_input$X_which         = prepared_data$X_which
  model_input$XA_which        = prepared_data$XA_which
  
  # One which-index length per random-effect slot
  model_input$length_X_random_effect_which =
    map_int(seq_len(N_RE_SLOTS), ~ length(prepared_data[[paste0("X_random_effect_which_", .x)]]))
  
  # Should I create an intercept for generate quantities?
  model_input$create_intercept = prepared_data$create_intercept
  
  number_of_draws_in_the_fit = attr(.data, "fit") |>  get_output_samples()
  
  # To avoid error in case of a NULL posterior sample
  number_of_draws = min(number_of_draws, number_of_draws_in_the_fit)
  
  # Load model
  mod_rng = load_model("glm_multi_beta_binomial_generate_data", threads = cores, cache_dir = cache_stan_model)

  fit_obj <- attr(.data, "fit")
  # For generate_quantities we must pass a fitted-parameter set that matches the
  # target Stan model's parameter block. Formula-level slicing (like sccomp_test)
  # can trigger "Mismatch between model and fitted_parameters csv file".
  # Therefore, we load all model parameters, but still avoid transformed/generated
  # quantities to reduce memory compared with fit$draws(format = "matrix").
  parameter_variables <- fit_obj$metadata()$model_params
  draws_matrix <- if (!is.null(parameter_variables) && length(parameter_variables) > 0) {
    fit_obj$draws(variables = parameter_variables, format = "matrix")
  } else {
    fit_obj$draws(format = "matrix")
  }
  
  if(number_of_draws > nrow(draws_matrix)) {
    number_of_draws <- nrow(draws_matrix)
  }
  
  draws_matrix <- draws_matrix[sample(seq_len(nrow(draws_matrix)), size=number_of_draws),, drop=FALSE]

  # Generate quantities
  mod_rng |> sample_safe(
    generate_quantities_fx,
    draws_matrix,
    data = model_input[names(mod_rng$variables()$data)],
    seed = mcmc_seed, 
    threads_per_chain = 1
  )
}

#' @keywords internal
#' @noRd
#'
parse_generated_quantities = function(rng, number_of_draws = 1){
  
  # Define the variables as NULL to avoid CRAN NOTES
  .draw <- NULL
  N <- NULL
  .value <- NULL
  generated_counts <- NULL
  M <- NULL
  generated_proportions <- NULL
  
  draws_to_tibble_x_y(rng, "counts", "N", "M", number_of_draws) |>
    with_groups(c(.draw, N), ~ .x |> mutate(generated_proportions = .value/max(1, sum(.value)))) |>
    filter(.draw<= number_of_draws) |>
    rename(generated_counts = .value, replicate = .draw) |>
    mutate(generated_counts = as.integer(generated_counts)) |>
    select(M, N, generated_proportions, generated_counts, replicate)
  
}

#' Declare the fitted covariate levels on new data
#'
#' @description
#' `model.matrix()` reads its columns off `levels()`, not off the values it is
#' given, so a covariate level that the requested rows happen not to contain
#' still needs to be declared or its column silently disappears from the design.
#' A character column is factored by observed value, which is why the level set
#' has to come from the fitted rows rather than from `new_data`.
#'
#' Declaring the levels here is what lets the design be built from `new_data`
#' alone. Binding the fitted rows on and slicing them back off afterwards would
#' have the same effect on the level set, but it makes every row of the result
#' positional.
#'
#' @param new_data A data frame whose covariate columns are to be declared
#' @param old_data The fitted rows, supplying the level set
#' @param exclude Columns to leave untouched, typically the sample identifier,
#'   whose values are by design absent from `old_data`
#'
#' @return `new_data`, with its categorical covariates as factors whose levels
#'   are those of `old_data`
#' @noRd
declare_fitted_levels <- function(new_data, old_data, exclude = character()) {
  if (!is.data.frame(new_data) || !is.data.frame(old_data)) {
    stop("Both new_data and old_data must be data frames")
  }

  categorical <-
    old_data |>
    select(where(~ is.factor(.x) || is.character(.x))) |>
    colnames() |>
    setdiff(exclude) |>
    intersect(colnames(new_data))

  for (column in categorical) {
    reference_values <- old_data[[column]]

    # A factor keeps the order it was fitted with, since that order decides
    # which level is the reference and therefore what the fitted columns are
    # called. A character has no declared order, so it takes the same sorted
    # order `model.matrix()` would have given it.
    reference_levels <-
      if (is.factor(reference_values)) levels(reference_values)
      else sort(unique(as.character(reference_values)))

    new_data[[column]] <- factor(as.character(new_data[[column]]), levels = reference_levels)
  }

  new_data
}

#' Get Output Samples from a Stan Fit Object
#'
#' This function retrieves the number of output samples from a Stan fit object, 
#' supporting different methods (MHC and Variational) based on the available data within the object.
#'
#' @param fit A `stanfit` object, which is the result of fitting a model via Stan.
#' @return The number of output samples used in the Stan model. 
#'         Returns from MHC if available, otherwise from Variational inference.
#' @examples
#' # Assuming 'fit' is a stanfit object obtained from running a Stan model
#' print("samples_count = get_output_samples(fit)")
#'
#' @noRd
#' 
get_output_samples = function(fit){
  
  # Check if the output_samples field is present in the metadata of the fit object
  # This is generally available when the model is fit using MHC (Markov chain Monte Carlo)
  if(!is.null(fit$metadata()$output_samples)) {
    # Return the output_samples from the metadata
    fit$metadata()$output_samples
  }
  
  # If the output_samples field is not present, check for iter_sampling
  # This occurs typically when the model is fit using Variational inference methods
  else if(!is.null(fit$metadata()$iter_sampling)) {
    # Return the iter_sampling from the metadata
    fit$metadata()$iter_sampling
  }
  else
    fit$metadata()$num_psis_draws
}