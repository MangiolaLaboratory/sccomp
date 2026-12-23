# Define global variable
# sccomp_stan_models_cache_dir = file.path(path.expand("~"), ".sccomp_models", packageVersion("sccomp"))



# Define global variable (without version - version will be added in load_model when needed)
#' Default cache directory for Stan models
#' 
#' A global variable that defines the default cache directory for Stan models used by the sccomp package.
#' This directory is used to store compiled Stan models to avoid recompilation on subsequent runs.
#' 
#' @details
#' The cache directory is set to \code{~/.sccomp_models} by default. This location is used by
#' various sccomp functions to store and retrieve compiled Stan models, improving performance
#' by avoiding unnecessary recompilation of models that have already been compiled.
#' 
#' Users can override this default by specifying a different cache directory in function calls
#' that accept a \code{cache_stan_model} parameter.
#' 
#' @return A character string containing the path to the default cache directory.
#' 
#' @examples
#' # View the default cache directory
#' sccomp_stan_models_cache_dir
#' 
#' # Use a custom cache directory in a function call
#' # sccomp_estimate(data, cache_stan_model = "/path/to/custom/cache")
#' 
#' @seealso
#' \code{\link{sccomp_estimate}}, \code{\link{sccomp_replicate}}, \code{\link{clear_stan_model_cache}}
#' 
#' @export
sccomp_stan_models_cache_dir = file.path(path.expand("~"), ".sccomp_models")

#' Number of random-effect slots in the Stan models
#'
#' The Stan models declare a fixed number of uniform random-effect "slots".
#' Every explicit `(... | group)` clause takes one slot, and every penalised
#' basis block of a smooth takes one more (a multi-penalty smooth such as
#' `t2()` or `bs = "fs"` contributes several blocks).
#'
#' To change this number, add a matching slot block to
#' `inst/stan/glm_multi_beta_binomial.stan` and
#' `inst/stan/glm_multi_beta_binomial_generate_data.stan`, bump the `array[n]`
#' lengths there, and update this constant.
#'
#' @keywords internal
#' @noRd
N_RE_SLOTS = 6L

#' Add attribute to abject
#'
#' @keywords internal
#' @noRd
#'
#'
#' @param var A tibble
#' @param attribute An object
#' @param name A character name of the attribute
#'
#' @return A tibble with an additional attribute
add_attr = function(var, attribute, name) {
  attr(var, name) <- attribute
  var
}

#' Ensure optional CRAN packages are installed (lazy dependency pattern)
#'
#' Used for features that need extra packages (e.g. `mgcv` for smooth terms)
#' without listing them in `Imports:`. Mirrors the tidybulk pattern:
#' `rlang::check_installed()` with a non-interactive install action.
#'
#' @param packages Character vector of package names.
#' @keywords internal
#' @noRd
check_and_install_packages <- function(packages) {
  rlang::check_installed(
    pkg = packages,
    action = function(...) {
      utils::install.packages(..., repos = getOption("repos"))
    }
  )
}


#' Subset results by model factor
#'
#' @param .data A sccomp results tibble
#' @param factor Optional character scalar factor name
#' @param keep_intercept Logical; keep `(Intercept)` rows when subsetting
#'
#' @return Filtered results tibble
#' @keywords internal
#' @noRd
subset_results_by_factor = function(.data, factor = NULL, keep_intercept = FALSE) {
  # Define variables to avoid CRAN NOTES
  parameter <- NULL

  if (is.null(factor)) return(.data)

  if (!is.character(factor) || length(factor) != 1 || is.na(factor)) {
    stop("sccomp says: `factor` must be a single character string.")
  }

  available_factors = .data |>
    filter(!is.na(`factor`)) |>
    distinct(`factor`) |>
    pull(`factor`)

  if (!(factor %in% available_factors)) {
    stop(
      sprintf(
        "sccomp says: factor `%s` is not among model factors: %s",
        factor,
        paste(available_factors, collapse = ", ")
      )
    )
  }

  if (keep_intercept)
    .data |>
      filter(`factor` == !!factor | parameter == "(Intercept)")
  else
    .data |>
      filter(`factor` == !!factor)
}

#' Incorporate Stan draws into fit object
#'
#' @description
#' Loads parameters (and generated quantities in the CSV) into the fit object by
#' calling \code{fit$draws()}, so CmdStanR reads chain files and caches draws in memory.
#' Needed before deleting draw CSVs (\code{portable = TRUE}) and for downstream uses
#' such as \code{fit$draws(format = "matrix")} in outlier removal.
#'
#' @param fit A cmdstanr fit object
#' @param parameters_to_load Character vector of Stan \emph{base} names (no indices), or
#'   \code{NULL} (default) to load every variable reported in \code{fit$metadata()$model_params}.
#'
#' @return The same fit object, with requested draws loaded into memory
#'
#' @keywords internal
#' @noRd
incorporate_parameters_into_fit_object = function(fit, parameters_to_load = NULL) {
  model_params <- fit$metadata()$model_params
  model_params_base <- unique(sub("(\\[.*\\])?$", "", model_params))

  parameters_present <- if (is.null(parameters_to_load)) {
    model_params_base
  } else {
    intersect(parameters_to_load, model_params_base)
  }

  if (length(parameters_present) > 0L) {
    fit$draws(variables = parameters_present, format = "draws_df")
  }

  fit
}


#' Load Stan draws into fit and write back to sccomp object
#'
#' Reads the \code{"fit"} attribute, calls \code{incorporate_parameters_into_fit_object()},
#' and assigns the modified fit back. Callers must assign the return value, e.g.
#' \code{res <- incorporate_parameters_into_sccomp_object(res)}, so the updated
#' object (and attributes) are retained.
#'
#' @param obj An object with a \code{"fit"} attribute (typically a \code{sccomp_tbl}).
#' @param parameters_to_load Passed to \code{incorporate_parameters_into_fit_object()};
#'   use \code{NULL} (default) to load all variables from the fit metadata.
#'
#' @return \code{obj} with an updated \code{"fit"} attribute.
#'
#' @keywords internal
#' @noRd
incorporate_parameters_into_sccomp_object = function(obj, parameters_to_load = NULL) {

  fit <- attr(obj, "fit")
  if (is.null(fit)) {
    stop('expected a "fit" attribute on the sccomp object', call. = FALSE)
  }
  attr(obj, "fit") <- incorporate_parameters_into_fit_object(fit, parameters_to_load)
  attr(obj, "sccomp_draws_incorporated_for_portability") <- TRUE
  obj
}


#' Formula parser
#'
#' Returns the names of data columns referenced by a formula. Random-effect
#' grouping terms (anything containing `|`) are excluded. Smooth specials
#' produced by mgcv (`s()` and `t2()`) are expanded to their underlying
#' variable names so that, e.g., `~ type + s(pseudotime, k = 5)` returns
#' `c("type", "pseudotime")` rather than the raw term label.
#'
#' @param fm A formula
#'
#' @importFrom stringr str_subset
#' @importFrom purrr map
#' @importFrom stats terms
#'
#' @return A character vector
#'
#' @keywords internal
#' @noRd
parse_formula <- function(fm) {
  stopifnot("The formula must be of the kind \"~ factors\" " = attr(terms(fm), "response") == 0)

  # `variables` attribute lists each top-level term (interactions like `a:b`
  # are not listed, which is the behaviour callers rely on). We drop the
  # `list` call-head and any `(... | g)` random-effect clauses, then expand
  # smooth wrappers (`s()`, `t2()`) to their underlying column names so
  # downstream `select(all_of(...))` resolves against real columns.
  attr(terms(fm), "variables") |>
    as.character() |>
    _[-1] |>
    str_subset("\\|", negate = TRUE) |>
    map(~ if (grepl("^(s|t2)\\(", .x)) all.vars(parse(text = .x)) else .x) |>
    unlist() |>
    as.character() |>
    unique()
}


#' Formula parser
#'
#' @param fm A formula
#'
#' @importFrom stringr str_subset
#' @importFrom stringr str_split
#' @importFrom stringr str_remove_all
#' @importFrom rlang set_names
#' @importFrom purrr map_dfr
#' @importFrom stringr str_trim
#'
#' @importFrom magrittr extract2
#'
#' @return A character vector
#'
#' @keywords internal
#' @noRd
formula_to_random_effect_formulae <- function(fm) {
  
  # Define the variables as NULL to avoid CRAN NOTES
  formula <- NULL
  
  stopifnot("The formula must be of the kind \"~ factors\" " = attr(terms(fm), "response") == 0)
  
  random_effect_elements =
    as.character(attr(terms(fm), "variables")) |>
    
    # Select random intercept part
    str_subset("\\|")
  
  if(length(random_effect_elements) > 0){
    
    random_effect_elements |>
      
      # Divide grouping from factors
      str_split("\\|") |>
      
      # Set name
      map_dfr(~ .x |> set_names(c("formula", "grouping"))) |>
      
      # Create formula
      mutate(formula = map(formula, ~ formula(glue("~ {.x}")))) |>
      mutate(grouping = grouping |> str_trim())
    
  }
  
  else
    tibble(`formula` = list(), grouping = character())
  
}

#' Format a compact preview of design-matrix parameters
#'
#' @param x A matrix-like object with column names.
#' @param max_parameters Maximum number of parameter names to display.
#'
#' @return A single character string.
#' @keywords internal
#' @noRd
format_design_matrix_preview <- function(x, max_parameters = 10L) {
  parameters <- colnames(x)
  n_parameters <- length(parameters)
  shown <- utils::head(parameters, max_parameters)
  suffix <- if (n_parameters > max_parameters) {
    sprintf(", ... (+%d more)", n_parameters - max_parameters)
  } else {
    ""
  }

  sprintf(
    "%d parameter%s: %s%s",
    n_parameters,
    if (n_parameters == 1L) "" else "s",
    paste(shown, collapse = ", "),
    suffix
  )
}


#' Report the fixed- and random-effect design matrices
#'
#' @param model_input The list returned by `data_spread_to_model_input()`.
#' @param max_parameters Maximum number of parameter names shown per matrix.
#'
#' @return `model_input`, invisibly.
#' @keywords internal
#' @noRd
message_design_matrices <- function(model_input, max_parameters = 10L) {
  lines <- c(
    "sccomp says: model design matrices",
    sprintf(
      "  composition X: %s",
      format_design_matrix_preview(model_input$X, max_parameters)
    ),
    sprintf(
      "  variability Xa: %s",
      format_design_matrix_preview(model_input$Xa, max_parameters)
    )
  )
  
  active_slots <- which(model_input$ncol_X_random_eff > 0L)
  
  if (length(active_slots) == 0L) {
    lines <- c(lines, "  random effects: none")
  } else {
    # Fits produced before the design terms were recorded still report their
    # matrices, just without the originating formula clause.
    recorded <- model_input$random_effect_design_terms
    slot_terms <- rep(NA_character_, length(model_input$ncol_X_random_eff))
    if (!is.null(recorded)) slot_terms[recorded$slot] <- recorded$term
    slot_terms[is.na(slot_terms)] <- sprintf("slot %d", which(is.na(slot_terms)))
    
    lines <- c(lines, sprintf(
      "  random effect X%d [%s]: %s",
      active_slots,
      slot_terms[active_slots],
      map_chr(
        sprintf("X_random_effect_%d", active_slots),
        ~ format_design_matrix_preview(model_input[[.x]], max_parameters)
      )
    ))
  }
  
  message(paste(lines, collapse = "\n"))
  invisible(model_input)
}


#' Formula parser
#'
#' @param fm A formula
#'
#' @importFrom stringr str_subset
#' @importFrom stringr str_split
#' @importFrom stringr str_remove_all
#' @importFrom rlang set_names
#' @importFrom purrr map_dfr
#'
#' @importFrom magrittr extract2
#'
#' @return A character vector
#'
#' @keywords internal
#' @noRd
parse_formula_random_effect <- function(fm) {
  
  # Define the variables as NULL to avoid CRAN NOTES
  formula <- NULL
  
  stopifnot("The formula must be of the kind \"~ factors\" " = attr(terms(fm), "response") == 0)
  
  random_effect_elements =
    as.character(attr(terms(fm), "variables")) |>
    
    # Select random intercept part
    str_subset("\\|")
  
  if(length(random_effect_elements) > 0){
    
    formula_to_random_effect_formulae(fm) |>
      
      # Divide factors
      mutate(factor = map(
        formula,
        ~
          # Attach intercept
          .x |>
          terms() |>
          attr("intercept") |>
          str_replace("^1$", "(Intercept)") |>
          str_subset("0", negate = TRUE) |>
          
          # Attach variables
          c(
            .x |>
              terms() |>
              attr("variables") |>
              as.character() |>
              str_split("\\+") |>
              as.character() %>%
              .[-1]
          )
      )) |>
      unnest(factor)
    
  }
  
  else
    tibble(factor = character(), grouping = character())
  
}

#' Get matrix from tibble
#'
#' @import dplyr
#'
#' @keywords internal
#' @noRd
#'
#' @import dplyr
#' @importFrom purrr as_mapper
#'
#' @param .x A tibble
#' @param .p A boolean
#' @param .f1 A function
#' @param .f2 A function
#'
#' @return A tibble
# REMOVED: ifelse_pipe function, conditional_apply function, and as_matrix function




#' draws_to_tibble_x_y
#'
#' @importFrom tidyr pivot_longer
#' @importFrom rlang :=
#'
#' @param fit A fit object
#' @param par A character vector. The parameters to extract.
#' @param x A character. The first index.
#' @param y A character. The first index.
#'
#' @keywords internal
#' @noRd
draws_to_tibble_x_y = function(fit, par, x, y, number_of_draws = NULL) {
  
  # Define the variables as NULL to avoid CRAN NOTES
  dummy <- NULL
  .variable <- NULL
  .chain <- NULL
  .iteration <- NULL
  .draw <- NULL
  .value <- NULL

  

  draws_df <- fit$draws(variables = par, format = "draws_df")
  value_columns <- setdiff(colnames(draws_df), c(".chain", ".iteration", ".draw"))
  
  draws_df %>%
    mutate(
      .chain = as.integer(.chain),
      .iteration = as.integer(.iteration),
      .draw = as.integer(.draw)
    ) %>%
    
    pivot_longer(
      names_to = "parameter", # c( ".chain", ".variable", x, y),
      cols = tidyselect::all_of(value_columns),
      #names_sep = "\\.?|\\[|,|\\]|:",
      # names_ptypes = list(
      #   ".variable" = character()),
      values_to = ".value"
    ) %>%
    tidyr::extract(parameter, c(".variable", x, y), "(?:[1-9]+\\.)?([a-zA-Z0-9_\\.]+)\\[([0-9]+),([0-9]+)") |> 
    
    # Warning message:
    # Expected 5 pieces. Additional pieces discarded
    suppressWarnings() %>%
    
    mutate(
      !!as.symbol(x) := as.integer(!!as.symbol(x)),
      !!as.symbol(y) := as.integer(!!as.symbol(y))
    ) %>%
    select(!!as.symbol(x), !!as.symbol(y), .chain, .iteration, .draw, .variable, .value) 
  
}

#' draws_to_tibble_x
#'
#' @param fit A fit object
#' @param par A character vector. The parameters to extract.
#' @param x A character. The index.
#'
#' @keywords internal
#' @noRd
draws_to_tibble_x = function(fit, par, x) {

  # Define the variables as NULL to avoid CRAN NOTES
  .variable <- NULL
  .chain <- NULL
  .iteration <- NULL
  .draw <- NULL
  .value <- NULL

  base_parameter <- sub("\\[.*$", "", par[[1]])

  draws_df <- fit$draws(variables = par, format = "draws_df")
  value_columns <- setdiff(colnames(draws_df), c(".chain", ".iteration", ".draw"))

  draws_df %>%
    mutate(
      .chain = as.integer(.chain),
      .iteration = as.integer(.iteration),
      .draw = as.integer(.draw)
    ) %>%
    pivot_longer(
      names_to = "parameter",
      cols = tidyselect::all_of(value_columns),
      values_to = ".value"
    ) %>%
    tidyr::extract(parameter, c(".variable", x), "(?:[1-9]+\\.)?([a-zA-Z0-9_\\.]+)(?:\\[([0-9]+))?") |>
    suppressWarnings() %>%
    mutate(
      !!as.symbol(x) := as.integer(!!as.symbol(x))
    ) %>%
    select(!!as.symbol(x), .chain, .iteration, .draw, .variable, .value) %>%
    filter(.variable == base_parameter)
}

#' Compute alpha_normalised draws in R
#'
#' @param fit A cmdstanr fit object.
#' @param model_input The model input list attached to sccomp results.
#' @param alpha_variable_subset Optional character vector like
#'   `alpha[a,m]` (or legacy `alpha_normalised[a,m]`) to limit extraction.
#'
#' @return A tibble with columns `C`, `M`, `.chain`, `.iteration`, `.draw`,
#'   `.variable`, `.value`.
#'
#' @keywords internal
#' @noRd
compute_alpha_normalised_draws = function(fit, model_input, alpha_variable_subset = NULL) {

  # Define the variables as NULL to avoid CRAN NOTES
  C <- NULL
  M <- NULL
  .chain <- NULL
  .iteration <- NULL
  .draw <- NULL
  .variable <- NULL
  .value <- NULL
  beta <- NULL
  alpha <- NULL
  prec_slope_1 <- NULL
  prec_slope_2 <- NULL
  prec_intercept_1 <- NULL
  prec_intercept_2 <- NULL
  prec_sd <- NULL
  mix_p <- NULL
  C_comp <- NULL
  log_1 <- NULL
  log_2 <- NULL
  weight_1 <- NULL
  slope_effective <- NULL
  max_log <- NULL

  variability_to_composition_map <- model_input$variability_to_composition_map
  if (is.null(variability_to_composition_map)) {
    stop("sccomp says: missing `variability_to_composition_map` in model metadata.")
  }

  bimodal_flag <- isTRUE(as.logical(model_input$bimodal_mean_variability_association))

  if (is.null(alpha_variable_subset)) {
    # Fast path: use all variability coefficients and all cell groups.
    alpha_draws <- draws_to_tibble_x_y(fit, "alpha", "C", "M")
  } else {
    # Subset path: trust upstream subset names as-is.
    alpha_draws <- draws_to_tibble_x_y(fit, alpha_variable_subset, "C", "M")
  }

  needed_C <- sort(unique(alpha_draws$C))
  needed_C_comp <- sort(unique(variability_to_composition_map[needed_C]))
  n_M <- ncol(model_input$y)

  # Map variability coefficients (C in Xa) to composition coefficients (C in X),
  # then load beta for all M so we can apply draw-wise correction.
  beta_vars <- as.vector(
    outer(
      needed_C_comp,
      seq_len(n_M),
      FUN = function(c_idx, m_idx) sprintf("beta[%d,%d]", c_idx, m_idx)
    )
  )

  beta_draws <- draws_to_tibble_x_y(fit, beta_vars, "C", "M") |>
    rename(C_comp = C, beta = .value) |>
    select(C_comp, M, .chain, .iteration, beta)

  alpha_draws <- alpha_draws |>
    rename(alpha = .value) |>
    mutate(C_comp = variability_to_composition_map[C]) |>
    left_join(beta_draws, by = c("C_comp", "M", ".chain", ".iteration"))


  slope_1_vars <- sprintf("prec_slope_1[%d]", needed_C)
  slope_1_draws <- draws_to_tibble_x(fit, slope_1_vars, "C") |>
    transmute(C, .chain, .iteration, prec_slope_1 = .value)

  alpha_draws <- alpha_draws |>
    left_join(slope_1_draws, by = c("C", ".chain", ".iteration"))

  if (!bimodal_flag) {
    # Unimodal model: the effective slope is the single regression slope.
    alpha_draws <- alpha_draws |>
      mutate(slope_effective = prec_slope_1)
  } else {
    slope_2_vars <- sprintf("prec_slope_2[%d]", needed_C)
    intercept_1_vars <- sprintf("prec_intercept_1[%d]", needed_C)
    intercept_2_vars <- sprintf("prec_intercept_2[%d]", needed_C)
    prec_sd_vars <- sprintf("prec_sd[%d]", needed_C)

    slope_2_draws <- draws_to_tibble_x(fit, slope_2_vars, "C") |>
      transmute(C, .chain, .iteration, prec_slope_2 = .value)
    intercept_1_draws <- draws_to_tibble_x(fit, intercept_1_vars, "C") |>
      transmute(C, .chain, .iteration, prec_intercept_1 = .value)
    intercept_2_draws <- draws_to_tibble_x(fit, intercept_2_vars, "C") |>
      transmute(C, .chain, .iteration, prec_intercept_2 = .value)
    prec_sd_draws <- draws_to_tibble_x(fit, prec_sd_vars, "C") |>
      transmute(C, .chain, .iteration, prec_sd = .value)

    mix_p_draws <- fit$draws(variables = "mix_p", format = "draws_df") |>
      transmute(
        .chain = as.integer(.chain),
        .iteration = as.integer(.iteration),
        mix_p = mix_p
      )

    alpha_draws <- alpha_draws |>
      left_join(slope_2_draws, by = c("C", ".chain", ".iteration")) |>
      left_join(intercept_1_draws, by = c("C", ".chain", ".iteration")) |>
      left_join(intercept_2_draws, by = c("C", ".chain", ".iteration")) |>
      left_join(prec_sd_draws, by = c("C", ".chain", ".iteration")) |>
      left_join(mix_p_draws, by = c(".chain", ".iteration")) |>
      mutate(
        # Soft assignment: compute draw-specific responsibility for component 1
        # from mixture log-densities and use it to blend slopes.
        # Here log_1/log_2 are:
        #   log p(z = k) + log p(alpha | z = k, draw params)
        # where p(alpha | z = k, ...) is Student-t(df = 3) with
        # location beta * prec_slope_k + prec_intercept_k and scale prec_sd.
        # The -log(prec_sd) term applies the scale correction.
        log_1 = log(mix_p) +
          stats::dt((alpha - (beta * prec_slope_1 + prec_intercept_1)) / prec_sd, df = 3, log = TRUE) -
          log(prec_sd),
        log_2 = log1p(-mix_p) +
          stats::dt((alpha - (beta * prec_slope_2 + prec_intercept_2)) / prec_sd, df = 3, log = TRUE) -
          log(prec_sd),
        max_log = pmax(log_1, log_2),
        weight_1 = exp(log_1 - max_log) / (exp(log_1 - max_log) + exp(log_2 - max_log)),
        slope_effective = weight_1 * prec_slope_1 + (1 - weight_1) * prec_slope_2
      )
  }

  alpha_draws |>
    mutate(
      .value = alpha - (beta * slope_effective),
      .variable = "alpha_normalised"
    ) |>
    select(C, M, .chain, .iteration, .draw, .variable, .value)
}


#' @importFrom tidyr separate
#' @importFrom purrr when
#' 
#' @param fit A fit object from a statistical model from 'cmdstanr' package.
#' @param par A character vector specifying the parameters to extract from the fit object.
#' @param x A character string specifying the first index variable name in the parameter names.
#' @param y A character string specifying the second index variable name in the parameter names (optional). If NULL, the function will attempt to parse both indices from the parameter names.
#' @param probs A numerical vector specifying the quantiles to extract. Default is c(0.025, 0.25, 0.50, 0.75, 0.975).
#' @param robust A logical value indicating whether to use robust statistics (median and MAD) instead of mean and standard deviation. Default is FALSE.
#' 
#' @return A tibble containing the summary statistics for the specified parameters, with separate columns for the parsed indices.
#' 
#' @details This function extracts summary statistics from a fitted model and parses parameter names 
#' that contain indices (e.g., "beta[1,2]") into separate columns. It supports both classical 
#' (mean/sd) and robust (median/mad) summary statistics.
#' 
#' @keywords internal
#' @noRd
summary_to_tibble = function(fit, par, x, y = NULL, probs = c(0.025, 0.25, 0.50, 0.75, 0.975), robust = FALSE) {
  
  # Avoid bug
  #if(fit@stan_args[[1]]$method %>% is.null) fit@stan_args[[1]]$method = "hmc"
  
  # Choose between robust and classical summary statistics
  if(!robust)
    # Use classical statistics: mean, standard deviation, and quantiles
    summary = 
      fit$summary(variables = par, "mean", "sd", ~ quantile(.x, probs = probs,  na.rm=TRUE), "rhat", "ess_bulk", "ess_tail") %>%
      rename(.variable = variable ) 
  else
    # Use robust statistics: median, median absolute deviation, and quantiles
    summary = 
      fit$summary(variables = par, "median", "mad", ~ quantile(.x, probs = probs,  na.rm=TRUE), "rhat", "ess_bulk", "ess_tail") %>%
      rename(.variable = variable ) 
  
  # Parse parameter names that contain indices (e.g., "beta[1,2]")
  if(is.null(y))
    # If y is not provided, extract both x and y indices from parameter names
    summary |> 
      tidyr::separate(col = .variable,  into = c(".variable", x, y), sep="\\[|,|\\]", convert = TRUE, extra="drop")
  else
    # If y is provided, still extract both indices (y parameter is ignored in this case)
    # This maintains consistency in the output format regardless of whether y is provided
    summary |> 
      tidyr::separate(col = .variable,  into = c(".variable", x, y), sep="\\[|,|\\]", convert = TRUE, extra="drop")

  
}


#' Get Random Intercept Design 3
#'
#' This function processes the formula composition elements in the data and creates design matrices
#' for random intercept models.
#'
#' @param .data_ A data frame containing the data.
#' @param .sample A quosure representing the sample variable.
#' @param formula_composition A data frame containing the formula composition elements.
#' 
#' @return A data frame with the processed design matrices for random intercept models.
#' 
#' @importFrom glue glue
#' @importFrom magrittr subtract
#' @importFrom purrr map2
#' @importFrom dplyr mutate
#' @importFrom dplyr select
#' @importFrom dplyr pull
#' @importFrom dplyr filter
#' @importFrom dplyr left_join
#' @importFrom dplyr mutate_all
#' @importFrom dplyr mutate_if
#' @importFrom dplyr as_tibble
#' @importFrom tidyr pivot_longer
#' @importFrom rlang enquo
#' @importFrom rlang quo_name
#' @importFrom tidyselect all_of
#' @importFrom readr type_convert
#' @importFrom tibble rownames_to_column
#' @importFrom tidyr pivot_longer
#' @importFrom magrittr not
#' @importFrom tibble deframe
#' @importFrom tibble column_to_rownames
#' @noRd
get_random_effect_design3 = function(
  .data_, formula, grouping, .sample, 
  accept_NA_as_average_effect = FALSE
){
  
  # Define the variables as NULL to avoid CRAN NOTES
  .sample = enquo(.sample)
  
  mydesign = .data_ |> get_design_matrix(
    formula, !!.sample, 
    accept_NA_as_average_effect = accept_NA_as_average_effect
  )
  
  # Create a matrix of group assignments
  group_matrix = .data_ |> 
    select(all_of(grouping)) |> 
    pull(1) |> 
    rep(ncol(mydesign)) |> 
    matrix(ncol = ncol(mydesign))
  
  # Create a mask where design matrix has non-zero values
  mask = mydesign != 0
  
  # Apply mask to group matrix (setting non-masked values to "")
  group_matrix[!mask] = ""
  
  # Handle NAs in group matrix
  if(accept_NA_as_average_effect) {
    # For rows with NA in grouping, set group to "NA"
    group_matrix[is.na(group_matrix)] = "NA"
  }
  
  colnames(group_matrix) = colnames(mydesign)
  rownames(group_matrix) = rownames(mydesign)
  
  # Create the result matrix
  result = matrix(0, nrow = nrow(mydesign), ncol = ncol(mydesign))
  rownames(result) = rownames(mydesign)
  colnames(result) = colnames(mydesign)
  
  # For each column in the design matrix
  for(col in seq_len(ncol(mydesign))) {
    # Get the non-zero values and their corresponding groups
    non_zero = mydesign[, col] != 0
    if(any(non_zero)) {
      # Set the values in the result matrix
      result[non_zero, col] = mydesign[non_zero, col]
    }
  }
  
  # Convert to long format with the correct column names
  result_long = result |>
    as.data.frame() |>
    rownames_to_column(quo_name(.sample)) |>
    pivot_longer(-!!.sample, names_to = "factor", values_to = "value") |>
    filter(value != 0) |>
    mutate(
      group___label = paste0(factor, "___", group_matrix[cbind(!!.sample, factor)]),
      group___numeric = as.integer(factor(group___label)),
      factor___numeric = as.integer(factor(factor))
    ) |>
    select(!!.sample, group___label, group___numeric, value)
  
  result_long
}

#' Z-score the continuous covariates of a design
#'
#' Continuous covariates are z-scored before the design matrix is built. When
#' the design matrix is built for new data, the centre and the scale have to be
#' those of the fitted samples, otherwise the columns end up on a different
#' scale from the one the coefficients were estimated against. `reference` is
#' the data frame those two statistics are taken from, and defaults to the data
#' being scaled, which is the right choice at fit time.
#'
#' @details
#' Only the numeric columns named in `variables` are touched; factors, the
#' sample column and anything absent from `reference` are returned untouched. A
#' covariate that is constant in `reference` becomes zeros rather than `NaN`.
#'
#' ```
#' training = tibble(sample = c("S1", "S2", "S3"), age = c(30, 40, 50))
#'
#' scale_numeric_covariates(training, "age")
#' # # A tibble: 3 x 2
#' #   sample   age
#' #   <chr>  <dbl>
#' # 1 S1        -1
#' # 2 S2         0
#' # 3 S3         1
#'
#' # The same age is given the same column value whatever else is in the grid
#' scale_numeric_covariates(
#'   tibble(sample = "g1", age = c(40)), "age", reference = training
#' )
#' # # A tibble: 1 x 2
#' #   sample   age
#' #   <chr>  <dbl>
#' # 1 g1         0
#' ```
#'
#' @param .data_spread A data frame with one row per sample.
#' @param variables Character vector of covariate names to consider.
#' @param reference Data frame the centre and scale are computed from. When
#'   `NULL` they are computed from `.data_spread` itself.
#'
#' @return `.data_spread`, with its numeric covariates z-scored.
#'
#' @importFrom dplyr select
#' @importFrom dplyr where
#' @importFrom dplyr any_of
#' @importFrom stats sd
#' @noRd
scale_numeric_covariates = function(.data_spread, variables, reference = NULL){
  
  if(is.null(reference)) reference = .data_spread
  
  columns =
    .data_spread |>
    select(any_of(variables)) |>
    select(where(is.numeric)) |>
    colnames() |>
    intersect(colnames(reference))
  
  for(column in columns){
    centre = mean(reference[[column]], na.rm = TRUE)
    spread = sd(reference[[column]], na.rm = TRUE)
    
    # A covariate constant across samples carries no information; keep it
    # finite rather than dividing by zero
    if(is.na(spread) || spread == 0) spread = 1
    
    .data_spread[[column]] = (.data_spread[[column]] - centre) / spread
  }
  
  .data_spread
}

#' Numeric formula columns to z-score
#'
#' `parse_formula()` already expands `s()` / `t2()` to their covariates, so
#' this is the same column set whether the model has smooths or not.
#'
#' @noRd
formula_numeric_variables <- function(...) {
  unique(unlist(lapply(list(...), parse_formula), use.names = FALSE))
}

#' @importFrom glue glue
#' @importFrom dplyr select
#' @importFrom dplyr mutate
#' @importFrom dplyr across
#' @importFrom dplyr pull
#' @importFrom dplyr where
#' @importFrom rlang enquo
#' @noRd
get_design_matrix = function(.data_spread, formula, .sample, accept_NA_as_average_effect = FALSE){
  
  .sample = enquo(.sample)
  
  variables = parse_formula(formula)
  
  .data_spread = .data_spread |>
    select(!!.sample, variables)

  # Continuous covariates are z-scored once on the data, at estimation and
  # at prediction, before this helper runs. Scaling again here would apply
  # a second transform to parametric columns and still miss smooth columns.

  # Check for NAs in the data
  has_na = any(is.na(.data_spread |> select(variables)))
  
  # If NAs are present and we don't accept them as average effects, throw an error
  if(has_na && !accept_NA_as_average_effect){
    stop("sccomp says: NA values are present in the design matrix factors. Set accept_NA_as_average_effect = TRUE to handle NAs as average effects across factor levels.")
  }

  # Check if we should handle NAs as average effects
  if(accept_NA_as_average_effect && has_na){
    
    # The fitted level set travels on the factor columns and the fitted mean of
    # a z-scored covariate is 0, so the NA handling needs nothing from the
    # fitted rows.
    return(get_design_matrix_with_na_handling(
      .data_spread, formula, !!.sample
    ))
  }
  
  design_matrix =
    .data_spread |>
    model.matrix(formula, data=_)
  
  rownames(design_matrix) = .data_spread |> pull(!!.sample)
  
  design_matrix
}

#' @description
#' This function handles NA values in a special way for design matrices.
#' When NA values are present in categorical variables (factors or characters), they are treated as a separate
#' level "NA" initially, but then this level is removed from the design matrix. For rows with NA values,
#' the function sets equal weights (0.5) across all remaining factor levels. This approach allows for modeling
#' the average effect across all levels of a factor when the specific level is unknown or missing, rather than
#' excluding these observations or treating NA as its own distinct category. This is particularly useful when
#' you want to include observations with missing factor values but don't want to bias the model toward any
#' particular level of that factor.
#' 
#' @param .data_spread A data frame containing the data.
#' @param formula The formula to use for creating the design matrix.
#' @param .sample A quosure representing the sample variable.
#' @param reference Optional data frame of the fitted rows, on the same scale as
#'   `.data_spread`, supplying the factor levels and the continuous means used to
#'   resolve NAs. When `NULL` they are read from `.data_spread` itself.
#' 
#' @return A design matrix with rows named by the sample variable.
#' 
#' @importFrom dplyr select
#' @importFrom dplyr mutate
#' @importFrom dplyr across
#' @importFrom dplyr pull
#' @importFrom dplyr where
#' @importFrom rlang enquo
#' @noRd
get_design_matrix_with_na_handling = function(.data_spread, formula, .sample){
  
  .sample = enquo(.sample)
  
  # Choose a sentinel level that cannot collide with real column names or factor levels
  existing_tokens <- c(
    colnames(.data_spread),
    unlist(lapply(.data_spread, function(col) {
      if (is.factor(col)) levels(col) else if (is.character(col)) unique(col[!is.na(col)])
    }), use.names = FALSE)
  )
  na_level <- ".__sccomp_NA__"
  while (any(grepl(na_level, existing_tokens, fixed = TRUE))) {
    na_level <- paste0(na_level, "_")
  }
  
  # Convert NA to the sentinel level for categorical variables
  data_with_na <- handle_missing_values(.data_spread, na_level = na_level)
  
  # Create design matrix
  design_matrix = model.matrix(formula, data = data_with_na, na.action = NULL)
  
  is_na_design_col <- vapply(
    colnames(design_matrix),
    function(col) any(endsWith(strsplit(col, ":", fixed = TRUE)[[1]], na_level)),
    logical(1)
  )
  na_col_indices <- which(is_na_design_col)

  na_rows = which(rowSums(design_matrix[, na_col_indices, drop = FALSE] != 0) > 0) |> unique()

  # Loop over na_rows and calculate the fraction contribution for each row
  for(row in na_rows) { 

    # Select the columns that are affected by NA values and also have a non-zero value in the design matrix
    na_cols = na_col_indices[design_matrix[row, na_col_indices] != 0]
    
    if(length(na_cols) == 0) next
    
    my_design_matrix = design_matrix[row,, drop = FALSE]
   
    fraction_contribution = calculate_na_fraction_contribution(
      my_design_matrix, na_cols, design_matrix, data_with_na, na_level = na_level
    )

    # Now for every row in fraction_contribution, I want to add the fraction contribution to the design matrix according to the factor_name
    for(fraction_contribution_row in seq_len(nrow(fraction_contribution))) {
      my_col = which(colnames(design_matrix) == fraction_contribution$factor_name[[fraction_contribution_row]])
      design_matrix[row, my_col] = design_matrix[row, my_col] + fraction_contribution$fraction_contribution[[fraction_contribution_row]]
    }
  }

  rownames(design_matrix) = .data_spread |> pull(!!.sample)
  design_matrix[, !is_na_design_col, drop = FALSE]

}

#' Calculate fraction contribution for NA values in design matrix
#'
#' This function calculates how to distribute the effect of NA values across all possible factor levels.
#' For each column in the design matrix that contains NA values (either directly or in interactions),
#' it:
#' 1. Splits the column name into its components
#' 2. For each component ending with the NA sentinel, replaces it with all possible factor levels
#' 3. Creates all possible combinations of these levels
#' 4. Calculates the fraction of the effect that should be attributed to each combination
#' 5. Filters to only keep combinations that exist in the original design matrix
#'
#' @param design_with_na A matrix containing columns with NA values
#' @param design_matrix The original design matrix
#' @param data_with_na The data frame containing the original data with NA values handled
#' @param na_level Sentinel factor level name used for missing values
#'
#' @importFrom stringr str_remove
#' @importFrom stringr str_split
#' @importFrom stringr str_replace_all
#' @importFrom tidyr crossing
#' @importFrom tibble enframe
#' @importFrom dplyr rowwise
#' @importFrom dplyr ungroup
#' @importFrom dplyr c_across
#' @importFrom dplyr filter
#' @importFrom dplyr select
#' @importFrom dplyr matches
#' @importFrom dplyr all_of
#' @importFrom purrr map
#' @importFrom purrr reduce
#' 
#' @return A tibble containing the factor combinations and their fraction contributions
#' @noRd
calculate_na_fraction_contribution = function(my_design_matrix, na_cols, design_matrix, data_with_na, na_level = "NA") {
  
  design_with_na = my_design_matrix[, na_cols, drop = FALSE]
  
  map(colnames(design_with_na), function(col) {
    
    col_value <- my_design_matrix[1, col]
    parts <- strsplit(col, ":", fixed = TRUE)[[1]]
    
    list_of_contributions = 
      map(parts, function(x) {
        if (endsWith(x, na_level)) {
          factor_name <- substr(x, 1L, nchar(x) - nchar(na_level))
          lookup_name <- gsub("^`|`$", "", factor_name)
          col_data <- data_with_na[[lookup_name]]
          
          if (is.numeric(col_data)) {
            expanded_names <- factor_name
          } else {
            # The weight given to each level is 1/(number of levels), so the
            # levels have to be the declared ones. Re-factoring here would drop
            # any level absent from the rows being predicted and inflate the rest.
            factor_levels <-
              if (is.factor(col_data)) levels(col_data)
              else levels(factor(col_data))
            factor_levels <- factor_levels[factor_levels != na_level]
            expanded_names <- if (length(factor_levels) == 0L) character(0) else paste0(factor_name, factor_levels)
          }
          
          tibble::tibble(
            factor_name = expanded_names,
            fraction_contribution = if (length(expanded_names) == 0L) numeric(0) else rep(1 / length(expanded_names), length(expanded_names))
          )
        } else {
          tibble::tibble(
            factor_name = x,
            fraction_contribution = 1
          )
        }
      }) 
    
    # Parse contribution
    list_of_contributions |>
      purrr::reduce(crossing, .name_repair = "unique") |>
      suppressMessages() |>
      rowwise() |>
      mutate(
        fraction_contribution = prod(c_across(matches("fraction_contribution"))) * col_value,
        factor_name = paste0(c_across(matches("factor_name")), collapse = ":")
      ) |>
      ungroup() |>
      filter(factor_name %in% colnames(design_matrix)) |>
      select(factor_name, fraction_contribution)
  }) |>
    bind_rows()
}



#' @importFrom purrr when
#' @importFrom stats model.matrix
#' @importFrom tidyr expand_grid
#' @importFrom stringr str_detect
#' @importFrom stringr str_remove_all
#' @importFrom purrr reduce
#' @importFrom purrr map_int
#' @importFrom purrr map_chr
#' @importFrom purrr map2_chr
#' @importFrom purrr pmap
#' @importFrom stats as.formula
#'
#' Match variability to composition design columns
#'
#' Normally every column of `Xa` must appear in `X` (variability is a sub-formula of
#' composition). **Exception:** `formula_variability = ~ 1` yields a single `(Intercept)`
#' column in `Xa`. If the composition matrix has no `(Intercept)` (e.g.
#' `formula_composition = ~ 0 + type`), that term has no name in `X`; we map it to
#' composition column `1` so the single shared variability level uses one explicit
#' `beta[1]` in the abundance-variability link in Stan.
#'
#' @param X Composition design matrix
#' @param Xa Variability design matrix
#'
#' @return Integer vector indexing composition columns for each variability column
#' @keywords internal
#' @noRd
get_variability_to_composition_map = function(X, Xa) {
  comp_names = colnames(X)
  var_names = colnames(Xa)
  variability_to_composition_map = match(var_names, comp_names)
  missing_idx = is.na(variability_to_composition_map)

  if (any(missing_idx)) {
    missing_terms = var_names[missing_idx]
    only_intercept_variability =
      length(var_names) == 1L && var_names[1] == "(Intercept)"
    if (
      only_intercept_variability &&
        !("(Intercept)" %in% comp_names) &&
        length(comp_names) >= 1L
    ) {
      variability_to_composition_map[missing_idx] = 1L
    } else {
      stop(
        sprintf(
          paste0(
            "sccomp says: every variability design term must also be present ",
            "in the composition design matrix. Missing terms: %s"
          ),
          paste(missing_terms, collapse = ", ")
        )
      )
    }
  }

  # `as.array()` keeps a single variability column (the `~ 1` default) from being
  # written to JSON as a scalar, which Stan rejects against `array[A] int`.
  as.array(as.integer(variability_to_composition_map))
}

#'
#' @keywords internal
#' @noRd
#'
data_spread_to_model_input =
  function(
    .data_spread, formula, .sample, .cell_group, .count,
    truncation_ajustment = 1, approximate_posterior_inference,
    formula_variability = ~ 1,
    contrasts = NULL,
    bimodal_mean_variability_association = FALSE,
    use_data = TRUE,
    random_effect_elements,
    accept_NA_as_average_effect = FALSE){
    
    # Define the variables as NULL to avoid CRAN NOTES
    exposure <- NULL
    design <- NULL
    mat <- NULL
    factor___numeric <- NULL
    mean_idx <- NULL
    design_matrix <- NULL
    minus_sum <- NULL
    group___numeric <- NULL
    idx <- NULL
    group___label <- NULL
    parameter <- NULL
    group <- NULL
    design_matrix_col <- NULL
    
    # Prepare column same enquo
    .sample = enquo(.sample)
    .cell_group = enquo(.cell_group)
    .count = enquo(.count)
    .grouping_for_random_effect =
      random_effect_elements |>
      pull(grouping) |>
      unique() 
    
    if (length(.grouping_for_random_effect)==0 ) .grouping_for_random_effect = "random_effect"
    
    # One z-score for the whole estimation: parametric terms, smooths, and
    # random-effect slopes all read this scaled copy. count_data keeps the
    # original units so prediction can apply the same centre and scale.
    .data_spread = .data_spread |>
      scale_numeric_covariates(
        formula_numeric_variables(formula, formula_variability)
      )
    
    # ----------------------------------------------------------------------
    # Smooth terms: parse `s()` / `t2()` out of the composition formula so
    # the parametric design `X` can be built from a smooth-free formula and
    # the smooth basis pieces (`Xf`, `Xr_k`) are wired in explicitly below.
    # Smooths in the variability formula are not supported yet — see TODO
    # in `dev/splines_exploration/PLAN_sccomp_splines.md`.
    # ----------------------------------------------------------------------
    if (has_smooth_terms(formula_variability)) {
      stop(
        "sccomp says: smooth terms s()/t2() in `formula_variability` are not yet supported."
      )
    }
    smooth_pieces = parse_formula_smooths(formula, .data_spread)
    formula_parametric = smooth_pieces$parametric_formula
    
    
    X  =
      
      .data_spread |>
      get_design_matrix(
        # Drop random intercept
        formula_parametric |>
          strip_random_effect_terms() |>
          as.character() |>
          paste(collapse="") |>
          as.formula(),
        !!.sample,
        accept_NA_as_average_effect = accept_NA_as_average_effect
      )
    
    # Append unpenalised (null-space) spline columns to the parametric X.
    # These are estimated as ordinary `beta` rows by the existing Stan model
    # — sccomp's `prior_mean_coefficients` already applies to non-intercept
    # columns, which is what we want.
    if (length(smooth_pieces$Xf_list) > 0) {
      Xf_all = do.call(cbind, smooth_pieces$Xf_list)
      if (ncol(Xf_all) > 0) {
        rownames(Xf_all) = rownames(X)
        X = cbind(X, Xf_all)
      }
    }
    
    Xa  =
      .data_spread |>
      get_design_matrix(
        # Drop random intercept
        formula_variability |>
          strip_random_effect_terms() |>
          as.character() |>
          paste(collapse="") |>
          as.formula() ,
        !!.sample,
        accept_NA_as_average_effect = accept_NA_as_average_effect
      )

    variability_to_composition_map = get_variability_to_composition_map(X, Xa)
    
    XA = Xa %>%
      as_tibble() %>%
      distinct()
    
    A = ncol(XA);
    Ar = nrow(XA);
    
    factor_names = parse_formula(formula)
    factor_names_variability = parse_formula(formula_variability)
    cell_cluster_names = .data_spread %>% select(-!!.sample, -any_of(factor_names), -exposure, -!!.grouping_for_random_effect) %>% colnames()
    
    # ----------------------------------------------------------------------
    # Random effect blocks: 6 uniform "slots", one block per slot.
    #
    # Each random-effect clause in the formula (e.g. `(1 + age | tissue)` and
    # `(1 | dataset)`) becomes one slot. Slots are independent: each has its
    # own n_factors and its own group structure, so no padding across slots.
    #
    # `prepare_re_slot()` builds one slot from the per-clause design tibble;
    # we then map over the parsed clauses and pad to N_RE_SLOTS empty slots,
    # so the Stan-side data list is uniformly shaped regardless of how many
    # clauses the user wrote.
    # ----------------------------------------------------------------------
    n_rows_design = nrow(.data_spread)
    
    empty_re_slot = list(
      X        = matrix(0, nrow = n_rows_design, ncol = 0),
      X_unseen = matrix(0, nrow = n_rows_design, ncol = 0),
      ncol     = 0L,
      gfi      = matrix(integer(0), nrow = 0, ncol = 0),
      n_groups = 0L,
      n_factors = 0L,
      term     = NA_character_
    )
    
    prepare_re_slot = function(design_matrix_tbl, sample_name, term) {
      X = design_matrix_tbl |> column_to_rownames(sample_name)
      
      is_NA_col = str_detect(colnames(X), "___NA$")
      X_unseen  = X[,  is_NA_col, drop = FALSE]
      X         = X[, !is_NA_col, drop = FALSE]
      
      if (ncol(X) == 0) return(empty_re_slot)
      
      gfi = colnames(X) |>
        enframe(value = "parameter", name = "order") |>
        separate(parameter, c("factor", "group"), "___", remove = FALSE) |>
        complete(factor, group, fill = list(order = 0)) |>
        select(-parameter) |>
        pivot_wider(names_from = group, values_from = order) |>
        column_to_rownames("factor") |>
        as.matrix()
      
      list(
        X         = X,
        X_unseen  = X_unseen,
        ncol      = ncol(X),
        gfi       = gfi,
        n_groups  = ncol(gfi),
        n_factors = nrow(gfi),
        term      = term
      )
    }
    
    if (nrow(random_effect_elements) > 0) {
      
      random_effect_grouping = formula |>
        formula_to_random_effect_formulae() |>
        mutate(design = map2(
          formula, grouping,
          ~ get_random_effect_design3(.data_spread, .x, .y, !!.sample)
        )) |>
        
        # Keep the clause the user wrote, e.g. `(1 + age | donor)`, next to the
        # slot it produces, so reporting never re-parses the formula.
        mutate(term = map2_chr(
          formula, grouping,
          ~ sprintf("(%s | %s)", deparse1(.x[[2]]), .y)
        ))
      
      is_random_effect = 1
      n_random_eff = nrow(random_effect_grouping)
      
      random_effect_grouping = random_effect_grouping |>
        mutate(design_matrix = map(
          design,
          ~ ..1 |>
            select(!!.sample, group___label, value) |>
            pivot_wider(names_from = group___label, values_from = value) |>
            mutate(across(everything(), ~ .x |> replace_na(0)))
        ))
      
      re_slots = map2(
        random_effect_grouping$design_matrix,
        random_effect_grouping$term,
        ~ prepare_re_slot(.x, quo_name(.sample), .y)
      )
      
    } else {
      is_random_effect = 0
      n_random_eff     = 0
      re_slots         = list()
    }
    
    # Each smooth term occupies one additional RE slot. `n_factors = 1` and
    # `n_groups = ncol(Xr_k)` so the slot's per-cell-group SD plays the role
    # of brms's `sds_*`. No Stan-side change is needed — the smooth slot is
    # structurally identical to any other RE block from the Stan model's
    # point of view.
    # Each penalised basis block becomes one RE slot. `parse_formula_smooths()`
    # already computed the per-block slot label (`<label>` for single-penalty
    # smooths, `<label>__b<b>` for multi-penalty ones) and its plain-words
    # description, so we just zip the parallel lists. Smooth terms also flip
    # `is_random_effect = 1` because they reuse the Stan RE machinery even
    # when the user wrote no (... | g).
    if (length(smooth_pieces$Xr_list) > 0) {
      smooth_slots = pmap(
        list(
          smooth_pieces$Xr_list,
          smooth_pieces$Xr_slot_labels,
          smooth_pieces$Xr_slot_terms
        ),
        build_smooth_slot
      )
      re_slots         = c(re_slots, smooth_slots)
      is_random_effect = 1L
      n_random_eff     = n_random_eff + length(smooth_slots)
    }
    
    if (length(re_slots) > N_RE_SLOTS) {
      stop(sprintf(
        "sccomp says: the formula needs %d random-effect slot(s) (%d explicit clause(s) + %d smooth block(s) across %d smooth term(s); multi-penalty smooths such as t2() / bs=\"fs\" produce several blocks). The Stan model has %d. Reduce the number of smooths or merge RE clauses.",
        length(re_slots),
        length(re_slots) - length(smooth_pieces$Xr_list),
        length(smooth_pieces$Xr_list),
        length(smooth_pieces$smooth_labels),
        N_RE_SLOTS
      ))
    }
    
    # Pad to exactly N_RE_SLOTS so the Stan data list is uniformly shaped
    while (length(re_slots) < N_RE_SLOTS) re_slots = c(re_slots, list(empty_re_slot))
    
    # Per-slot variables. Kept as separate names (mirroring the Stan side)
    # so each slot is locally inspectable; no clever data structure required.
    X_random_effect_1 = re_slots[[1]]$X
    X_random_effect_2 = re_slots[[2]]$X
    X_random_effect_3 = re_slots[[3]]$X
    X_random_effect_4 = re_slots[[4]]$X
    X_random_effect_5 = re_slots[[5]]$X
    X_random_effect_6 = re_slots[[6]]$X
    
    # NOTE: per-slot $X_unseen matrices are available in `re_slots[[k]]$X_unseen`
    # but are not shipped via data_for_model (downstream replicate / outlier
    # pipelines build their own from new_data).
    
    group_factor_indexes_for_covariance_1 = re_slots[[1]]$gfi
    group_factor_indexes_for_covariance_2 = re_slots[[2]]$gfi
    group_factor_indexes_for_covariance_3 = re_slots[[3]]$gfi
    group_factor_indexes_for_covariance_4 = re_slots[[4]]$gfi
    group_factor_indexes_for_covariance_5 = re_slots[[5]]$gfi
    group_factor_indexes_for_covariance_6 = re_slots[[6]]$gfi
    
    ncol_X_random_eff                 = map_int(re_slots, "ncol")
    n_groups                          = map_int(re_slots, "n_groups")
    how_many_factors_in_random_design = map_int(re_slots, "n_factors")
    
    # What each occupied slot models, in the user's own words. Empty padding
    # slots model nothing, so they are dropped.
    random_effect_design_terms =
      tibble(slot = seq_along(re_slots), term = map_chr(re_slots, "term")) |>
      filter(!is.na(term))
    
    
    y = .data_spread %>% select(-any_of(factor_names), -exposure, -!!.grouping_for_random_effect) %>% column_to_rownames(quo_name(.sample)) %>% as.matrix()
    
    # If proportion ix 0 issue
    is_proportion = y |> as.numeric() |> max()  |> between(0,1) |> all()
    if(is_proportion){
      y_proportion = y
      y = y[0,,drop = FALSE]
    }
    else{
      y = y
      y_proportion = y[0,,drop = FALSE]
    }
    
    data_for_model =
      list(
        N = .data_spread %>% nrow(),
        M = .data_spread %>% select(-!!.sample, -any_of(factor_names), -exposure, -!!.grouping_for_random_effect) %>% ncol(),
        exposure = .data_spread$exposure,
        is_proportion = is_proportion,
        y = y,
        y_proportion = y_proportion,
        X = X,
        XA = XA,
        Xa = Xa,
        variability_to_composition_map = variability_to_composition_map,
        C = ncol(X),
        A = A,
        Ar = Ar,
        truncation_ajustment = truncation_ajustment,
        is_vb = as.integer(approximate_posterior_inference),
        bimodal_mean_variability_association = bimodal_mean_variability_association,
        use_data = use_data,
        
        # Random intercept - 6 uniform slots (see Stan glm_multi_beta_binomial.stan)
        is_random_effect = is_random_effect,
        n_random_eff     = n_random_eff,
        ncol_X_random_eff = ncol_X_random_eff,                # length 6
        n_groups          = n_groups,                          # length 6
        how_many_factors_in_random_design = how_many_factors_in_random_design,  # length 6
        X_random_effect_1 = X_random_effect_1,
        X_random_effect_2 = X_random_effect_2,
        X_random_effect_3 = X_random_effect_3,
        X_random_effect_4 = X_random_effect_4,
        X_random_effect_5 = X_random_effect_5,
        X_random_effect_6 = X_random_effect_6,
        group_factor_indexes_for_covariance_1 = group_factor_indexes_for_covariance_1,
        group_factor_indexes_for_covariance_2 = group_factor_indexes_for_covariance_2,
        group_factor_indexes_for_covariance_3 = group_factor_indexes_for_covariance_3,
        group_factor_indexes_for_covariance_4 = group_factor_indexes_for_covariance_4,
        group_factor_indexes_for_covariance_5 = group_factor_indexes_for_covariance_5,
        group_factor_indexes_for_covariance_6 = group_factor_indexes_for_covariance_6,
        random_effect_design_terms = random_effect_design_terms,
        
        # For parallel chains
        grainsize = 1,
        
        ## LOO
        enable_loo = FALSE
      )
    
    # Add censoring
    data_for_model$is_truncated = 0
    data_for_model$truncation_up = matrix(rep(-1, data_for_model$M * data_for_model$N), ncol = data_for_model$M)
    data_for_model$truncation_down = matrix(rep(-1, data_for_model$M * data_for_model$N), ncol = data_for_model$M)
    data_for_model$truncation_not_idx = seq_len(data_for_model$M*data_for_model$N)
    data_for_model$TNS = length(data_for_model$truncation_not_idx)
    data_for_model$truncation_not_idx_minimal = matrix(c(1,1), nrow = 1)[0,,drop=FALSE]
    data_for_model$TNIM = 0
    
    # Add parameter factor dictionary
    data_for_model$factor_parameter_dictionary =
      tibble(`factor` = character(), design_matrix_col = character())
    
    if(.data_spread  |> select(any_of(parse_formula(formula))) |> lapply(class) %in% c("factor", "character") |> any())
      data_for_model$factor_parameter_dictionary =
      data_for_model$factor_parameter_dictionary |> bind_rows(
        # For discrete
        .data_spread  |>
          select(any_of(parse_formula(formula)))  |>
          distinct()  |>
          
          # Drop numerical
          select_if(function(x) !is.numeric(x)) |>
          pivot_longer(everything(), names_to =  "factor", values_to = "parameter") %>%
          unite("design_matrix_col", c(`factor`, parameter), sep="", remove = FALSE)  |>
          select(-parameter) |>
          filter(design_matrix_col %in% colnames(data_for_model$X)) %>%
          distinct()
        
      )
    
    # For continuous
    if(.data_spread  |> select(all_of(parse_formula(formula))) |> lapply(class) |> equals("numeric") |> any())
      data_for_model$factor_parameter_dictionary =
      data_for_model$factor_parameter_dictionary |>
      bind_rows(
        tibble(
          design_matrix_col =  .data_spread  |>
            select(all_of(parse_formula(formula)))  |>
            distinct()  |>
            
            # Drop numerical
            select_if(function(x) is.numeric(x)) |>
            names()
        ) |>
          mutate(`factor` = design_matrix_col)
      )
    
    # If constrasts is set it is a bit more complicated
    if(! is.null(contrasts))
      data_for_model$factor_parameter_dictionary =
      data_for_model$factor_parameter_dictionary |>
      distinct() |>
      expand_grid(parameter=contrasts) |>
      filter(str_detect(parameter, design_matrix_col )) |>
      select(-design_matrix_col) |>
      rename(design_matrix_col = parameter) |>
      distinct()
    
    data_for_model$intercept_in_design = X[,1] |> unique() |> identical(1)
    
    
    if (data_for_model$intercept_in_design | length(factor_names_variability) == 0) {
      data_for_model$A_intercept_columns = 1
    } else {
      data_for_model$A_intercept_columns = 
        .data_spread |> 
        select(any_of(factor_names[1])) |> 
        distinct() |> 
        nrow()
    }
    
    
    if (data_for_model$intercept_in_design ) {
      data_for_model$B_intercept_columns = 1
    } else {
      data_for_model$B_intercept_columns = 
        .data_spread |> 
        select(any_of(factor_names[1])) |> 
        distinct() |> 
        nrow()
    }
    
    # Default all grouping known (one entry per RE slot; see glm_multi_beta_binomial_generate_data.stan)
    data_for_model$unknown_grouping = rep(0L, N_RE_SLOTS)
    
    # Smooth-term metadata is R-only (mgcv `smoothCon` / `smooth2random`
    # objects, used by prediction / replicate helpers). It is NOT shipped to
    # Stan, so we store it as an attribute on `model_input` (not a list element).
    # Downstream code reads it via `get_smooth_results()`.
    if (length(smooth_pieces$smooth_specs) > 0) {
      attr(data_for_model, "smooth_results") <- list(
        smooth_specs   = smooth_pieces$smooth_specs,
        smooth_re_objs = smooth_pieces$smooth_re_objs,
        smooth_labels  = smooth_pieces$smooth_labels
      )
    }
    
    # Return
    data_for_model
  }



#' Remove standalone numbers while preserving numbers in variable names
#'
#' This function removes standalone numbers (like "2" in "/ 2" or "6" in "/6") 
#' but preserves numbers that are part of variable names (like "1" in "diseaseH1").
#' It respects backquotes to avoid modifying content inside them.
#'
#' @param text_vector A character vector with the strings to be processed.
#' @return A character vector with standalone numbers removed.
#' @noRd
remove_standalone_numbers_ignoring_backquotes <- function(text_vector) {
  # Nested function to handle number removal for a single string
  remove_standalone_numbers <- function(text) {
    inside_backticks <- FALSE
    result <- ""
    skip <- 0
    
    chars <- strsplit(text, "")[[1]]
    for (i in seq_along(chars)) {
      if (skip > 0) {
        skip <- skip - 1
        next
      }
      
      char <- chars[i]
      if (char == "`") {
        inside_backticks <- !inside_backticks
        result <- paste0(result, char)
      } else if (!inside_backticks) {
        # Check if current position starts a number
        remaining_text <- paste(chars[i:length(chars)], collapse = "")
        
        # Match a number at the current position
        number_match <- regexpr("^[0-9]+", remaining_text)
        
        if (attr(number_match, "match.length") > 0 && number_match[1] == 1) {
          number_length <- attr(number_match, "match.length")
          number_value <- substr(remaining_text, 1, number_length)
          
          # Check if this is a standalone number
          # It's standalone if:
          # 1. It's at the beginning of string, OR
          # 2. The character before it is not a letter/digit, AND
          # 3. The character after it is not a letter/digit (or end of string)
          
          prev_char <- if (i == 1) "" else chars[i-1]
          next_char <- if (i + number_length > length(chars)) "" else chars[i + number_length]
          
          is_standalone <- (
            i == 1 || !grepl("[a-zA-Z0-9]", prev_char)
          ) && (
            i + number_length > length(chars) || !grepl("[a-zA-Z0-9]", next_char)
          )
          
          if (is_standalone) {
            # Skip this number
            skip <- number_length - 1
            next
          } else {
            # Keep this number (it's part of a variable name)
            result <- paste0(result, number_value)
            skip <- number_length - 1
            next
          }
        } else {
          result <- paste0(result, char)
        }
      } else {
        result <- paste0(result, char)
      }
    }
    
    return(result)
  }
  
  # Apply the function to each element in the vector
  sapply(text_vector, remove_standalone_numbers)
}

#' @importFrom stringr str_remove_all
#' @importFrom stringr str_split
#' @noRd
contrasts_to_parameter_list = function(contrasts, drop_back_quotes = TRUE){
  
  if(is.null(names(contrasts)))
    names(contrasts) <- contrasts
  
  contrast_list <-
    contrasts |>
    
    # Remove fractions used in multiplication before or after '*'
    str_remove_all_ignoring_if_inside_backquotes("([0-9]+/[0-9]+ ?\\* ?)|(\\* ?[0-9]+/[0-9]+)") |>
    
    # Remove decimals used in multiplication before or after '*'
    str_remove_all_ignoring_if_inside_backquotes("([-+]?[0-9]+\\.[0-9]+ ?\\* ?)|(\\* ?[-+]?[0-9]+\\.[0-9]+)") |>
    
    # Remove fractions used in divisions
    str_remove_all_ignoring_if_inside_backquotes("/ ?[0-9]+") |>
    
    # Remove standalone numerical constants not inside backquotes
    # Custom function to handle this more precisely
    remove_standalone_numbers_ignoring_backquotes() |>
    
    # Split by "+", "-", "*", "/"
    str_split_ignoring_if_inside_backquotes("\\+|-|\\*|/") |>
    unlist() |>
    
    # Remove parentheses and spaces
    str_remove_all_ignoring_if_inside_backquotes("[\\(\\) ]") |>
    
    # Remove empty strings
    {\(x) x[x != ""]}()
  
  if(drop_back_quotes)
    contrast_list <-
    contrast_list |>
    str_remove_all("`")
  
  contrast_list |> unique()
}








#' chatGPT - Remove Specified Regex Pattern from Each String in a Vector
#'
#' This function takes a vector of strings and a regular expression pattern.
#' It removes occurrences of the pattern from each string, except where the pattern
#' is found inside backticks. The function returns a vector of cleaned strings.
#'
#' @param text_vector A character vector with the strings to be processed.
#' @param regex A character string containing a regular expression pattern to be removed
#' from the text.
#'
#' @return A character vector with the regex pattern removed from each string.
#' Occurrences of the pattern inside backticks are not removed.
#'
#' @examples
#' texts <- c("A string with (some) parentheses and `a (parenthesis) inside` backticks",
#'            "Another string with (extra) parentheses")
#' cleaned_texts <- str_remove_all_ignoring_if_inside_backquotes(texts, "\\(")
#' print(cleaned_texts)
#' 
#' @noRd
str_remove_all_ignoring_if_inside_backquotes <- function(text_vector, regex) {
  # Nested function to handle regex removal for a single string
  remove_regex_chars <- function(text, regex) {
    inside_backticks <- FALSE
    result <- ""
    skip <- 0
    
    chars <- strsplit(text, "")[[1]]
    for (i in seq_along(chars)) {
      if (skip > 0) {
        skip <- skip - 1
        next
      }
      
      char <- chars[i]
      if (char == "`") {
        inside_backticks <- !inside_backticks
        result <- paste0(result, char)
      } else if (!inside_backticks) {
        # Check the remaining text against the regex
        remaining_text <- paste(chars[i:length(chars)], collapse = "")
        match <- regexpr(regex, remaining_text)
        
        if (attr(match, "match.length") > 0 && match[1] == 1) {
          # Skip the length of the matched text
          skip <- attr(match, "match.length") - 1
          next
        } else {
          result <- paste0(result, char)
        }
      } else {
        result <- paste0(result, char)
      }
    }
    
    return(result)
  }
  
  # Apply the function to each element in the vector
  sapply(text_vector, remove_regex_chars, regex)
}


#' chatGPT - Split Each String in a Vector by a Specified Regex Pattern
#'
#' This function takes a vector of strings and a regular expression pattern. It splits
#' each string based on the pattern, except where the pattern is found inside backticks.
#' The function returns a list, with each element being a vector of the split segments
#' of the corresponding input string.
#'
#' @param text_vector A character vector with the strings to be processed.
#' @param regex A character string containing a regular expression pattern used for splitting
#' the text.
#'
#' @return A list of character vectors. Each list element corresponds to an input string
#' from `text_vector`, split according to `regex`, excluding occurrences inside backticks.
#'
#' @examples
#' texts <- c("A string with, some, commas, and `a, comma, inside` backticks",
#'            "Another string, with, commas")
#' split_texts <- split_regex_chars_from_vector(texts, ",")
#' print(split_texts)
#' 
#' @noRd
str_split_ignoring_if_inside_backquotes <- function(text_vector, regex) {
  # Nested function to handle regex split for a single string
  split_regex_chars <- function(text, regex) {
    inside_backticks <- FALSE
    result <- c()
    current_segment <- ""
    
    chars <- strsplit(text, "")[[1]]
    for (i in seq_along(chars)) {
      char <- chars[i]
      if (char == "`") {
        inside_backticks <- !inside_backticks
        current_segment <- paste0(current_segment, char)
      } else if (!inside_backticks) {
        # Check the remaining text against the regex
        remaining_text <- paste(chars[i:length(chars)], collapse = "")
        match <- regexpr(regex, remaining_text)
        
        if (attr(match, "match.length") > 0 && match[1] == 1) {
          # Add current segment to result and start a new segment
          result <- c(result, current_segment)
          current_segment <- ""
          # Skip the length of the matched text
          skip <- attr(match, "match.length") - 1
          i <- i + skip
        } else {
          current_segment <- paste0(current_segment, char)
        }
      } else {
        current_segment <- paste0(current_segment, char)
      }
    }
    
    # Add the last segment to the result
    result <- c(result, current_segment)
    return(result)
  }
  
  # Apply the function to each element in the vector
  lapply(text_vector, split_regex_chars, regex)
}

#' Convert array of quosure (e.g. c(col_a, col_b)) into character vector
#'
#' @keywords internal
#' @noRd
#'
#' @importFrom rlang quo_name
#' @importFrom rlang quo_squash
#'
#' @param v A array of quosures (e.g. c(col_a, col_b))
#'
#' @return A character vector
quo_names <- function(v) {
  
  v = quo_name(quo_squash(v))
  gsub('^c\\(|`|\\)$', '', v) |>
    strsplit(', ') |>
    unlist()
}

#' Add class to abject
#'
#' @keywords internal
#' @noRd
#'
#' @param var A tibble
#' @param name A character name of the attribute
#'
#' @return A tibble with an additional attribute
add_class = function(var, name) {
  
  if(!name %in% class(var)) class(var) <- append(class(var),name, after = 0)
  
  var
}

drop_environment <- function(obj) {
  # Check if the object has an environment
  if (!is.null(environment(obj))) {
    environment(obj) <- new.env()
  }
  return(obj)
}


#' Print Tibble in Red
#'
#' This function captures the console output of printing a tibble,
#' colours it in red and returns the coloured text.
#'
#' @param tbl A data frame or tibble to be printed and coloured in red.
#'
#' @return A character string containing the coloured tibble output.
#'
#' @importFrom crayon red
#' @noRd
print_red_tibble <- function(tbl) {
  # Capture the console output of printing the tibble
  example_text <- utils::capture.output(print(tbl))
  
  # Combine all lines into one block and colour it in red
  red(paste(example_text, collapse = "\n"))
}


# This is needed because I have a `sample` argument, that when it is not defined affects the sample() function
sample_seed = function(){
  sample(1e5, 1)
}

#' Inverse softmax transform (log-ratio transform with sum-to-zero normalization)
#' 
#' Transforms proportions to unconstrained (centered log-ratio) scale by applying the inverse
#' of the softmax function. This is the inverse operation of softmax, which converts
#' a vector of real numbers to a probability distribution.
#' 
#' The function:
#' 1. Applies log transform to proportions: log(p_i)
#' 2. Normalizes to sum-to-zero: log(p_i) - mean(log(p))
#' 
#' This normalization matches Stan's `normalize_sum_to_zero()` function and ensures
#' the result is on the same scale as the unconstrained predictors from the model.
#' 
#' @param proportions A numeric vector of proportions (should sum to approximately 1).
#'   Values should be positive and non-zero (log(0) is undefined).
#' 
#' @return A numeric vector of the same length as `proportions`, containing the
#'   unconstrained (centered log-ratio) values normalized to sum-to-zero.
#' 
#' @examples
#' # Example proportions
#' props <- c(0.1, 0.3, 0.6)
#' 
#' # Inverse softmax
#' unconstrained <- inv_softmax(props)
#' 
#' # Verify sum-to-zero property
#' sum(unconstrained)  # Should be approximately 0
#' 
#' @keywords internal
#' @noRd
inv_softmax = function(proportions) {
  # Apply log transform
  log_props = log(proportions)
  # Normalize to sum-to-zero (matching Stan's normalize_sum_to_zero)
  log_props - mean(log_props)
}

#' Handle missing values in a data frame
#'
#' An NA means the covariate is unknown for that row, so it resolves to the
#' average of the fitted covariate: evenly over the levels of a factor, and to
#' the mean of a continuous one.
#'
#' @param data A data frame holding the formula covariates, with categorical
#'   columns already declared as factors over the fitted levels and continuous
#'   columns already z-scored against the fitted rows
#' @param na_level Sentinel factor level that replaces NA in categorical columns
#' @return A data frame with missing values handled:
#'   - categorical: NA becomes a real "NA" level, last in the ordering, which the
#'     caller spreads evenly over the declared levels
#'   - continuous: NA becomes 0
handle_missing_values <- function(data, na_level = "NA") {

  data |>
    mutate(
      # 1) Handle factor/character: turn NA into a real sentinel level, last in the ordering
      across(
        where(~ is.factor(.x) || is.character(.x)),
        ~{
          if (any(is.na(.x))) {
            x_char <- as.character(.x)
            x_char[is.na(x_char)] <- na_level
            
            # A factor keeps its declared order, which is the order the model was
            # fitted with and so decides what the columns are called. Predicted
            # rows arrive already factored over the fitted levels, so a level the
            # rows happen not to contain still gets its design column.
            declared <-
              if (is.factor(.x)) levels(.x)
              else sort(unique(x_char))
            
            factor(x_char, levels = c(setdiff(declared, na_level), na_level))
          } else {
            .x
          }
        }
      ),
      # 2) Handle numeric: z-scoring against the fitted rows puts the fitted mean
      # at 0, so the average effect is 0 whichever rows are being predicted.
      across(where(is.numeric), ~ ifelse(is.na(.x), 0, .x))
    )
}




