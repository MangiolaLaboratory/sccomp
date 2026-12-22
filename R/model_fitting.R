#' @importFrom readr write_file
fit_model = function(
    data_for_model, model_name, censoring_iteration = 1, cores = detectCores(), quantile = 0.95,
    warmup_samples = 300, approximate_posterior_inference = NULL, inference_method, verbose = TRUE,
    seed , pars = c("beta", "alpha", "prec_sd", "prec_intercept_1", "prec_slope_1",
                    "prec_intercept_2", "prec_slope_2"), output_samples = NULL, chains=NULL, max_sampling_iterations = 20000,
    output_directory = "sccomp_draws_files",
    sig_figs = 9,
    cache_stan_model = sccomp_stan_models_cache_dir,
    ...
)
{
  
  # # if analysis approximated
  # # If posterior analysis is approximated I just need enough
  # how_many_posterior_draws_practical = ifelse(approximate_posterior_analysis, 1000, how_many_posterior_draws)
  # additional_parameters_to_save = additional_parameters_to_save %>% c("lambda_log_param", "sigma_raw") %>% unique
  
  
  # Find number of draws
  draws_supporting_quantile = 50
  if(is.null(output_samples)){
    
    output_samples =
      (draws_supporting_quantile/((1-quantile)/2)) %>% # /2 because I have two tails
      max(4000) 
    
    if(output_samples > max_sampling_iterations) {
      # message("sccomp says: the number of draws used to defined quantiles of the posterior distribution is capped to 20K.") # This means that for very low probability threshold the quantile could become unreliable. We suggest to limit the probability threshold between 0.1 and 0.01")
      output_samples = max_sampling_iterations
      
    }}
  
  # Find optimal number of chains
  if(is.null(chains))
    chains =
      find_optimal_number_of_chains(
        how_many_posterior_draws = output_samples,
        warmup = warmup_samples,
        parallelisation_start_penalty = 100
      ) %>%
      min(cores)
  
  # chains = 3

  init_list = list(
    alpha = matrix(c(rep(5, data_for_model$M),
                     rep(0, (data_for_model$A - 1) * data_for_model$M)),
                   nrow = data_for_model$A, byrow = TRUE),
    beta_raw = matrix(0, data_for_model$C, data_for_model$M),
    log_prec_sd = rep(0, data_for_model$A),
    mix_p = 0.5
  )

  has_variability_intercept <- isTRUE(as.logical(data_for_model$intercept_in_design))
  bimodal <- data_for_model$bimodal_mean_variability_association == 1L
  intercept_init <- if (bimodal) c(4, 5) else c(4)
  non_intercept_init <- if (bimodal) c(0, 1) else c(0)

  init_list$prec_intercept <-
    if (has_variability_intercept) {
      c(list(intercept_init), rep(list(non_intercept_init), data_for_model$A - 1L))
    } else {
      rep(list(intercept_init), data_for_model$A)
    }

  init_list$prec_slope_1 = rep(0, data_for_model$A)
  if (bimodal) {
    init_list$prec_slope_2 = rep(0, data_for_model$A)
  }

  # Random effect inits - one per non-empty random-effect slot.
  # Each slot gets zero-initialised raws and the identity Cholesky factor
  # of an identity correlation matrix, repeated for each of the M groups.
  if (data_for_model$n_random_eff > 0) {
    init_list$zero_random_effect = rep(0, size = 1) |> as.array()
    
    for (k in seq_len(N_RE_SLOTS)) {
      if (data_for_model$ncol_X_random_eff[k] == 0) next
      K = data_for_model$how_many_factors_in_random_design[k]
      
      init_list[[paste0("random_effect_raw_", k)]] =
        matrix(0, data_for_model$ncol_X_random_eff[k], data_for_model$M)
      init_list[[paste0("random_effect_sigma_raw_", k)]] =
        matrix(0, data_for_model$M, K)
      # Constrained Cholesky factor of an identity correlation matrix.
      sigma_correlation_init = array(0, dim = c(data_for_model$M, K, K))
      for (factor_index in seq_len(K)) {
        sigma_correlation_init[, factor_index, factor_index] = 1
      }
      init_list[[paste0("sigma_correlation_factor_", k)]] = sigma_correlation_init
    }
  }

  init = map(1:chains, ~ init_list) %>%
    setNames(as.character(1:chains))

  #output_directory = "sccomp_draws_files"
  dir.create(output_directory, showWarnings = FALSE)

  # Fit
  mod = load_model(model_name, threads = cores, cache_dir = cache_stan_model)

  # Avoid 0 proportions
  if(data_for_model$is_proportion && min(data_for_model$y_proportion)==0){
    warning("sccomp says: your proportion values include 0. Assuming that 0s derive from a precision threshold (e.g. deconvolution), 0s are converted to the smaller non 0 proportion value.")
    data_for_model$y_proportion[data_for_model$y_proportion==0] =
      min(data_for_model$y_proportion[data_for_model$y_proportion>0])
  }

  if(inference_method == "hmc"){

 # tryCatch({
    # cmdstanr 1.0 supervises this CmdStan process. Close the supervisor
    # fifos before the fit returns, including when sample() errors.
    on.exit(kill_cmdstan_supervisor(), add = TRUE)
    mod$sample(
        data = data_for_model[names(mod$variables()$data)],
        chains = chains,
        parallel_chains = chains,
        threads_per_chain = ceiling(cores/chains),
        iter_warmup = warmup_samples,
        iter_sampling = as.integer(output_samples /chains),
        #refresh = ifelse(verbose, 1000, 0),
        seed = seed,
        save_warmup = FALSE,
        init = init,
        output_dir = output_directory,
        show_messages = verbose,
        sig_figs = sig_figs,
        show_exceptions = verbose,
        ...
      ) 
      

    
  } else{
    
    if(inference_method=="pathfinder") init = pf
    else if(inference_method=="variational") init = list(init_list)
    
    vb_iterative(
      mod,
      model_name = model_name,
      output_samples = output_samples ,
      iter = 10000,
      tol_rel_obj = 0.01,
      data = data_for_model, refresh = ifelse(verbose, 1000, 0),
      seed = seed,
      output_dir = output_directory,
      init = init,
      inference_method = inference_method, 
      cores = cores,
      psis_resample = FALSE, 
      verbose = verbose,
      sig_figs = sig_figs,
      cache_stan_model = cache_stan_model,
      show_exceptions = FALSE,
      ...
    ) 
    
  }
  
  
  
}

get_model_from_data = function(file_compiled_model, model_code){
  if(file.exists(file_compiled_model))
    readRDS(file_compiled_model)
  else {
    model_generate = stan_model(model_code = model_code)
    model_generate  %>% saveRDS(file_compiled_model)
    model_generate
    
  }
}

#' Load, Compile, and Cache a Stan Model
#'
#' Loads a cached CmdStan model when available. Otherwise locates the Stan
#' source in the `sccomp` package, compiles it with `cmdstanr::cmdstan_model()`,
#' and saves the model object to the cache for future use.
#'
#' @param name A character string representing the name of the Stan model (without the `.stan` extension).
#' @param cache_dir A character string representing the path to the cache directory where compiled models are saved.
#' Defaults to `sccomp_stan_models_cache_dir`.
#' @param force A logical value. If `TRUE`, the model will be recompiled even if it exists in the cache.
#' Defaults to `FALSE`.
#' @param threads Deprecated and ignored. Kept for backwards compatibility;
#' multi-threading is enabled at compile time via `cpp_options = list(stan_threads = TRUE)`.
#'
#' @return A compiled Stan model object from `cmdstanr`.
#'
#' @noRd
#'
#' @examples
#' \donttest{
#'   model <- load_model("glm_multi_beta_binomial", "~/cache", force = FALSE)
#' }
load_model <- function(name, cache_dir = sccomp_stan_models_cache_dir, force=FALSE, threads = 1) {

  # Handle cache directory - always add version to ensure version isolation
  sccomp_version <- as.character(packageVersion("sccomp"))
  cache_dir <- file.path(cache_dir, sccomp_version)

  # RDS compiled model
  cache_dir |> dir.create(showWarnings = FALSE, recursive = TRUE)
  cache_file <- file.path(cache_dir, paste0(name, ".rds"))

  if (file.exists(cache_file) && !force) {
    mod <- readRDS(cache_file)
    stan_file <- tryCatch(mod$stan_file(), error = function(e) "")
    exe_file  <- tryCatch(mod$exe_file(),  error = function(e) "")

    exists_and_set <- function(path) !is.null(path) && nzchar(path) && file.exists(path)

    # The cache holds only the CmdStanModel object; the executable it points at
    # lives in the package's own `inst/stan`, which a reinstall replaces. The
    # cache directory is keyed by package version, so a dev build installed
    # without a version bump leaves an entry whose binary is gone. Returning it
    # would look like a cache hit and then fail at first use. cmdstanr 1.0 also
    # rejects a cached model when the shared executable was rewritten after that
    # object was created ("the executable is out of date"). `$is_current()` is
    # the 1.0 check for that case; cmdstanr 0.9 has no such method, so a missing
    # method falls back to the path check. Treat a missing or stale binary as a
    # cache miss and take the compile path below, which sets include paths.
    if (exists_and_set(stan_file) && exists_and_set(exe_file) &&
        cached_cmdstan_model_is_current(mod)) {
      message("Loading model from cache...")
      return(mod)
    } else {
      if (!exists_and_set(stan_file))
        message("Cached model missing source Stan file. Recompiling...")
      else if (!exists_and_set(exe_file))
        message("Cached model missing its compiled executable. Recompiling...")
      else
        message("Cached model executable is out of date. Reloading...")

      # Drop this entry only. clear_stan_model_cache() removes the whole
      # version directory, which both throws away the other models' caches and
      # deletes the directory `saveRDS()` below is about to write into.
      file.remove(cache_file)
    }
  }

  # If loading the precompiled model fails, compile the Stan model from the package
  message("Precompiled model not found. Compiling the model...")

  # Call cmdstanr::cmdstan_model() directly. Do not use
  # instantiate::stan_package_model() under instantiate 0.2.3: that version
  # always forwards compile= (and both stan_file + exe_file) into
  # cmdstan_model(), which fails on cmdstanr 1.0.0 (compile= removed; both
  # file args rejected). Do not pass threads= (removed in cmdstanr 0.9.0.9000+).
  stan_file <- find_sccomp_stan_file(name)
  # force = TRUE skips the RDS cache and rebuilds the executable. Otherwise
  # let cmdstanr reuse an executable that is already current. force_recompile
  # is accepted by cmdstanr 0.9 through cmdstan_model()'s `...` and by 1.0 as
  # a named argument. Do not pass compile=.
  mod <- cmdstanr::cmdstan_model(
    stan_file = stan_file,
    force_recompile = isTRUE(force),
    cpp_options = list(stan_threads = TRUE),
    include_paths = dirname(stan_file)
  ) |> suppressWarnings()

  # Save the compiled model object to cache. Re-assert the directory: a
  # concurrent clear_stan_model_cache() may have removed it since we started.
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(mod, file = cache_file)
  message("Model compiled and saved to cache successfully.")

  return(mod)

}

# cmdstanr 1.0 exposes CmdStanModel$is_current(). cmdstanr 0.9 does not, and a
# deserialized or mocked model may lack the method. Absence means the caller
# should keep the path-exists check rather than call a missing method.
cached_cmdstan_model_is_current <- function(mod) {
  is_current_method <- tryCatch(mod$is_current, error = function(e) NULL)
  if (!is.function(is_current_method)) {
    return(TRUE)
  }
  isTRUE(tryCatch(is_current_method(), error = function(e) FALSE))
}

#' Locate a packaged Stan model source file
#'
#' Prefers `inst/stan` (sccomp's layout) and falls back to instantiate's
#' installed `bin/stan` path when present.
#'
#' @param name Model base name without `.stan`
#' @return Absolute path to the `.stan` file
#' @noRd
find_sccomp_stan_file <- function(name) {
  candidates <- c(
    system.file("stan", paste0(name, ".stan"), package = "sccomp", mustWork = FALSE),
    system.file("bin", "stan", paste0(name, ".stan"), package = "sccomp", mustWork = FALSE)
  )
  for (path in candidates) {
    if (nzchar(path) && file.exists(path)) {
      return(path)
    }
  }
  stop(
    "Stan model file \"", name, ".stan\" not found in package sccomp ",
    "(tried inst/stan and bin/stan).",
    call. = FALSE
  )
}

#' Check and Install cmdstanr and CmdStan
#'
#' This function checks if the `cmdstanr` package (version 0.9.0 or higher) and CmdStan are installed.
#' If they are not installed, it installs them automatically in non-interactive sessions
#' or asks for permission to install them in interactive sessions.
#'
#' The function requires cmdstanr version 0.9.0 or higher for support of the new `sum_to_zero_vector` type.
#'
#' @importFrom instantiate stan_cmdstan_exists
#' @importFrom rlang check_installed
#' @importFrom rlang abort
#' @importFrom rlang check_installed
#' @return NULL
#'
#' @noRd
check_and_install_cmdstanr <- function() {

  # Check if cmdstanr is installed
  # from https://github.com/wlandau/instantiate/blob/33989d74c26f349e292e5efc11c267b3a1b71d3f/R/utils_assert.R#L114

  # tryCatch(
    rlang::check_installed(
      pkg = "cmdstanr",
      version = "0.9.0",
      reason = paste(
        "The {cmdstanr} package is required in order to install",
        "CmdStan and run Stan models. Please install it manually using",
        "install.packages(pkgs = \"cmdstanr\",",
        "repos = c(\"https://mc-stan.org/r-packages/\", getOption(\"repos\"))"
      ),

      # I have to see if Bioconductor is compatible with this
      action = function(...) install.packages(..., repos = c('https://stan-dev.r-universe.dev', 'https://cloud.r-project.org'))
    )
  #   ,
  #   error = function(e) {
  #     clear_stan_model_cache()
  #     stan_error(conditionMessage(e))
  #   }
  # )


  # Check if CmdStan is installed
  if (!stan_cmdstan_exists()) {

    clear_stan_model_cache()

    stop(
      "cmdstan is required to proceed.\n\n",
      "You can install CmdStan by running the following command:\n",
      "cmdstanr::check_cmdstan_toolchain(fix = TRUE)\n",
      "cmdstanr::install_cmdstan()\n",
      "This will install the latest version of CmdStan. For more information, visit:\n",
      "https://mc-stan.org/users/interfaces/cmdstan"
    )
  }
}

#' vb_iterative
#'
#' @description Runs iteratively variational bayes until it suceeds
#'
#'
#' @keywords internal
#' @noRd
#'
#' @param model A Stan model
#' @param output_samples An integer of how many samples from posteriors
#' @param iter An integer of how many max iterations
#' @param tol_rel_obj A real
#' @param additional_parameters_to_save A character vector
#' @param data A data frame
#' @param seed An integer
#' @param sig_figs Number of significant figures to use for Stan model output. Default is 9.
#' @param ... List of paramaters for vb function of Stan
#'
#' @return A Stan fit object
#'
vb_iterative = function(model,
                        model_name,
                        output_samples,
                        iter,
                        tol_rel_obj,
                        additional_parameters_to_save = c(),
                        data,
                        output_dir = output_dir,
                        seed,
                        init = "random",
                        inference_method,
                        cores = 1,
                        verbose = TRUE,
                        psis_resample = FALSE,
                        sig_figs = 9,
                        cache_stan_model = sccomp_stan_models_cache_dir,
                        ...) {
  res = NULL
  i = 0
  while  (is.null(res) & i < 5) {
    res = tryCatch({

      if(inference_method=="pathfinder")
        my_res = model |>
          sample_safe(
            pathfinder_fx,
            data = data[names(model$variables()$data)],
            tol_rel_obj = tol_rel_obj,
            output_dir = output_dir,
            seed = seed+i,
            # init = init,
            num_paths=50,
            threads = cores,
            single_path_draws = output_samples / 50 ,
            max_lbfgs_iters=100,
            history_size = 100,
            show_messages = verbose,
            psis_resample = psis_resample,
            sig_figs = sig_figs,
            ...
          )

      else if(inference_method=="variational")
        my_res = model |>
          sample_safe(
            variational_fx,
            data = data[names(model$variables()$data)],
            # cmdstanr 1.0.0 renamed output_samples -> draws
            draws = output_samples,
            iter = iter,
            tol_rel_obj = tol_rel_obj,
            output_dir = output_dir,
            seed = seed+i,
            init = init,
            show_messages = verbose,
            threads = cores,
            sig_figs = sig_figs,
            ...
          )

      boolFalse <- TRUE
      return(my_res)
    },
    error = function(e) {
      if(e$message |> str_detect("The Stan file used to create the `CmdStanModel` object does not exist\\.")) {
        clear_stan_model_cache()
        model <<-  load_model(model_name, force=TRUE, threads = cores, cache_dir = cache_stan_model)
      }
      else writeLines(sprintf("Further attempt with Variational Bayes: %s", e))

      return(NULL)
    },
    finally = {
    })
    i = i + 1
  }
  
  if(is.null(res)) stop(sprintf("sccomp says: variational Bayes did not converge after %s attempts. Please use variational_inference = FALSE for a HMC fitting.", i))
  
  return(res)
}

#' Choose the number of chains baed on how many draws we need from the posterior distribution
#' Because there is a fix cost (warmup) to starting a new chain,
#' we need to use the minimum amount that we can parallelise
#' @param how_many_posterior_draws A real number of posterior draws needed
#' @param max_number_to_check A sane upper plateau
#'
#' @keywords internal
#' @noRd
#'
#' @return A Stan fit object
find_optimal_number_of_chains = function(how_many_posterior_draws = 100,
                                         max_number_to_check = 100, warmup = 200, parallelisation_start_penalty = 100) {
  
  
  
  # Define the variables as NULL to avoid CRAN NOTES
  chains <- NULL
  
  
  chains_df =
    tibble(chains = seq_len(max_number_to_check)) %>%
    mutate(tot = (how_many_posterior_draws / chains) + warmup + (parallelisation_start_penalty * chains))
  
  d1 <- diff(chains_df$tot) / diff(seq_len(nrow(chains_df))) # first derivative
  abs(d1) %>% order() %>% .[1] # Find derivative == 0
  
  
}



sample_safe <- function(model, fx, ...) {
  tryCatch(
    {
      # Attempt to run the arbitrary fx with additional arguments
      result <- fx(model, ...)
      return(result)
    },
    error = function(e) {
      # cmdstanr 0.9 reports a missing executable as "Model not compiled".
      # cmdstanr 1.0 reports a rewritten executable as "The executable is out
      # of date". Recreate the model in both cases, then retry.
      if (cmdstan_model_needs_rebuild(e$message)) {
        message("Stan model executable is missing or out of date. Reloading.")

        # cmdstanr 1.0.0 removed the compile method on CmdStanModel; recreate
        # via cmdstan_model() instead. include_paths must be explicit so
        # `#include common_functions.stan` resolves (it sits beside the .stan).
        # force_recompile = FALSE lets cmdstanr reuse an executable that is
        # already current, including one rewritten by a later compile.
        stan_file <- tryCatch(model$stan_file(), error = function(err) NULL)
        if (is.null(stan_file) || !nzchar(stan_file) || !file.exists(stan_file)) {
          stop(e)
        }
        include_paths <- dirname(stan_file)

        model <- cmdstanr::cmdstan_model(
          stan_file = stan_file,
          force_recompile = FALSE,
          cpp_options = list(stan_threads = TRUE),
          include_paths = include_paths
        )
        # Retry the arbitrary fx with additional arguments
        result <- fx(model, ...)
        return(result)
      } else {
        # If a different error, rethrow the error
        stop(e)
      }
    }
  )
}


cmdstan_model_needs_rebuild <- function(message) {
  grepl("Model not compiled", message, fixed = TRUE) ||
    grepl("executable is out of date", message, ignore.case = TRUE)
}

sample_fx <- function(model, ...) {
  on.exit(kill_cmdstan_supervisor(), add = TRUE)
  model$sample(...)
}

pathfinder_fx <- function(model, ...) {
  on.exit(kill_cmdstan_supervisor(), add = TRUE)
  model$pathfinder(...)
}

variational_fx <- function(model, ...) {
  on.exit(kill_cmdstan_supervisor(), add = TRUE)
  model$variational(...)
}

generate_quantities_fx <- function(model, ...) {
  on.exit(kill_cmdstan_supervisor(), add = TRUE)
  model$generate_quantities(...)
}

# cmdstanr 1.0 starts CmdStan with supervise = TRUE. processx then keeps
# the supervisor stdin and stdout fifos open for the rest of the R session.
# R CMD check --as-cran fails an example when those connections are still
# open. cmdstanr 0.9 does not start this supervisor. supervisor_kill() is a
# no-op when the supervisor was never started.
kill_cmdstan_supervisor <- function() {
  if (!requireNamespace("processx", quietly = TRUE)) {
    return(invisible(NULL))
  }
  if (!exists(
    "supervisor_kill",
    envir = asNamespace("processx"),
    mode = "function",
    inherits = FALSE
  )) {
    return(invisible(NULL))
  }
  processx::supervisor_kill()
  invisible(NULL)
}