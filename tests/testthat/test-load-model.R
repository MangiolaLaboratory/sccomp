fake_stan_model_files <- function() {
  fake_stan <- tempfile(fileext = ".stan")
  writeLines("parameters { real y; }", fake_stan)
  fake_exe <- tempfile(fileext = ".exe")
  file.create(fake_exe)
  list(stan = fake_stan, exe = fake_exe)
}

test_that("load_model compiles via cmdstan_model without compile or threads", {
  captured <- NULL
  call_count <- 0L

  files <- fake_stan_model_files()
  on.exit(unlink(c(files$stan, files$exe)), add = TRUE)

  # Cache hits require both source and executable paths. This fake has no
  # $is_current(), matching cmdstanr 0.9, so the path check is enough.
  fake_mod <- list(
    stan_file = function() files$stan,
    exe_file = function() files$exe
  )
  fake_cmdstan_model <- function(stan_file = NULL,
                                 exe_file = NULL,
                                 force_recompile = FALSE,
                                 cpp_options = list(),
                                 include_paths = NULL,
                                 ...) {
    # Strict formals: unused compile=/threads= would error here under cmdstanr 1.0+.
    dots <- list(...)
    if ("compile" %in% names(dots) || "threads" %in% names(dots)) {
      stop("unused argument")
    }
    call_count <<- call_count + 1L
    captured <<- list(
      stan_file = stan_file,
      exe_file = exe_file,
      force_recompile = force_recompile,
      cpp_options = cpp_options,
      include_paths = include_paths,
      dots = dots
    )
    fake_mod
  }

  local_mocked_bindings(
    find_sccomp_stan_file = function(name) files$stan
  )
  local_mocked_bindings(
    cmdstan_model = fake_cmdstan_model,
    .package = "cmdstanr"
  )

  cache_dir <- tempfile("sccomp_cache_")
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  # Passing threads = 20 (legacy caller argument) must not forward `threads`
  # or `compile` to cmdstanr::cmdstan_model(). A cache miss reuses a current
  # executable instead of forcing a rebuild.
  mod <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, threads = 20)
  )

  expect_equal(call_count, 1L)
  expect_identical(mod$stan_file(), files$stan)
  expect_identical(captured$stan_file, files$stan)
  expect_null(captured$exe_file)
  expect_false(isTRUE(captured$force_recompile))
  expect_equal(captured$cpp_options, list(stan_threads = TRUE))
  expect_identical(captured$include_paths, dirname(files$stan))
  expect_false("compile" %in% names(captured$dots))
  expect_false("threads" %in% names(captured$dots))

  # Second call hits cache without recompiling. No $is_current() method.
  mod_cached <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, threads = 20)
  )
  expect_equal(call_count, 1L)
  expect_identical(mod_cached$stan_file(), files$stan)

  # force = TRUE bypasses cache and forces a rebuild without compile=/threads=
  mod_forced <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, force = TRUE, threads = 20)
  )
  expect_equal(call_count, 2L)
  expect_true(isTRUE(captured$force_recompile))
  expect_identical(mod_forced$stan_file(), files$stan)
})

test_that("load_model reloads a cached model when is_current() is false", {
  call_count <- 0L
  # saveRDS() serializes the mock, so the currency flag has to be read at
  # call time rather than closed over from this test environment.
  old_current <- getOption("sccomp_test_model_current")
  options(sccomp_test_model_current = TRUE)
  on.exit(options(sccomp_test_model_current = old_current), add = TRUE)

  files <- fake_stan_model_files()
  on.exit(unlink(c(files$stan, files$exe)), add = TRUE)

  fake_mod <- list(
    stan_file = function() files$stan,
    exe_file = function() files$exe,
    is_current = function() isTRUE(getOption("sccomp_test_model_current"))
  )
  local_mocked_bindings(
    find_sccomp_stan_file = function(name) files$stan
  )
  local_mocked_bindings(
    cmdstan_model = function(stan_file = NULL,
                             exe_file = NULL,
                             force_recompile = FALSE,
                             cpp_options = list(),
                             include_paths = NULL,
                             ...) {
      call_count <<- call_count + 1L
      fake_mod
    },
    .package = "cmdstanr"
  )

  cache_dir <- tempfile("sccomp_cache_")
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir)
  )
  expect_equal(call_count, 1L)

  options(sccomp_test_model_current = FALSE)
  suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir)
  )
  expect_equal(call_count, 2L)

  options(sccomp_test_model_current = TRUE)
  suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir)
  )
  expect_equal(call_count, 2L)
})

test_that("load_model does not call stan_package_model or stan_package_compile", {
  body_text <- paste(deparse(body(load_model)), collapse = "\n")
  expect_false(grepl("stan_package_model", body_text, fixed = TRUE))
  expect_false(grepl("stan_package_compile", body_text, fixed = TRUE))
  expect_true(grepl("cmdstan_model", body_text, fixed = TRUE))
})

test_that("sample_safe recreates via cmdstan_model instead of $compile()", {
  body_text <- paste(deparse(body(sample_safe)), collapse = "\n")
  expect_false(grepl("$compile(", body_text, fixed = TRUE))
  expect_true(grepl("cmdstan_model", body_text, fixed = TRUE))
  expect_true(grepl("force_recompile", body_text, fixed = TRUE))
})

test_that("sample_safe reloads when the executable is missing or out of date", {
  files <- fake_stan_model_files()
  on.exit(unlink(c(files$stan, files$exe)), add = TRUE)

  stale_model <- list(
    stan_file = function() files$stan,
    exe_file = function() files$exe
  )
  fresh_model <- list(
    stan_file = function() files$stan,
    exe_file = function() files$exe,
    id = "fresh"
  )

  captured <- NULL
  local_mocked_bindings(
    cmdstan_model = function(stan_file = NULL,
                             exe_file = NULL,
                             force_recompile = FALSE,
                             cpp_options = list(),
                             include_paths = NULL,
                             ...) {
      captured <<- list(
        stan_file = stan_file,
        force_recompile = force_recompile,
        cpp_options = cpp_options,
        include_paths = include_paths
      )
      fresh_model
    },
    .package = "cmdstanr"
  )

  run_once <- function(message) {
    attempts <- 0L
    fx <- function(model, ...) {
      attempts <<- attempts + 1L
      if (attempts == 1L) {
        stop(message)
      }
      model$id
    }
    suppressMessages(sample_safe(stale_model, fx))
  }

  expect_identical(
    run_once("Model not compiled"),
    "fresh"
  )
  expect_false(isTRUE(captured$force_recompile))
  expect_identical(captured$stan_file, files$stan)
  expect_identical(captured$include_paths, dirname(files$stan))

  expect_identical(
    run_once(paste(
      "The executable is out of date:",
      "  - the executable changed after this model was created",
      "Run cmdstan_model() to rebuild it.",
      sep = "\n"
    )),
    "fresh"
  )
  expect_false(isTRUE(captured$force_recompile))

  expect_error(
    sample_safe(stale_model, function(model, ...) stop("some other failure")),
    "some other failure"
  )
})

test_that("find_sccomp_stan_file prefers packaged stan path", {
  skip_if_not(
    file.exists(system.file("stan", "glm_multi_beta_binomial.stan", package = "sccomp")),
    "sccomp Stan sources not installed in this session"
  )
  path <- find_sccomp_stan_file("glm_multi_beta_binomial")
  expect_true(grepl("glm_multi_beta_binomial\\.stan$", path))
  expect_true(file.exists(path))
})
