test_that("load_model compiles via cmdstan_model without compile or threads", {
  captured <- NULL
  call_count <- 0L

  fake_stan <- tempfile(fileext = ".stan")
  writeLines("parameters { real y; }", fake_stan)
  on.exit(unlink(fake_stan), add = TRUE)

  # Current load_model() requires both source and executable paths to exist
  # before treating a cache entry as a hit (missing exe after reinstall).
  fake_exe <- tempfile(fileext = ".exe")
  file.create(fake_exe)
  on.exit(unlink(fake_exe), add = TRUE)

  fake_mod <- list(
    stan_file = function() fake_stan,
    exe_file = function() fake_exe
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
    find_sccomp_stan_file = function(name) fake_stan
  )
  local_mocked_bindings(
    cmdstan_model = fake_cmdstan_model,
    .package = "cmdstanr"
  )

  cache_dir <- tempfile("sccomp_cache_")
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  # Passing threads = 20 (legacy caller argument) must not forward `threads`
  # or `compile` to cmdstanr::cmdstan_model().
  mod <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, threads = 20)
  )

  expect_equal(call_count, 1L)
  expect_identical(mod$stan_file(), fake_stan)
  expect_identical(captured$stan_file, fake_stan)
  expect_null(captured$exe_file)
  expect_true(isTRUE(captured$force_recompile))
  expect_equal(captured$cpp_options, list(stan_threads = TRUE))
  expect_identical(captured$include_paths, dirname(fake_stan))
  expect_false("compile" %in% names(captured$dots))
  expect_false("threads" %in% names(captured$dots))

  # Second call hits cache without recompiling
  mod_cached <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, threads = 20)
  )
  expect_equal(call_count, 1L)
  expect_identical(mod_cached$stan_file(), fake_stan)

  # force = TRUE bypasses cache and recompiles without compile=/threads=
  mod_forced <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, force = TRUE, threads = 20)
  )
  expect_equal(call_count, 2L)
  expect_identical(mod_forced$stan_file(), fake_stan)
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

test_that("find_sccomp_stan_file prefers packaged stan path", {
  skip_if_not(
    file.exists(system.file("stan", "glm_multi_beta_binomial.stan", package = "sccomp")),
    "sccomp Stan sources not installed in this session"
  )
  path <- find_sccomp_stan_file("glm_multi_beta_binomial")
  expect_true(grepl("glm_multi_beta_binomial\\.stan$", path))
  expect_true(file.exists(path))
})
