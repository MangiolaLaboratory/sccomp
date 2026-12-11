test_that("load_model compiles via stan_package_model without threads argument", {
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
  fake_stan_package_model <- function(name,
                                      package,
                                      compile = FALSE,
                                      force_recompile = FALSE,
                                      cpp_options = list()) {
    call_count <<- call_count + 1L
    captured <<- list(
      name = name,
      package = package,
      compile = compile,
      force_recompile = force_recompile,
      cpp_options = cpp_options
    )
    fake_mod
  }

  local_mocked_bindings(stan_package_model = fake_stan_package_model)

  cache_dir <- tempfile("sccomp_cache_")
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  # Passing threads = 20 (legacy caller argument) must not forward `threads`
  # to stan_package_model() / cmdstanr::cmdstan_model() (strict formals above
  # would throw "unused argument (threads = ...)" if it were forwarded).
  mod <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, threads = 20)
  )

  expect_equal(call_count, 1L)
  expect_identical(mod$stan_file(), fake_stan)
  expect_equal(captured$name, "glm_multi_beta_binomial")
  expect_equal(captured$package, "sccomp")
  expect_true(isTRUE(captured$compile))
  expect_true(isTRUE(captured$force_recompile))
  expect_equal(captured$cpp_options, list(stan_threads = TRUE))
  expect_false("threads" %in% names(captured))

  # Second call hits cache without recompiling
  mod_cached <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, threads = 20)
  )
  expect_equal(call_count, 1L)
  expect_identical(mod_cached$stan_file(), fake_stan)

  # force = TRUE bypasses cache and recompiles without `threads`
  mod_forced <- suppressMessages(
    load_model("glm_multi_beta_binomial", cache_dir = cache_dir, force = TRUE, threads = 20)
  )
  expect_equal(call_count, 2L)
  expect_identical(mod_forced$stan_file(), fake_stan)
})

test_that("load_model does not call stan_package_compile", {
  body_text <- paste(deparse(body(load_model)), collapse = "\n")
  expect_false(grepl("stan_package_compile", body_text, fixed = TRUE))
})
