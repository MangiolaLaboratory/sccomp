test_that("CmdStan launch wrappers close the processx supervisor", {
  wrappers <- list(
    sample_fx = sample_fx,
    pathfinder_fx = pathfinder_fx,
    variational_fx = variational_fx,
    generate_quantities_fx = generate_quantities_fx
  )

  for (nm in names(wrappers)) {
    body_text <- paste(deparse(body(wrappers[[nm]])), collapse = "\n")
    expect_true(
      grepl("kill_cmdstan_supervisor", body_text, fixed = TRUE),
      info = nm
    )
  }

  fit_body <- paste(deparse(body(fit_model)), collapse = "\n")
  expect_true(grepl("kill_cmdstan_supervisor", fit_body, fixed = TRUE))
  expect_false(grepl("closeAllConnections", fit_body, fixed = TRUE))
  expect_false(grepl("supervise = FALSE", fit_body, fixed = TRUE))
})

test_that("kill_cmdstan_supervisor closes supervisor fifos left by a supervised process", {
  skip_if_not_installed("processx")
  skip_if_not(
    exists(
      "supervisor_kill",
      envir = asNamespace("processx"),
      mode = "function",
      inherits = FALSE
    )
  )

  open_supervisor_fifos <- function() {
    cons <- showConnections()
    if (!nrow(cons)) {
      return(character())
    }
    paths <- cons[, "description"]
    classes <- cons[, "class"]
    paths[classes == "fifo" & grepl("supervisor_std(in|out)", paths)]
  }

  on.exit(kill_cmdstan_supervisor(), add = TRUE)

  # A supervised child is what cmdstanr 1.0 starts. The supervisor fifos
  # stay open after the child exits.
  child <- processx::process$new(
    "sleep",
    "0.2",
    supervise = TRUE,
    stdout = "|",
    stderr = "|"
  )
  child$wait()

  if (.Platform$OS.type == "unix") {
    expect_true(length(open_supervisor_fifos()) >= 1L)
  }

  kill_cmdstan_supervisor()
  expect_equal(open_supervisor_fifos(), character())
})

test_that("kill_cmdstan_supervisor is safe when the supervisor was never started", {
  expect_silent(kill_cmdstan_supervisor())
  expect_silent(kill_cmdstan_supervisor())
})
