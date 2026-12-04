# tests/testthat/test-wizard-deprecation.R
#
# The configuration wizards have been removed. These tests pin the two halves
# of that:
#   - every old wizard entry point still stops with a notice (run.R --wizard,
#     run.R --new, the interactive menu, and wizard.html opened directly);
#   - running an existing YAML config through run.R is unchanged.
# main() is evaluated out of run.R with its collaborators stubbed, so nothing
# here starts a server, prompts, or runs the pipeline.

deprecation_repo_root <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = FALSE)

# main() from run.R in an environment where the command line, the session type
# and everything main() would start are stubs that record what was reached.
# run.R cannot be sourced: it ends by calling main().
run_main_with <- function(args, interactive = FALSE, menu_choice = 1L) {
  env <- new.env(parent = globalenv())
  exprs <- parse(file.path(deprecation_repo_root, "run.R"), keep.source = FALSE,
                 encoding = "UTF-8")
  for (e in exprs) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% c("main", "stop_wizard_deprecated", "cli_header")) {
      eval(e, env)
    }
  }

  env$reached <- character(0)
  env$pipeline_call <- NULL
  reach <- function(what) env$reached <- c(env$reached, what)

  env$commandArgs <- function(...) args
  env$interactive <- function() interactive
  env$ask_choice <- function(...) menu_choice
  env$ask_yn <- function(...) { reach("ask_yn"); FALSE }
  env$ask <- function(...) { reach("ask"); "1" }
  env$run_pipeline <- function(config_path, fresh = FALSE) {
    reach("run_pipeline")
    env$pipeline_call <- list(config_path = config_path, fresh = fresh)
    invisible(NULL)
  }

  env$error <- tryCatch({
    utils::capture.output(env$main())
    NULL
  }, error = function(e) conditionMessage(e))
  env
}

expect_wizard_blocked <- function(run) {
  expect_match(run$error, "configuration wizards are discontinued", fixed = TRUE)
  expect_match(run$error, "config/templates/", fixed = TRUE)
  # Stopped before any prompt or pipeline run.
  expect_identical(run$reached, character(0))
}

test_that("the deprecation notice names the template route and stops", {
  env <- run_main_with("--help")
  out <- utils::capture.output(err <- tryCatch(env$stop_wizard_deprecated(),
                                               error = function(e) conditionMessage(e)))
  expect_match(err, "config/templates/", fixed = TRUE)
  expect_match(err, "Rscript run.R --config", fixed = TRUE)
  expect_true(any(grepl("config/templates/", out, fixed = TRUE)))
  expect_true(any(grepl("Rscript run.R --config", out, fixed = TRUE)))
})

test_that("run.R --wizard is blocked before the wizard server code", {
  expect_wizard_blocked(run_main_with("--wizard"))
})

test_that("run.R --new is blocked before the terminal wizard", {
  expect_wizard_blocked(run_main_with("--new"))
  # Also when combined with a flag that is otherwise valid.
  expect_wizard_blocked(run_main_with(c("--new", "--fresh")))
})

test_that("the interactive menu no longer falls back to the wizard", {
  expect_wizard_blocked(run_main_with(character(0), interactive = TRUE, menu_choice = 1L))
})

test_that("--help lists the YAML route and not the wizards", {
  run <- run_main_with("--help")
  expect_null(run$error)
  expect_identical(run$reached, character(0))

  help_text <- utils::capture.output(run$main())
  expect_true(any(grepl("Rscript run.R --config", help_text, fixed = TRUE)))
  expect_true(any(grepl("config/templates/", help_text, fixed = TRUE)))
  expect_false(any(grepl("Rscript run.R --(wizard|new)", help_text)))
})

test_that("running an existing config is unaffected", {
  run <- run_main_with(c("--config", "my/config.yaml"))
  expect_null(run$error)
  expect_identical(run$reached, "run_pipeline")
  expect_identical(run$pipeline_call, list(config_path = "my/config.yaml", fresh = FALSE))

  run <- run_main_with(c("--config", "my/config.yaml", "--fresh"))
  expect_null(run$error)
  expect_identical(run$pipeline_call, list(config_path = "my/config.yaml", fresh = TRUE))
})

test_that("re-running the configured project is unaffected", {
  withr::local_envvar(MULTIOMICS_CONFIG = "env/config.yaml")

  run <- run_main_with("--fresh")
  expect_null(run$error)
  expect_identical(run$reached, "run_pipeline")
  expect_identical(run$pipeline_call, list(config_path = "env/config.yaml", fresh = TRUE))

  run <- run_main_with(character(0), interactive = FALSE)
  expect_null(run$error)
  expect_identical(run$reached, "run_pipeline")
  expect_identical(run$pipeline_call, list(config_path = "env/config.yaml", fresh = FALSE))
})

test_that("run.R keeps no wizard code behind the notice", {
  exprs <- parse(file.path(deprecation_repo_root, "run.R"), keep.source = FALSE,
                 encoding = "UTF-8")
  defined <- unlist(lapply(exprs, function(e) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) as.character(e[[2]])
  }))
  expect_false(any(startsWith(defined, "wizard_")))
  src <- readLines(file.path(deprecation_repo_root, "run.R"), warn = FALSE, encoding = "UTF-8")
  expect_false(any(grepl("httpuv::|wizard.html", src, fixed = FALSE)))
})

# ---- wizard.html opened directly --------------------------------------------

test_that("wizard.html shows only the notice, with no wizard code left", {
  html <- readLines(file.path(deprecation_repo_root, "wizard.html"), warn = FALSE,
                    encoding = "UTF-8")

  notice <- grep("id=\"wizard_deprecated\"", html, fixed = TRUE)
  expect_length(notice, 1L)
  expect_true(any(grepl("config/templates/", html[notice:(notice + 10L)], fixed = TRUE)))
  expect_true(any(grepl("Rscript run.R --config", html, fixed = TRUE)))

  # A static page: nothing that could build, save or run a config.
  expect_false(any(grepl("<script|<form|<input|onclick=", html, ignore.case = TRUE)))
})
