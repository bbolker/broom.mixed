stopifnot(require("testthat"), require("broom.mixed"))

test_that("tidy.brmsfit keeps sigma predictors among the fixed effects", {
  skip_if_not_installed("brms")
  skip_if_not_installed("rstan")

  fixture <- new.env()
  load(system.file("extdata", "brms_example.rda", package = "broom.mixed"),
       envir = fixture)
  parameters <- c("b_Intercept", "b_sigma_Intercept", "b_Days", "b_sigma_Days",
                  "sd_Subject__Intercept", "Intercept_sigma")
  draws <- posterior::as_draws_matrix(
    matrix(seq_len(24), nrow = 4, dimnames = list(NULL, parameters))
  )
  draws_for_fit <- function(x, variable = NULL, regex = FALSE, ...) {
    posterior::as_draws_array(
      posterior::subset_draws(draws, variable = variable, regex = regex)
    )
  }
  ns <- asNamespace("posterior")
  original <- utils::getS3method("as_draws_array", "brmsfit", envir = ns)
  tidy_with_draws <- function(x) {
    on.exit(registerS3method("as_draws_array", "brmsfit", original, envir = ns))
    registerS3method("as_draws_array", "brmsfit", draws_for_fit, envir = ns)
    suppressWarnings(tidy(x))
  }

  result <- tidy_with_draws(fixture$brms_RE)
  expect_identical(utils::getS3method("as_draws_array", "brmsfit", envir = ns),
                   original)
  expect_identical(result$effect, c(rep("fixed", 4), "ran_pars"))
  expect_identical(result$group, c(rep(NA_character_, 4), "Subject"))
  expect_identical(result$term, c("(Intercept)", "sigma_(Intercept)", "Days",
                                  "sigma_Days", "sd__(Intercept)"))
  expect_equal(unname(result$estimate), unname(colMeans(draws)[1:5]))
})

if (require(brms, quietly = TRUE) && require(rstanarm, quietly=TRUE)) {
  load(system.file("extdata", "brms_example.rda",
    package = "broom.mixed",
    mustWork = TRUE
    ))

  ## GH #87
  tt <- suppressWarnings(tidy(brms_multi,conf.int=TRUE))
  expect_true(all(c("conf.low","conf.high") %in%
                  names(tt)))

  ## GH #101
  gg <- glance(brms_noran)
  expect_equal(names(gg),c("algorithm","pss","nobs","sigma"))


  ## Check the descriptive columns of tidy summaries
  ### brms_RE
  expected <- tibble::tribble(
     ~effect, ~component,     ~group,                         ~term,
     "fixed",     "cond",         NA,                 "(Intercept)",
     "fixed",     "cond",         NA,                  "Days_extra",
  "ran_pars",     "cond",  "Subject",             "sd__(Intercept)",
  "ran_pars",     "cond",  "Subject",              "sd__Days_extra",
  "ran_pars",     "cond",  "Subject", "cor__(Intercept).Days_extra",
  "ran_pars",     "cond", "Residual",             "sd__Observation"
  )
  observed <- suppressWarnings(tidy(brms_RE))
  expect_equal(observed[, 1:4], expected)
  ### brms_noran
  expected <- tibble::tribble(
     ~effect, ~component,     ~group,             ~term,
     "fixed",     "cond",         NA,     "(Intercept)",
     "fixed",     "cond",         NA,              "wt",
  "ran_pars",     "cond", "Residual", "sd__Observation"
  )
  observed <- suppressWarnings(tidy(brms_noran))
  expect_equal(observed[, 1:4], expected)
  ### brms_brm_fit4
  expected <- tibble::tribble(
  ~effect, ~component, ~group,         ~term,
  "fixed",     "cond",     NA, "(Intercept)",
  "fixed",     "cond",     NA,           "x"
  )
  observed <- suppressWarnings(tidy(brms_brm_fit4))
  expect_equal(observed[, 1:4], expected)


  expect_error(suppressWarnings(tidy(brms_multi, effects = "junk")))
}
