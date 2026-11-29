
stopifnot(require("testthat"), require("broom.mixed"))
## test tidy, augment, glance methods from lme4-tidiers.R

if (require(lme4, quietly = TRUE)) {
  load(system.file("extdata", "lme4_example.rda",
    package = "broom.mixed",
    mustWork = TRUE
    ))

  d <- as.data.frame(ChickWeight)
  colnames(d) <- c("y", "x", "subj", "tx")
  fit <<- lmer(y ~ tx * x + (x | subj), data = d)

  cnms <- c("(Intercept)", "tx2", "tx3", "tx4", "x",
        "tx2:x", "tx3:x", "tx4:x",
        "sd__(Intercept)",
        "cor__(Intercept).x",
        "sd__x",
        "sd__Observation"
        )
  if (packageVersion("lme4") >= "2.0.0") {
    cnms <- cnms[c(1:9, 11, 10, 12)]
  }

  test_that("tidy works on lme4 fits", {
    td <- tidy(fit)
    ## FIXME: fails if lmerTest has been loaded previously ...
    expect_equal(dim(td), c(12, 6))
    expect_equal(
      names(td),
      c(
        "effect", "group", "term", "estimate",
        "std.error", "statistic"
      )
    )
    expect_equal(
      td$term,
      cnms
    )
  })
  
  test_that("tidy/glance works on glmer fits", {
    gm <- glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
      cbpp, binomial,
      nAGQ = 0
    )
    ggm <- broom::glance(gm)
    expect_equal(names(ggm), c("nobs", "sigma", "logLik", "AIC", "BIC", "deviance", "df.residual"))
    td <- tidy(gm)
    expect_equal(
      names(td),
      c(
        "effect", "group", "term", "estimate",
        "std.error", "statistic", "p.value"
      )
    )
    td_ran <- tidy(gm, "ran_pars")
    expect_equal(names(td_ran), c("effect", "group", "term", "estimate"))
  })

  test_that("glance includes deviance iff method='ML'", {
    expect(!("deviance" %in% names(glance(lmm0))),"deviance not included")
    expect("REMLcrit" %in% names(glance(lmm0)),"REMLcrit not included")
    expect("deviance" %in% names(glance(lmm0ML)),"deviance not included")
  })


  test_that("tidy works on non-linear fits", {
    startvec <- c(Asym = 200, xmid = 725, scal = 350)
    # use nAGQ = 0 to avoid warnings
    nm <- nlmer(circumference ~ SSlogis(age, Asym, xmid, scal) ~ Asym | Tree,
      Orange,
      start = startvec, nAGQ = 0L
    )
    gnm <- broom::glance(nm)
    expect_equal(names(gnm), c("nobs", "sigma", "logLik", "AIC", "BIC", "deviance", "df.residual"))
    td <- tidy(nm)
    expect_equal(
      names(td),
      c(
        "effect", "group", "term", "estimate",
        "std.error", "statistic"
      )
    )
    td_ran <- tidy(nm, "ran_pars")
    expect_equal(names(td_ran), c("effect", "group", "term", "estimate"))
  })

  test_that("scales works", {
    t1 <- tidy(fit, effects = "ran_pars")
    t2 <- tidy(fit, effects = "ran_pars", scales = "sdcor")
    expect_equal(t1$estimate, t2$estimate)
    expect_error(
      tidy(fit, effects = "ran_pars", scales = "varcov"),
      "unrecognized ran_pars scale"
    )
    t3 <- tidy(fit, effects = "ran_pars", scales = "vcov")

    get_sdvar <- function(x) {
        (x %>% dplyr::filter(grepl("^(sd|var)",term))
            %>% dplyr::select(estimate)
        )}
    ## ?? need to coerce to data frames: https://github.com/tidyverse/dplyr/issues/2751
    expect_equal(
        as.data.frame(get_sdvar(t3)),
        as.data.frame(get_sdvar(t2) %>% mutate_all(~.^2))
    )
    expect_error(
      tidy(fit, scales = "vcov"),
      "must be provided for each effect"
    )
  })

  test_that("tidy works on glmer fits with an estimated scale parameter", {
    ## Gamma (and other non-Poisson/binomial) glmer fits have an estimated
    ## dispersion/scale parameter that VarCorr() does not report as a
    ## "Residual" row (unlike lmer fits), but confint(*, parm="theta_")
    ## does return a row for it; previously this row-count mismatch caused
    ## the ran_pars row(s) to be silently duplicated via recycling.
    skip_if_not_installed("glmmTMB")
    epil2 <- get(data("epil2", package = "glmmTMB", envir = environment()))
    epil2_red <- subset(epil2, y > 0)
    mod_glmer <- glmer(y ~ trt + (1 | subject),
      data = epil2_red, family = Gamma(link = "log")
    )

    td <- tidy(mod_glmer)
    td_ran <- td[td$effect == "ran_pars", ]
    expect_equal(nrow(td_ran), 2)
    expect_equal(td_ran$group, c("subject", "Residual"))
    expect_equal(td_ran$term, c("sd__(Intercept)", "sd__Observation"))
    expect_equal(td_ran$estimate[2], sigma(mod_glmer))

    ## with conf.int=TRUE, rows must not be duplicated/recycled
    td_ci <- tidy(mod_glmer, conf.int = TRUE)
    td_ci_ran <- td_ci[td_ci$effect == "ran_pars", ]
    expect_equal(nrow(td_ci_ran), 2)
    expect_false(identical(td_ci_ran$estimate[1], td_ci_ran$estimate[2]))
  })

  test_that("tidy works with more than one RE grouping variable", {
    dd <- expand.grid(f = factor(1:10), g = factor(1:5), rep = 1:3)
    dd$y <- suppressMessages(simulate(~(1 | f) + (1 | g),
      newdata = dd,
      newparams = list(beta = 1, theta = c(1, 1)),
      family = poisson, seed = 101
    ))[[1]]
    gfit <- glmer(y ~ (1 | f) + (1 | g), data = dd, family = poisson)
    tnames <- as.character(tidy(gfit, effects = "ran_pars")$term)
    expect_equal(tnames, rep("sd__(Intercept)", 2))
  })

  test_that("augment works on lme4 fits with or without data", {
    au1 <- suppressWarnings(broom::augment(fit))
    au2 <- suppressWarnings(broom::augment(fit, d))
    ## FIXME: columns not ordered the same??
    expect_equal(au1, au2[names(au1)])
  })

  test_that("augment uses newdata for conditional and fixed predictions", {
    fit <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
    newdata <- sleepstudy[c(150, 131, 10), c("Days", "Subject")]

    expect_no_warning(out <- augment(fit, newdata = newdata))
    expect_identical(out$.rownames, rownames(newdata))
    expect_equal(out$.fitted, unname(predict(fit, newdata)))
    expect_equal(out$.fixed, unname(predict(fit, newdata, re.form = NA)))
    expect_false(any(c(".resid", ".mu", ".offset", ".wtres") %in% names(out)))

    expect_error(augment(fit, newdata = newdata["Days"]), "Subject")
    out <- augment(fit, newdata = newdata["Days"], re.form = NA)
    expect_equal(out$.fitted, out$.fixed)
  })

  test_that("augment respects omission of rows in newdata predictions", {
    fit <- lme4::lmer(Reaction ~ Days + (Days | Subject), sleepstudy)
    newdata <- sleepstudy[c(150, 131, 10), c("Days", "Subject")]
    newdata$Days[2] <- NA_real_

    out <- augment(fit, newdata = newdata, na.action = na.omit)
    expect_identical(out$.rownames, rownames(newdata)[-2])
    expect_equal(out$.fitted, unname(predict(fit, newdata, na.action = na.omit)))
    expect_equal(out$.fixed, unname(predict(fit, newdata[-2, ], re.form = NA)))

    if ("se.fit" %in% names(formals(getS3method("predict", "merMod")))) {
      out <- suppressWarnings(augment(fit, newdata = newdata, re.form = NA,
                                       na.action = na.exclude, se.fit = TRUE))
      expected <- suppressWarnings(predict(fit, newdata[-2, ], re.form = NA,
                                            se.fit = TRUE))
      expect_equal(out$.se.fit, unname(expected$se.fit)[c(1, NA, 2)])
    }
  })

  test_that("augment forwards prediction type and new levels", {
    fit <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                       data = cbpp, family = binomial)
    newdata <- data.frame(period = c("2", "3"), herd = c("1", "new"))

    out <- augment(fit, newdata = newdata, type = "response", allow.new.levels = TRUE)
    expected <- predict(fit, newdata, type = "response", allow.new.levels = TRUE)
    fixed <- predict(fit, newdata, re.form = NA, type = "response")
    expect_equal(out$.fitted, unname(expected))
    expect_equal(out$.fixed, unname(fixed))
    expect_equal(augment(fit, newdata = newdata, type.predict = "response",
                         allow.new.levels = TRUE), out)

    newdata <- newdata["herd"]
    out <- augment(fit, newdata = newdata, random.only = TRUE, allow.new.levels = TRUE)
    expected <- predict(fit, newdata, random.only = TRUE, allow.new.levels = TRUE)
    expect_equal(out$.fitted, unname(expected))
    expect_false(".fixed" %in% names(out))
  })

  test_that("augment aligns response diagnostics using the model's omitted rows", {
    training <- sleepstudy
    training$Reaction[1] <- NA_real_
    training$unused <- rep(1, nrow(training))
    training$unused[2] <- NA_real_
    fit <- lme4::lmer(Reaction ~ Days + (Days | Subject), training,
                     na.action = na.exclude)

    expect_no_warning(out <- augment(fit, data = training))
    expect_equal(out$.mu, unname(fitted(fit)))
    expect_equal(out$.offset, replace(rep(0, nrow(training)), 1, NA_real_))

    rownames(training) <- paste0("row", seq_len(nrow(training)))
    fit <- update(fit, data = training)
    # Broom can warn when the original data are omitted with na.exclude.
    expect_no_error(suppressWarnings(augment(fit)))
  })

  dNAs <<- d
  dNAs$y[c(1, 3, 5)] <- NA

  test_that("augment works on lme4 fits with NAs", {
    fitNAs <- lmer(y ~ tx * x + (x | subj), data = dNAs,
                     control=lmerControl(check.conv.grad=
                     .makeCC("warning", tol = 5e-2, relTol = NULL)))
    au <- suppressWarnings(broom::augment(fitNAs))
    expect_equal(nrow(au), sum(complete.cases(dNAs)))
  })

  test_that("augment works on lme4 fits with na.exclude", {
      fitNAs <- lmer(y ~ tx * x + (x | subj),
                     data = dNAs, na.action = "na.exclude",
                     control=lmerControl(check.conv.grad=
                     .makeCC("warning", tol = 5e-2, relTol = NULL)))

    # expect_error(suppressWarnings(augment(fitNAs)))
    au <- suppressWarnings(broom::augment(fitNAs, dNAs))

    # with na.exclude, should have NAs in the output where there were NAs in input
    expect_equal(nrow(au), nrow(dNAs))
    expect_equal(complete.cases(au), complete.cases(dNAs))
  })

  test_that("glance works on lme4 fits", {
    g <- broom::glance(fit)
    expect_equal(dim(g), c(1, 7))
  })

  test_that("ran_vals works", {
    td0 <- tidy(lmm0, "ran_vals")
    td1 <- tidy(lmm1, "ran_vals")
    expect_equal(dim(td0), c(18, 6))
    expect_equal(dim(td1), c(36, 6))
    if (packageVersion("lme4") >= "1.1.18") {
      td2 <- tidy(lmm2, "ran_vals")
      expect_equal(dim(td2), c(36, 6))
      expect_equal(names(td1), names(td2))
    }
  })
  test_that("confint preserves term names", {
    td3 <- tidy(lmm0, conf.int = TRUE, conf.method = "Wald", effects = "fixed")
    expect_equal(td3$term, c("(Intercept)", "Days"))
  })


test_that("tidy respects conf.level", {
     tmpf <- function(cl=0.95) {
         return(tidy(lmm0,conf.int=TRUE,conf.level=cl)[1,][["conf.low"]])
     }
     expect_equal(tmpf(),232.3019,tolerance=1e-4)
     expect_equal(tmpf(0.5),244.831,tolerance=1e-4)
})

test_that("effects='ran_pars' + conf.int works", {
    tt <- tidy(lmm0, effects="ran_pars", conf.int=TRUE, conf.method="profile",
               quiet=TRUE)[c("conf.low","conf.high")]
    tt0 <- structure(list(conf.low = c(26.007120448854, 27.8138472081303
), conf.high = c(52.9359835296834, 34.591049857869)), row.names = c(NA, 
-2L), class = c("tbl_df", "tbl", "data.frame"))
    tt0 <- structure(list(conf.low = c(26.00712, 27.81384),
                                conf.high = c(52.9359, 34.59104)),
                           row.names = c(NA, -2L),
                     class = c("tbl_df", "tbl", "data.frame"))
    ## ??? why do I need as.data.frame??
    ## otherwise [1] "Rows in x but not y: 2, 1. Rows in y but not x: 2, 1. "
    expect_equal(as.data.frame(tt0), as.data.frame(tt),
                 tolerance=1e-5)

})

test_that("augment returns a tibble", {
    ## GH 51
    expect_is(augment(fit), "tbl")
})

test_that("conf intervals for ranef in correct order", {
    ## GH 65
    t1 <- tidy(lmm1,conf.int=TRUE,effect="ran_pars",conf.method="profile",quiet=TRUE)
    
    cor_vals <- t1[t1$term=="cor__(Intercept).Days",]
    expect_true(cor_vals$conf.low>(-1) && cor_vals$conf.high<1)
})
}

test_that("lme4 confint/profile respects vcov scale", {
    ## GH 161
    skip_on_cran()
    ## use bobyqa for greater stability
    ## suppressWarnings because of https://github.com/lme4/lme4/issues/913
    suppressWarnings(t2 <-
                         tidy(lmm1, effects = "ran_pars", conf.int = TRUE,
                              conf.method = "profile",
                              scales = "vcov", optimizer = "bobyqa")
                     )
  t2B <- t2[,c("conf.low", "conf.high")]
  t2B <- as.data.frame(t2B[order(t2B$conf.low),])
  ci_result <- data.frame(
      conf.low = c(-105.35332728144391, 14.448941429789697,
                   206.67354976350714, 524.3310630370727),
      conf.high = c(107.0336434666705, 76.62187265734516,
                    1422.4994147098516, 832.7840478026345)
  )
  expect_equal(t2B, ci_result, tolerance = 1e-3)
})

test_that("augment.ranef.mer aligns qq and std.error with level and variable", {
  ## Unbalanced subset so subjects have distinct posterior SDs,
  ## and non-alphabetical random-effect columns (z_slope before a_slope)
  ss <- sleepstudy[!(sleepstudy$Subject == "308" & sleepstudy$Days > 2), ]
  ss$z_slope <- ss$Days
  ss$a_slope <- ss$Days^2 / 10
  m <- lmer(Reaction ~ Days + (1 + z_slope + a_slope | Subject), data = ss)
  rr <- ranef(m, condVar = TRUE)
  aa <- broom::augment(rr)

  ## Compare against lme4's own as.data.frame.ranef.mer()
  ref <- as.data.frame(rr)
  ref$term <- as.character(ref$term)
  ref$grp <- as.character(ref$grp)
  aa_cmp <- data.frame(
    term = as.character(aa$variable),
    grp = as.character(aa$level),
    estimate = aa$estimate,
    std.error = aa$std.error,
    stringsAsFactors = FALSE
  )
  merged <- merge(aa_cmp, ref, by = c("term", "grp"))
  expect_equal(nrow(merged), nrow(ref))
  expect_equal(merged$estimate, merged$condval, tolerance = 1e-12)
  expect_equal(merged$std.error, merged$condsd, tolerance = 1e-12)

  ## qq must be monotone non-decreasing with estimate within each variable
  for (v in unique(aa$variable)) {
    sub_v <- aa[aa$variable == v, ]
    ord_est <- order(sub_v$estimate)
    expect_equal(sub_v$qq[ord_est], sort(sub_v$qq))
    expect_equal(sub_v$qq[ord_est], qnorm(stats::ppoints(nrow(sub_v))))
  }
})
