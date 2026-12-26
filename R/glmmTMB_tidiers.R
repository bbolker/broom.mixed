#' Tidying methods for glmmTMB models
#'
#' These methods tidy the coefficients of mixed effects models, particularly
#' responses of the \code{merMod} class
#'
#' @param x An object of class \code{merMod}, such as those from \code{lmer},
#' \code{glmer}, or \code{nlmer}
#'
#' @return All tidying methods return a \code{tibble}.
#' The structure depends on the method chosen.
#'
#' @name glmmTMB_tidiers
#' @aliases tidy.glmmTMB
#' @examples
#' if (require("glmmTMB") && require("lme4")
#'     ## &&
#'     ## make sure package versions are OK
#'     ## checkDepPackageVersion(dep_pkg = "TMB",
#'     ##                       this_pkg = "glmmTMB",
#'     ##                        warn = FALSE) &&
#'     ## checkDepPackageVersion(dep_pkg = "Matrix",
#'     ##                       this_pkg = "TMB",
#'     ##                      warn = FALSE)
#' )
#' {
#'     data("sleepstudy",package="lme4")
#'     ## original model:
#'     \dontrun{
#'         lmm1 <- glmmTMB(Reaction ~ Days + (Days | Subject), sleepstudy)
#'     }
#'     ## load stored object
#'     L <- load(system.file("extdata","glmmTMB_example.rda",package="broom.mixed"))
#'     for (obj in L) {
#'        assign(obj, glmmTMB::up2date(get(obj)))
#'     }
#'     tidy(lmm1)
#'     tidy(lmm1, effects = "fixed")
#'     tidy(lmm1, effects = "fixed", conf.int=TRUE)
#'     tidy(lmm1, effects = "fixed", conf.int=TRUE, conf.method="uniroot")
#'     ## FIX: tidy(lmm1, effects = "ran_vals", conf.int=TRUE)
#'     head(augment(lmm1, sleepstudy))
#'     glance(lmm1)
#'
#'     ## original model:
#'     ##  glmm1 <- glmmTMB(incidence/size ~ period + (1 | herd),
#'     ##                  data = cbpp, family = binomial, weights=size)
#'     tidy(glmm1)
#'     tidy(glmm1, effects = "fixed")
#'     tidy(glmm1, effects = "fixed", exponentiate=TRUE)
#'     tidy(glmm1, effects = "fixed", conf.int=TRUE, exponentiate=TRUE)
#'     head(augment(glmm1, cbpp))
#'     head(augment(glmm1, cbpp, type.residuals="pearson"))
#'     glance(glmm1)
#' \dontrun{
#'     ## profile CIs - a little bit slower but more accurate
#'     tidy(glmm1, effects = "fixed", conf.int=TRUE, exponentiate=TRUE, conf.method="profile")
#' }
#' }
NULL


#' @rdname glmmTMB_tidiers
#'
#' @inheritParams lme4_tidiers
#' @param effects A character vector including one or more of "fixed" (fixed-effect parameters), "ran_pars" (variances and covariances or standard deviations and correlations of random effect terms) or "ran_vals" (conditional modes/BLUPs/latent variable estimates)
#' @param component Use \code{cond} for the conditional model, \code{zi} for the
#'   zero-inflation model, or \code{disp} for the dispersion model.
#' @param conf.int whether to include a confidence interval
#' @param conf.level confidence level for CI
#' @param conf.method method for computing confidence intervals (see \code{\link[lme4]{confint.merMod}})
#'   Dispersion random parameters require Wald intervals and glmmTMB 1.1.11 or
#'   later. If these parameters are included on the \code{vcov} scale, variance
#'   intervals are reported and covariance intervals are missing.
#' @param scales scales on which to report the variables: for random effects, the choices are \sQuote{"sdcor"} (standard deviations and correlations: the default if \code{scales} is \code{NULL}) or \sQuote{"vcov"} (variances and covariances). \code{NA} means no transformation, appropriate e.g. for fixed effects; inverse-link transformations (exponentiation
#' or logistic) are not yet implemented, but may be in the future.
#' @param ran_prefix a length-2 character vector specifying the strings to use as prefixes for self- (variance/standard deviation) and cross- (covariance/correlation) random effects terms
#'
#' @return \code{tidy} returns one row for each estimated effect, either
#' with groups depending on the \code{effects} parameter.
#' It contains the columns
#'   \item{group}{the group within which the random effect is being estimated: \code{NA} for fixed effects}
#'   \item{level}{level within group (\code{NA} except for modes)}
#'   \item{term}{term being estimated}
#'   \item{estimate}{estimated coefficient}
#'   \item{std.error}{standard error}
#'   \item{statistic}{t- or Z-statistic (\code{NA} for modes)}
#'   \item{p.value}{P-value computed from t-statistic (may be missing/NA)}
#'
#' @note zero-inflation parameters (including the intercept) are reported
#' on the logit scale
#'
#' @note for non-Gaussian families with an estimated scale parameter
#' (e.g. \code{Gamma}, \code{nbinom2}), that parameter is not really a
#' residual standard deviation/variance in the usual (Gaussian) sense --
#' it is more accurately described as a scale or dispersion parameter.
#' \code{tidy()} nonetheless reports it as a \code{ran_pars} row with
#' \code{group = "Residual"} and \code{term = "sd__Observation"} (or
#' \code{"var__Observation"} for \code{scales = "vcov"}), for consistency
#' with the Gaussian/LMM case; there is currently no separate
#' \code{effects} category for scale/dispersion parameters.
#'
#' @import dplyr
#' @importFrom tidyr gather spread
#' @importFrom nlme VarCorr ranef
#' @importFrom stats qnorm confint coef na.omit setNames
## FIXME: is it OK/sensible to import these from (priority='recommended')
## nlme rather than (priority=NA) lme4?
#'
#' @export
tidy.glmmTMB <- function(x, effects = c("ran_pars", "fixed"),
                         component = c("cond", "zi"),
                         scales = NULL, ## c("sdcor",NA),
                         ran_prefix = NULL,
                         conf.int = FALSE,
                         conf.level = 0.95,
                         conf.method = "Wald",
                         exponentiate = FALSE,
                         ...) {

    select_interval_components <- function(intervals, components) {
        ## glmmTMB prefixes theta_ names only when multiple components
        ## have random effects.
        interval_names <- rownames(intervals)
        if (!any(grepl("^(cond|zi|disp)\\.", interval_names))) return(intervals)
        pattern <- sprintf("^(%s)\\.", paste(components, collapse = "|"))
        intervals[grepl(pattern, interval_names), , drop = FALSE]
    }

    safe_confint <- function(..., s_component = NULL) {
        args <- list(...)
        pkgver <- packageVersion("glmmTMB")
        if (pkgver >= "1.1.8") {
            args <- c(args, list(include_nonest = TRUE))
        } else if (pkgver >= "1.1.4" && conf.method != "tmbroot") {
            ## FIXME: check/make tmbroot handle nonest properly?
            args <- c(args, list(include_mapped = TRUE))
        }
        res <- do.call(confint, args)
        if (!is.null(s_component)) res <- select_interval_components(res, s_component)
        return(res)
    }
    ## FIXME:  cleanup
    ##   - avoid (as.)data.frame

  ## R CMD check false positives
  condsd <- condval <- grp <- grpvar <-
        term <- estimate <- .id <- level <- std.error <- . <- NULL

  component <- intersect(component, c("cond", "zi", "disp"))
  cond_requested <- "cond" %in% component
  effect_names <- c("ran_pars", "fixed", "ran_vals")
  if (!is.null(scales)) {
    if (length(scales) != length(effects)) {
      stop(
        "if scales are specified, values (or NA) must be provided ",
        "for each effect"
      )
    }
  }
  if (length(miss <- setdiff(effects, effect_names)) > 0) {
    stop("unknown effect type ", miss)
  }
  ret <- list()
  ret_list <- list()
  if ("fixed" %in% effects) {
    # return tidied fixed effects rather than random
    ss <- stats::coef(summary(x))
    fixed_components <- intersect(component, names(ss)[lengths(ss) > 0L])
    ret <- lapply(
      ss[fixed_components],
      function(x) {
        x %>%
          as.data.frame() %>%
          setNames(c("estimate", "std.error", "statistic", "p.value")) %>%
          tibble::rownames_to_column("term")
      }
    )
    # p-values may or may not be included
    # HACK: use the columns from the conditional component, preserving previous behaviour
    if (conf.int) {
        for (comp in fixed_components) {
            if (comp == "disp") {
                cifix <- dispersion_confint(x, ret[[comp]], tolower(conf.method),
                                            conf.level, ...)
            } else {
                cifix <- safe_confint(x,
                            method = tolower(conf.method),
                            level = conf.level,
                            component = comp,
                            estimate = FALSE,
                            ## conditional/zi components
                            ## include random-effect parameters
                            ## as well, don't want those right now ...
                            parm = seq(nrow(ret[[comp]])),
                            ...)
            }
            cifix <- setNames(as.data.frame(cifix, stringsAsFactors = FALSE),
                              c("conf.low", "conf.high"))
            ret[[comp]] <- bind_cols(
                ret[[comp]],
                cifix
            )
        } ## component
    } ## conf.int
    ret_list$fixed <- bind_rows(ret, .id = "component")

    if (exponentiate && nrow(ret_list$fixed) > 0L) {
      vv <- intersect(c("estimate", "conf.low", "conf.high"), names(ret_list$fixed))
      ret_list$fixed <- (ret_list$fixed
          %>% mutate_at(vars(vv), ~exp(.))
          %>% mutate(std.error = std.error * estimate)
      )
    }

  }
  vc <- if ("ran_pars" %in% effects) VarCorr(x)
  has_random_effects <- !all(vapply(vc, is.null, logical(1)))
  dispersion_par <- integer()
  if (!has_random_effects && cond_requested && isTRUE(attr(vc, "sc"))) {
    disp_terms <- stats::terms(stats::getCall(x)$dispformula)
    if (attr(disp_terms, "intercept") == 1L &&
        length(attr(disp_terms, "term.labels")) == 0L &&
        is.null(attr(disp_terms, "offset"))) {
      dispersion_par <- which(names(x$fit$par) %in% c("betad", "betadisp"))
    }
  }
  residual_only <- length(dispersion_par) == 1L && is.finite(sigma(x))

  if (has_random_effects || residual_only) {
    ## FIXME: do something sensible about standard errors, confint

    if (is.null(scales)) {
      rscale <- "sdcor"
    } else {
      rscale <- scales[effects == "ran_pars"]
    }
    if (!rscale %in% c("sdcor", "vcov")) {
      stop(sprintf("unrecognized ran_pars scale %s", sQuote(rscale)))
    }
    ## kluge for now ...
    vv <- list()
    mk_vcmm <- function(comp)  {
        if (!is.null(vc_comp <- vc[[comp]])) {
            class(vc_comp) <- "VarCorr.merMod"
            if (comp == "disp") attr(vc_comp, "useSc") <- FALSE
        }
        return(vc_comp)
    }

    for (comp in c("cond", "zi", "disp")) {
        if (comp %in% component) {
            vv[[comp]] <- mk_vcmm(comp)
        }
    }

    ret <- (
      purrr::map(vv, as.data.frame, stringsAsFactors = FALSE)
      %>%
        bind_rows(.id = "component")
        %>%
        mutate_if(., is.factor, as.character)
    )
    dispersion_rows <- if (nrow(ret) > 0L) ret$component == "disp" else logical()
    dispersion_ci <- conf.int && any(dispersion_rows)
    if (dispersion_ci) {
      if (tolower(conf.method) != "wald" || packageVersion("glmmTMB") < "1.1.11") {
        stop("Dispersion random-parameter intervals require Wald and glmmTMB 1.1.11 or later.",
             call. = FALSE)
      }
      native <- safe_confint(x, parm = "theta_", method = "Wald",
                             level = conf.level, estimate = FALSE, ...)
      dispersion_limits <- dispersion_random_wald_intervals(
        native, ret[dispersion_rows, , drop = FALSE], rscale
      )
    }
    if (is.null(ran_prefix)) {
      ran_prefix <- switch(rscale,
        vcov = c("var", "cov"),
        sdcor = c("sd", "cor")
      )
    }

    ## DRY! refactor glmmTMB/lme4 tidiers

    ## don't try to assign as rowname (non-unique anyway),
    ## FIXME - now unique: use more directly?
    ## make it directly into a term column
    if (nrow(ret)>0) {
        ret[["term"]] <- apply(ret[c("var1", "var2")], 1,
                               ran_pars_name,
                               ran_prefix = ran_prefix
                               )

       ## keep only desired term, rename
       ## FIXME: should use select + tidyeval + rename ... ?
       ranpar_names <- c("component", "group", "term", "estimate")
       ret <- setNames(
          ret[c("component", "grp", "term", rscale)],
          ranpar_names
       )
       if (dispersion_ci) {
         ret[dispersion_rows, names(dispersion_limits)] <- dispersion_limits
       }
    } else {
        ret <- dplyr::tibble(component=character(0),
                      group=character(0),
                      term=character(0),
                      estimate=numeric(0))
    }
    ## rownames(ret) <- seq(nrow(ret))

    ## Some families (e.g. Gamma, nbinom2) have a genuinely estimated
    ## scale/dispersion parameter that mk_vcmm()'s VarCorr.merMod-style
    ## as.data.frame() does not report as a "Residual" row -- its useSc
    ## attribute (per component) describes glmmTMB's internal Cholesky
    ## parameterization, which is unscaled regardless of family, mirroring
    ## the lme4::glmer situation (see lme4 issue #935). The *overall*
    ## VarCorr object's own "sc" attribute flags whether the family
    ## uses dispersion; add a matching Residual row when it's
    ## missing so the dispersion estimate isn't silently dropped, and so
    ## the conf.int alignment below (which already computes a CI for
    ## "sigma") doesn't get truncated away.
    ##
    ## This is only well-defined when the dispformula is trivial (~1):
    ## sigma(x) and the dispformula intercept are the same underlying
    ## parameter, but glmmTMB's own confint() only back-transforms it to
    ## the natural sigma() scale when dispformula has no covariates/random
    ## effects (glmmTMB:::trivialDisp()); as soon as dispformula has any
    ## term (e.g. ~ 1 + (1|g)), confint(parm="sigma") instead returns the
    ## raw dispformula coefficient's Wald CI on the untransformed link
    ## scale, not comparable to sigma(x). For gaussian-family fits with
    ## such a non-trivial dispformula, useSc is also TRUE for "cond" (as
    ## in any LMM), so the lme4-borrowed as.data.frame.VarCorr.merMod
    ## dispatch above may *already* have added a "Residual" row using that
    ## same not-really-comparable sigma(x) value -- strip it out too, so
    ## dispersion in that case is only reported (accurately) via
    ## component = "disp".
    if (residual_only || ("cond" %in% component && !is.null(vc[["cond"]]) &&
                          isTRUE(attr(vc, "sc")))) {
      disp_trivial <- residual_only ||
        length(all.vars(stats::formula(x, component = "disp"))) == 0L
      is_cond_resid <- ret$component == "cond" & ret$group == "Residual"
      if (disp_trivial) {
        if (!any(is_cond_resid)) {
          resid_est <- switch(rscale, sdcor = sigma(x), vcov = sigma(x)^2)
          resid_term <- ran_pars_name(c(NA_character_, NA_character_), ran_prefix = ran_prefix)
          ret <- rbind(
            ret,
            data.frame(
              component = "cond", group = "Residual", term = resid_term,
              estimate = resid_est, stringsAsFactors = FALSE
            )
          )
        }
      } else {
        ret <- ret[!is_cond_resid, ]
      }
    }

    if (conf.int && residual_only) {
      method <- tolower(conf.method)
      ## Older glmmTMB versions select profile parameters by index.
      parm <- if (method != "wald" && packageVersion("glmmTMB") < "1.0.0") {
        dispersion_par
      } else {
        "sigma"
      }
      interval <- confint(x, parm = parm, method = method,
                          level = conf.level, estimate = FALSE, ...)
      limits <- as.numeric(interval)
      if (method != "wald" || !identical(rownames(interval), "sigma")) {
        ## Evaluate sigma() at the link-scale limits using a local copy.
        to_sigma <- function(value) {
          x$fit$par[dispersion_par] <- value
          sigma(x)
        }
        limits <- vapply(limits, to_sigma, numeric(1))
        if (isTRUE(to_sigma(0) > to_sigma(1))) {
          limits <- rev(limits)
        }
      }
      if (rscale == "vcov") {
        if (isTRUE(limits[1] <= 0 && limits[2] >= 0)) {
          limits <- c(0, max(abs(limits)))
        } else if (isTRUE(limits[2] < 0)) {
          limits <- rev(limits)
        }
        limits <- limits^2
      }
      ret$conf.low <- limits[1]
      ret$conf.high <- limits[2]
    } else if (conf.int && any(ret$component != "disp")) {
        ordinary_rows <- ret$component != "disp"
        ordinary_components <- setdiff(component, "disp")
        if (dispersion_ci) {
            ciran_t <- select_interval_components(native, ordinary_components)
        } else {
            thpar <- "theta_"
            if (utils::packageVersion("glmmTMB")<="0.2.2.0") {
                 thpar <- which(names(x$obj$par)=="theta")
            }
            ciran_t <- safe_confint(x,
                               ## for next glmmTMB (> 0.2.3) can be "theta_",
                               parm = thpar,
                               method = conf.method,
                               level = conf.level,
                               estimate = FALSE,
                               ...,
                               s_component = ordinary_components
                               )
        }
        ciran_s <- safe_confint(x,
                          parm = "sigma",
                          method = conf.method,
                          level = conf.level,
                          estimate = FALSE,
                          ...
                          )
      ciran <-  (rbind(ciran_t, ciran_s)
          %>% as_tibble()
          %>% setNames(c("conf.low", "conf.high"))
      )
      ## HACK: make sure that sigma is/is not included consistently??
      ciran <- ciran[seq_len(sum(ordinary_rows)), ]
      ret[ordinary_rows, names(ciran)] <- ciran
    }
    ret_list$ran_pars <- ret
  }

  if ("ran_vals" %in% effects) {
    re <- ranef(x, condVar = TRUE)
    re[setdiff(names(re), component)] <- NULL
    if (any(lengths(re) > 0L)) {
      ret <- as.data.frame(re)
      if (is.null(ret$condsd)) ret$condsd <- NA_real_
      ret <- (ret
        %>% dplyr::rename(group = grpvar, level = grp, estimate = condval,
                          std.error = condsd)
        %>% mutate_if(is.factor, as.character))
    } else {
      ret <- tibble(component = character(), group = character(),
                    level = character(), term = character(),
                    estimate = numeric(), std.error = numeric())
    }

    if (conf.int) {
      if (conf.method != "Wald") {
        stop("only Wald CIs available for conditional modes")
      }

      mult <- qnorm((1 + conf.level) / 2)
      ret <- transform(ret,
        conf.low = estimate - mult * std.error,
        conf.high = estimate + mult * std.error
      )
    }

    ret_list$ran_vals <- ret
  }
  ret <- (ret_list
      %>% dplyr::bind_rows(.id = "effect")
      %>% as_tibble()
      %>% reorder_cols()
  )
  return(ret)
}

dispersion_random_wald_intervals <- function(intervals, parameters, scale) {
  diagonal <- is.na(parameters$var2)
  parameter_names <- ifelse(diagonal, paste0("Std.Dev.", parameters$var1),
                            paste("Cor", parameters$var2, parameters$var1, sep = "."))
  keys <- paste(parameter_names, parameters$grp, sep = "|")
  if (any(grepl("^(cond|zi|disp)\\.", rownames(intervals)))) {
    keys <- paste(parameters$component, keys, sep = ".")
  }
  limits <- intervals[match(keys, rownames(intervals)), , drop = FALSE]
  if (scale == "vcov") {
    limits[diagonal, ] <- limits[diagonal, , drop = FALSE]^2
    limits[!diagonal, ] <- NA_real_
  }
  setNames(as.data.frame(limits), c("conf.low", "conf.high"))
}

dispersion_confint <- function(x, coefficients, method, level, ...) {
  if (method == "wald") {
    margin <- qnorm((1 + level) / 2) * coefficients$std.error
    return(cbind(coefficients$estimate - margin, coefficients$estimate + margin))
  }

  parameter_names <- colnames(stats::vcov(x)$disp)
  if (packageVersion("glmmTMB") >= "1.1.8") {
    estimable <- colnames(stats::vcov(x, include_nonest = FALSE)$disp)
  } else {
    estimable <- parameter_names[!is.na(coefficients$std.error)]
  }
  if (!length(estimable)) {
    return(matrix(NA_real_, nrow = nrow(coefficients), ncol = 2L))
  }
  intervals <- confint(x, parm = estimable, method = method, level = level,
                       estimate = FALSE, ...)

  # A mapped coefficient can share another coefficient's profiled parameter.
  map <- x$modelInfo$map$betadisp
  if (is.null(map)) map <- x$modelInfo$map$betad
  if (!is.null(map) && length(map) == length(parameter_names)) {
    rows <- match(map, map[match(rownames(intervals), parameter_names)])
    rows[is.na(map)] <- NA_integer_
  } else {
    rows <- match(parameter_names, rownames(intervals))
  }
  intervals[rows, , drop = FALSE]
}

#' @rdname glmmTMB_tidiers
#'
#' @template augment_NAs
#'
#' @param data original data this was fitted on; if not given this will
#' attempt to be reconstructed
#' @param newdata new data to be used for prediction; optional

#' @return \code{augment} returns one row for each original observation,
#' with columns (each prepended by a .) added. Included are the columns
#'   \item{.fitted}{predicted values}
#'   \item{.resid}{residuals}
#'   \item{.fixed}{predicted values with no random effects}
#'
#' By default, \code{augment()} retains the columns of the fitted model frame.
#' These can include \code{(weights)} for observation weights and columns named
#' for formula offsets, such as \code{offset(log(disp))}.
#'
#' @export
augment.glmmTMB <- function(x, data = stats::model.frame(x), newdata=NULL,
                            ...) {
  broom::augment_columns(x, data, newdata, ...)
}

#' @rdname glmmTMB_tidiers
#'
#' @param ... extra arguments (not used)
#'
#' @return \code{glance} returns one row with the columns
#'   \item{sigma}{the square root of the estimated residual variance}
#'   \item{logLik}{the data's log-likelihood under the model}
#'   \item{AIC}{the Akaike Information Criterion}
#'   \item{BIC}{the Bayesian Information Criterion}
#'   \item{deviance}{deviance}
#'
#' @rawNamespace if(getRversion()>='3.3.0') importFrom(stats, sigma) else importFrom(lme4,sigma)
#' @export
glance.glmmTMB <- function(x, ...) {
  finish_glance(x = x)
}
