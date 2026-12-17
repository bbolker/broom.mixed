library(broom.mixed)
library(testthat)
## compiling TMB models needs the Eigen headers from RcppEigen,
## which a binary install of TMB doesn't pull in
if (require("TMB") && requireNamespace("RcppEigen", quietly = TRUE)) {
    if (identical(Sys.getenv("NOT_CRAN"), "true")) {
        ## TMB::runExample() shells out to a C++ compiler; on some CI images
        ## this fails for reasons unrelated to broom.mixed (e.g. TMB 1.9.22
        ## briefly failed to find its own bundled Eigen headers). Skip rather
        ## than error in that case so upstream toolchain breakage doesn't
        ## block CI for everyone.
        compiled <- tryCatch({
            cc <- capture.output(runExample("simple",thisR=TRUE))
            TRUE
        }, error = function(e) {
            message("TMB::runExample() compilation failed: ", conditionMessage(e))
            FALSE
        })
        if (compiled) {
            class(obj) <- "TMB"
            test_that("basic tidying", {
                t0 <- tidy(obj)
                expect_equal(dim(t0),c(4,4))
                expect_equal(names(t0), c("type", "term", "estimate", "std.error"))
            })
            test_that("confint", {
                t1 <- tidy(obj,conf.int=TRUE,conf.method="wald")
                t2 <- tidy(obj,conf.int=TRUE,conf.method="uniroot")
                ## CIs *not* identical, but should be close ...
                expect_false(identical(t1$conf.low, t2$conf.low))
                expect_equal(t1$conf.low, t2$conf.low, tolerance=1e-2)
                ## t3 <- tidy(obj,conf.int=TRUE,conf.method="profile")
            })
        } else {
            test_that("TMB example compiles", {
                skip("TMB::runExample() compilation failed in this environment")
            })
        }
    } ## not on CRAN
} ## if require(TMB)
        
