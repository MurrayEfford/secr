# details$bysession evaluates the sessions of a multi-session likelihood on parallel worker
# processes. The results must not depend on it. Each test compares a serial fit with a fit that
# uses workers; on Unix-like systems the cluster is FORK, otherwise PSOCK, so the platforms
# checked on GitHub exercise both types.
#
# The workers load the INSTALLED version of secr: when testing a development version with
# devtools::test() or load_all(), install it first.

library(secr)

## assignment of sessions to workers (cheap, so also run on CRAN)
test_that("sessions are assigned to workers largest first, each exactly once", {
    assign <- secr:::secr_assignsessions
    loads <- function(idx, cost) vapply(idx, function(i) sum(cost[i]), numeric(1))

    cost <- c(10, 1, 1, 1, 8, 2)                  # unequal sessions, two workers
    idx <- assign(cost, 2)
    expect_equal(sort(unlist(idx)), seq_along(cost))   # every session once
    expect_true(all(vapply(idx, function(i) !is.unsorted(i), logical(1))))
    expect_lte(max(loads(idx, cost)), 12)         # greedy largest-first gives loads 12 and 11
    expect_equal(sum(loads(idx, cost)), sum(cost))

    cost <- c(100, 1, 1, 1)                       # one large session is not split or shared
    idx <- assign(cost, 2)
    expect_equal(idx[[1]], 1L)
    expect_equal(idx[[2]], 2:4)

    idx <- assign(rep(5, 6), 3)                   # equal sessions are spread equally
    expect_equal(vapply(idx, length, integer(1)), c(2L, 2L, 2L))
})

skip_on_cran()
skip_if(parallel::detectCores() < 2, "needs at least two cores")

## three small sessions of simulated data on the same detector array
sim3 <- function(detector, detectpar, detectfn, noccasions) {
    grid <- make.grid(5, 5, spacing = 20, detector = detector)
    one <- function(seed) sim.capthist(grid, popn = list(D = 8, buffer = 60),
        detectpar = detectpar, detectfn = detectfn, noccasions = noccasions, seed = seed)
    list(ch = MS.capthist(one(1), one(2), one(3)),
         mask = make.mask(grid, buffer = 60, spacing = 10))
}

test_that("bysession gives the same fit: general likelihood (count detectors)", {
    d <- sim3("count", list(lambda0 = 0.5, sigma = 20), "HHN", 4)
    fit1 <- secr.fit(d$ch, mask = d$mask, detectfn = "HHN", trace = FALSE, ncores = 2,
                     start = list(D = 8, lambda0 = 0.5, sigma = 20))
    ## fewer workers (2) than sessions (3): sessions are shared among workers
    fit2 <- suppressMessages(secr.fit(d$ch, mask = d$mask, detectfn = "HHN", trace = FALSE,
                     ncores = 2, start = fit1, details = list(bysession = 2)))
    expect_equal(coef(fit2)[, 1], coef(fit1)[, 1], tolerance = 1e-6)
    expect_equal(logLik(fit2), logLik(fit1), tolerance = 1e-8)
    ## log-likelihood at fixed parameters, workers = number of sessions
    LL <- function(bysession) suppressMessages(secr.fit(d$ch, mask = d$mask, detectfn = "HHN",
        trace = FALSE, ncores = 2, start = fit1,
        details = list(LLonly = TRUE, bysession = bysession)))
    expect_equal(as.numeric(LL(TRUE)), as.numeric(LL(FALSE)), tolerance = 1e-8)
})

test_that("bysession gives the same fit: fast likelihood (single-occasion proximity)", {
    d <- sim3("proximity", list(g0 = 0.3, sigma = 20), "HN", 1)
    fit1 <- secr.fit(d$ch, mask = d$mask, trace = FALSE, ncores = 2,
                     start = list(D = 8, g0 = 0.3, sigma = 20))
    fit2 <- suppressMessages(secr.fit(d$ch, mask = d$mask, trace = FALSE, ncores = 2,
                     start = fit1, details = list(bysession = TRUE)))
    expect_equal(coef(fit2)[, 1], coef(fit1)[, 1], tolerance = 1e-6)
    expect_equal(logLik(fit2), logLik(fit1), tolerance = 1e-8)
})

test_that("bysession gives the same fit: telemetry type marking, D ~ session", {
    ## analytic c-hat is the default; the c-hat second pass starts its own cluster
    ch <- suppressWarnings(MS.capthist(markingCH, markingCH))
    msk <- list(markingCHmask, markingCHmask)
    class(msk) <- c("mask", "list")
    fit1 <- secr.fit(ch, mask = msk, detectfn = "HHN", model = list(D ~ session),
                     trace = FALSE, ncores = 2)
    fit2 <- suppressMessages(secr.fit(ch, mask = msk, detectfn = "HHN",
                     model = list(D ~ session), trace = FALSE, ncores = 2, start = fit1,
                     details = list(bysession = TRUE)))
    expect_equal(coef(fit2)[, 1], coef(fit1)[, 1], tolerance = 1e-6)
    expect_equal(logLik(fit2), logLik(fit1), tolerance = 1e-8)
    expect_equal(unlist(fit2$details$chat), unlist(fit1$details$chat), tolerance = 1e-6)
})

test_that("bysession is ignored, with a message, for one core or one session", {
    d <- sim3("count", list(lambda0 = 0.5, sigma = 20), "HHN", 4)
    LL <- function(ch, ncores) secr.fit(ch, mask = d$mask, detectfn = "HHN", trace = FALSE,
        ncores = ncores, start = list(D = 8, lambda0 = 0.5, sigma = 20),
        details = list(LLonly = TRUE, bysession = TRUE))
    expect_message(LL(d$ch, 1), "ignored")
    expect_message(LL(d$ch[[1]], 2), "ignored")
})
