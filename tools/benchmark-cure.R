# Run from the repository root after R CMD INSTALL .
library(vldaft)
library(survival)
source("tests/testthat/helper-simdata.R")

d <- sim_cure_data(n = 1000, dist = "weibull", seed = 102)
fit <- function(backend) {
  vldaft(Surv(time, status) ~ x1 + x2 | 1 | x1 + x2, data = d,
         backend = backend, adjust = FALSE,
         control = list(acc = 1e-9, maxiter = 200L))
}

# Reuse the same uncentered design and parameters for every evaluator call.
design <- model.matrix(~ x1 + x2, d)
dm <- cbind(1, design, design, d$time, d$status)
ref <- fit("c")
rust <- fit("rust")
stopifnot(ref$converged, rust$converged,
          isTRUE(all.equal(coef(ref), coef(rust), tolerance = 1e-6)))
evaluate <- function(symbol) {
  .Call(symbol, dm, 7L, 8L, -1L, -1L, -1L, 1:3, 0L, 4:6,
        0L, -1L, 1L, 1.0, ref$coefficients_internal, 0L)
}

# Alternate order to reduce warm-up and timing drift. Report median ms/call.
symbols <- lapply(c(c = "vldaft_cure_eval", rust = "wrap__vldaft_cure_eval_rust"),
                  getNativeSymbolInfo, PACKAGE = "vldaft")
stopifnot(isTRUE(all.equal(evaluate(symbols$c), evaluate(symbols$rust), tolerance = 1e-9)))
timings <- function(fn, calls, rounds = 7L) {
  elapsed <- matrix(NA_real_, rounds, 2, dimnames = list(NULL, names(symbols)))
  for (i in seq_len(rounds)) {
    order <- if (i %% 2) names(symbols) else rev(names(symbols))
    for (backend in order) {
      elapsed[i, backend] <- system.time({
        for (j in seq_len(calls)) fn(backend)
      })[["elapsed"]]
    }
  }
  apply(elapsed, 2, median) * 1000 / calls
}

print(data.frame(
  evaluator_ms = timings(function(b) evaluate(symbols[[b]]), 2000L),
  fit_ms = timings(fit, 15L)
))
