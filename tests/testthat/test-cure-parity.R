library(survival)

test_that("compiled cure scores match finite differences for every baseline", {
  # Exact, right, left, interval, then two rows with delayed entry.
  x <- c(-1, 0.5, 1, -0.5, 0.2, -0.2)
  t <- c(1.1, 0.6, 1.5, 0.9, 4, 8)
  entry <- c(0, 0, 0, 0, 0.8, 1.2)
  dm <- cbind(1, x, 1, x, 1, x, t, c(1, 0, -1, 2, 1, 0),
              1.5 * t, entry > 0, entry)
  families <- list(Cure_Weibull(), Cure_Logistic(), Cure_Normal(),
                   Cure_Cauchy(), Cure_Gamma(base_nu = 0.6))
  for (code in seq_along(families)) {
    for (theta in c(0L, 2L)) {
      beta <- c(-0.1, 0.12, 0.2, 0.45, -1, 0.3, c(0.1, -0.15)[seq_len(theta)])
      eval_at <- function(par, symbol = "wrap__vldaft_cure_eval_rust") {
        .Call(symbol, dm, 6L, 7L, 8L, 9L, 10L, 2:3, 0:1, 4:5,
              theta, if (theta) 1L else -1L, code, 0.6, par, 0L, PACKAGE = "vldaft")
      }
      rust <- eval_at(beta)
      c_val <- eval_at(beta, "vldaft_cure_eval")
      expect_equal(rust, c_val, tolerance = 1e-10)

      # Independent R likelihood with coupling folded into effective sigma.
      mu_star <- beta[4] * x
      log_sigma <- beta[1] + beta[2] * x
      if (theta) log_sigma <- log_sigma + beta[7] * mu_star + beta[8] * mu_star^2
      pars <- list(mu = beta[3] + mu_star, sigma = exp(log_sigma),
                   nu = plogis(beta[5] + beta[6] * x))
      ll <- function(y, i) {
        sum(families[[code]]$pdf(y, lapply(pars, `[`, i), log = TRUE))
      }
      y <- Surv(c(t[1:2], NA, t[4]), c(t[1], NA, t[3], 1.5 * t[4]), type = "interval2")
      y0 <- Surv(entry[5:6], t[5:6], c(1, 0))
      expect_equal(rust$loglik, ll(y, 1:4) + ll(y0, 5:6), tolerance = 1e-10)

      # Central differences are less precise than direct evaluator comparisons.
      numeric_score <- vapply(seq_along(beta), function(j) {
        step <- numeric(length(beta))
        step[j] <- 1e-5
        (eval_at(beta + step)$loglik - eval_at(beta - step)$loglik) / (2 * step[j])
      }, numeric(1))
      expect_lt(max(abs(rust$gradient - numeric_score)), 1e-6)
    }
  }
})

compare_cure_fits <- function(formula, data, ...) {
  fit <- function(backend) {
    vldaft(formula, data, ..., backend = backend,
           control = list(acc = 1e-9, maxiter = 200L))
  }
  a <- fit("c")
  b <- fit("rust")
  expect_identical(b$backend, "rust")
  expect_true(a$cure && b$cure && a$converged && b$converged)
  expect_identical(a$optim_convergence, b$optim_convergence)
  expect_identical(b$hessian_method, "optimHess")
  expect_equal(logLik(b), logLik(a), tolerance = 1e-8)
  expect_equal(logLik(b, jacobian = TRUE), logLik(b))
  # Allow for BFGS stopping and numerical differentiation in optimHess.
  expect_equal(coef(b), coef(a), tolerance = 1e-6)
  se <- function(fit) sqrt(diag(vcov(fit)))
  expect_true(all(is.finite(se(b))))
  expect_equal(se(b), se(a), tolerance = 1e-6)
  expect_equal(predict(b, data, type = "cure"), predict(a, data, type = "cure"),
               tolerance = 1e-6)
  expect_equal(predict(b, data, type = "survival", times = c(1, 5, 20)),
               predict(a, data, type = "survival", times = c(1, 5, 20)),
               tolerance = 1e-6)
  b
}

test_that("three-block cure fits agree for all five distributions", {
  for (dist in c("weibull", "logistic", "normal", "cauchy", "gamma")) {
    d <- sim_cure_data(n = 250, dist = dist, seed = 102)
    fit <- compare_cure_fits(Surv(time, status) ~ x1 + x2 | 1 | x1 + x2, d, dist = dist)
    if (dist == "gamma") {
      w <- (log(5) - predict(fit, d, type = "lp")) / predict(fit, d, type = "sigma")
      ref <- predict(fit, d, type = "cure")^pgamma(exp(w), shape = exp(fit$nu))
      expect_equal(drop(predict(fit, d, type = "survival", times = 5)), ref)
    }
  }
})

test_that("mixed censoring and delayed entry agree with location-scale coupling", {
  d <- sim_cure_data(n = 250, seed = 102, theta1 = 0.12)
  d$entry <- ifelse(seq_len(nrow(d)) %% 2, d$time * 0.2, 0)
  d$lower <- ifelse(d$status == 1 & d$time < 0.7, NA, d$time)
  d$upper <- ifelse(d$status == 0, NA, pmax(0.7, d$time *
    ifelse(seq_len(nrow(d)) %% 3, 1.15, 1)))
  fit <- compare_cure_fits(Surv(lower, upper, type = "interval2") ~ x1 + x2 | 1 | x2,
                           d, theta = 1, theta_vars = ~ 0 + x1)
  expect_setequal(fit$status, c(-1L, 0L, 1L, 2L))
  compare_cure_fits(Surv(entry, time, status) ~ x1 + x2, d, cure = TRUE,
                    theta = 1, theta_vars = ~ 0 + x1)
})
