# vldaft

<!-- badges: start -->
[![R-CMD-check](https://github.com/keaven/vldaft/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/keaven/vldaft/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Varying Location and Dispersion Accelerated Failure Time (VLDAFT)
regression, implementing the model from Anderson (1991) and supplementing
it with an optional Poisson mixture cure model for survival distributions
with an apparent plateau. Both the
location (μ) and the dispersion (σ) of the log-survival time can depend
on covariates, and the dispersion can depend on the fitted location
through a polynomial coupling — enabling non-proportional hazards
under the Weibull and other parametric distributions. The C code that
supported the original 1991 manuscript was updated to the standards
required for an R package. Either a C or a Rust back end can be used
for the computations.

## Installation

``` r
# install.packages("pak")
pak::pak("keaven/vldaft")
```

### System requirements

A Rust toolchain (`rustc` + `cargo`) is required. Install from
<https://rustup.rs>. Source installs run `cargo build`; unless the
crate cache is already populated, Cargo needs network access to
download Rust dependencies.

## Usage

The Framingham Heart Study data used in Anderson (1991) are
confidential and are **not** shipped with this package. The example below
uses the freely available `lung` dataset from the `survival` package so
that anyone can run it out of the box.

``` r
library(vldaft)
library(survival)

# Constant-dispersion (standard Weibull AFT)
fit1 <- vldaft(
  Surv(time, status) ~ age + sex + ph.ecog,
  data  = na.omit(lung),
  dist  = "weibull",
  theta = 0
)

# Dispersion coupled to location via a linear theta polynomial
fit2 <- vldaft(
  Surv(time, status) ~ age + sex + ph.ecog,
  data  = na.omit(lung),
  dist  = "weibull",
  theta = 1
)

summary(fit2)

# Likelihood-ratio test for "is dispersion proportional to location?"
lr_theta <- 2 * (fit2$loglik - fit1$loglik)
lr_theta
pchisq(lr_theta, df = 1, lower.tail = FALSE)

# A common cure probability, using Rust (omit backend to use C)
fit3 <- vldaft(
  Surv(time, status) ~ age + sex + ph.ecog,
  data  = na.omit(lung),
  dist  = "weibull",
  theta = 0,
  cure  = TRUE,
  backend = "rust",
  control = list(maxiter = 1000L, acc = 1e-8)
)

summary(fit3)

# Compare AIC on the time scale. Cure fits already include the Jacobian.
sapply(list(ordinary = fit1, cure = fit3), function(fit) {
  ll <- logLik(fit, jacobian = TRUE)
  2 * attr(ll, "df") - 2 * as.numeric(ll)
})
```

The ordinary Weibull model is not obtained by setting the cure probability
to zero in this Poisson mixture. The usual one-degree-of-freedom chi-square
test for adding a coefficient does not apply to this comparison.
See [Poisson-mixture cure models](https://keaven.github.io/vldaft/articles/cure-mixture.html)
for a comparison of C and Rust with treatment in the cure model.

## Features

- **Five error distributions**: Weibull, logistic, normal, Cauchy, gamma.
- **Poisson-mixture cure families**: generic cure wrappers over the AFT
  baselines, including `Cure_Weibull()` and `Cure_Exponential()`.
- **Censoring**: right censoring, left censoring, interval censoring,
  and left truncation.
- **Scale–location coupling**: polynomial `theta` parameters linking
  `log(sigma)` to `mu`.
- **Scale covariates**: separate covariates for the scale (dispersion)
  model via formula syntax `Surv(...) ~ loc_vars | scale_vars`.
- **Dual back ends**: `backend = "c"` (default) or `backend = "rust"`
  for both ordinary AFT and cure models, including interval-censored fits.
- **`gamlss2` families**: `AFT_Weibull()`, `AFT_Logistic()`,
  `AFT_Normal()`, `AFT_Cauchy()`, `AFT_Gamma()`, plus
  `Cure_Weibull()`, `Cure_Logistic()`, `Cure_Normal()`,
  `Cure_Cauchy()`, `Cure_Gamma()`, and `Cure_Exponential()`.

## Reference

Anderson, K. M. (1991). A nonproportional hazards Weibull accelerated
failure time regression model. *Biometrics*, 47(1), 281–288.
