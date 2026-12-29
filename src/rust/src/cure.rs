//! Time-scale Poisson-mixture cure likelihood and score for R's BFGS fit.

use crate::{model::Distribution, MAXCOV};

pub struct CureModel<'a> {
    pub time_col: i32,
    pub event_col: i32,
    pub time2_col: i32,
    pub start_col: i32,
    pub t0_col: i32,
    pub loc_cols: &'a [i32],
    pub scale_cols: &'a [i32],
    pub cure_cols: &'a [i32],
    pub theta: i32,
    pub mlo1: i32,
    pub distribution: Distribution,
}

// Derivatives are with respect to mu, log(sigma_eff) and logit(p),
// before applying the covariates and the location-scale coupling.
#[derive(Default)]
struct Contribution {
    ll: f64,
    mu: f64,
    scale: f64,
    cure: f64,
}

impl Contribution {
    // log(C(lower) - C(upper)); for left censoring, C(0) = 1.
    fn interval(self, upper: Self) -> Self {
        let a = self.ll.exp();
        let b = upper.ll.exp();
        let prob = (a - b).max(f64::EPSILON);
        Self {
            ll: prob.ln(),
            mu: (a * self.mu - b * upper.mu) / prob,
            scale: (a * self.scale - b * upper.scale) / prob,
            cure: (a * self.cure - b * upper.cure) / prob,
        }
    }
}

impl CureModel<'_> {
    pub fn evaluate(
        &self,
        data: &[f64],
        n: usize,
        ncol: usize,
        par: &[f64],
    ) -> Result<(f64, Vec<f64>), &'static str> {
        let nsc = self.scale_cols.len();
        let nloc = self.loc_cols.len();
        let ncu = self.cure_cols.len();
        if self.theta < 0
            || par.len() > MAXCOV
            || par.len() != nsc + nloc + ncu + self.theta as usize
        {
            return Err("vldaft_cure_eval: invalid parameter length");
        }
        let invalid = |col: i32| col < 0 || col as usize >= ncol;
        let optional = [self.time2_col, self.start_col, self.t0_col];
        let design = self.scale_cols.iter().chain(self.loc_cols).chain(self.cure_cols);
        if invalid(self.time_col)
            || invalid(self.event_col)
            || optional.iter().any(|&c| c != -1 && invalid(c))
            || design.into_iter().any(|&c| invalid(c))
        {
            return Err("vldaft_cure_eval: invalid data column");
        }
        let (gamma, rest) = par.split_at(nsc);
        let (eta, rest) = rest.split_at(nloc);
        let (cure, theta) = rest.split_at(ncu);
        let first = if theta.is_empty() {
            nloc
        } else {
            (self.mlo1.max(0) as usize).min(nloc)
        };
        let mut powers = [0.0; MAXCOV];
        let mut gradient = vec![0.0; par.len()];
        let mut ll = 0.0;

        for i in 0..n {
            let x = |col: i32| data[col as usize * n + i];
            let dot = |cols: &[i32], beta: &[f64]| -> f64 {
                cols.iter().zip(beta).map(|(&c, &b)| x(c) * b).sum()
            };
            let mu = dot(self.loc_cols, eta);
            let mut log_sigma = dot(self.scale_cols, gamma);
            let mut slope = 0.0;
            if !theta.is_empty() {
                let mu_star = dot(&self.loc_cols[first..], &eta[first..]);
                let mut power = 1.0;
                for (k, &coef) in theta.iter().enumerate() {
                    slope += coef * (k + 1) as f64 * power;
                    power *= mu_star;
                    powers[k] = power;
                    log_sigma += coef * power;
                }
            }
            if !(-39.0..=39.0).contains(&log_sigma) {
                return Err("vldaft_cure_eval: log(sigma) out of range");
            }
            let sigma = log_sigma.exp();
            let p = (1.0 / (1.0 + (-dot(self.cure_cols, cure)).exp()))
                .clamp(f64::EPSILON, 1.0 - f64::EPSILON);
            let tau = -p.ln();

            // Start with log C(t) = -tau F(w); an event adds the log hazard.
            let at = |time: f64, exact: bool| -> Result<Contribution, &'static str> {
                let log_t = time.ln();
                let w = (log_t - mu) / sigma;
                let mut surv = [0.0; 3];
                self.distribution.call(0, w, &mut surv)
                    .map_err(|_| "vldaft_cure_eval: unable to evaluate baseline distribution")?;
                let survival = surv[0].exp();
                let cdf = 1.0 - survival;
                let mut value = -tau * cdf;
                let mut dw = tau * survival * surv[1];
                let mut cure_score = (1.0 - p) * cdf;
                if exact {
                    let mut density = [0.0; 3];
                    self.distribution.call(1, w, &mut density)
                        .map_err(|_| "vldaft_cure_eval: unable to evaluate baseline density")?;
                    value += tau.ln() + density[0] - log_t - log_sigma;
                    dw += density[1];
                    cure_score -= (1.0 - p) / tau;
                }
                Ok(Contribution {
                    ll: value,
                    mu: -dw / sigma,
                    scale: -w * dw - if exact { 1.0 } else { 0.0 },
                    cure: cure_score,
                })
            };

            let event = x(self.event_col) as i32;
            let point = at(x(self.time_col), event == 1)?;
            let mut row = match event {
                -1 => Contribution::default().interval(point),
                0 | 1 => point,
                2 if self.time2_col < 0 => {
                    return Err("vldaft_cure_eval: interval upper time missing")
                }
                2 => point.interval(at(x(self.time2_col), false)?),
                _ => return Err("vldaft_cure_eval: invalid event code"),
            };
            if self.start_col >= 0 && x(self.start_col) != 0.0
                && self.t0_col >= 0 && x(self.t0_col) > 0.0
            {
                let entry = at(x(self.t0_col), false)?;
                row.ll -= entry.ll;
                row.mu -= entry.mu;
                row.scale -= entry.scale;
                row.cure -= entry.cure;
            }
            ll += row.ll;
            for (j, &col) in self.scale_cols.iter().enumerate() {
                gradient[j] += row.scale * x(col);
            }
            for (j, &col) in self.loc_cols.iter().enumerate() {
                let coupling = if j >= first { row.scale * slope } else { 0.0 };
                gradient[nsc + j] += (row.mu + coupling) * x(col);
            }
            for (j, &col) in self.cure_cols.iter().enumerate() {
                gradient[nsc + nloc + j] += row.cure * x(col);
            }
            for k in 0..theta.len() {
                gradient[nsc + nloc + ncu + k] += row.scale * powers[k];
            }
        }
        Ok((ll, gradient))
    }
}
