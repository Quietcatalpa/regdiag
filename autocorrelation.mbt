// Residual autocorrelation: the Durbin-Watson statistic and the
// Breusch-Godfrey LM test, following statsmodels 0.15.0 `durbin_watson` and
// `acorr_breusch_godfrey` (pre-sample residuals set to zero, a constant added
// to the auxiliary regression when the model has none).

///|
/// `sum (e_t - e_{t-1})^2 / sum e_t^2`; about 2 without first-order
/// autocorrelation, towards 0 for positive and towards 4 for negative.
pub fn Ols::durbin_watson(self : Ols) -> Double {
  let e = self.resid
  let mut num = 0.0
  let mut den = 0.0
  for t in 0..<e.length() {
    if t > 0 {
      num = num + (e[t] - e[t - 1]) * (e[t] - e[t - 1])
    }
    den = den + e[t] * e[t]
  }
  num / den
}

///|
/// Wald F test that the coefficients at positions `idx` are all zero, with
/// the given covariance; returns `(F, p-value)` with `F(q, df_resid)`.
pub fn Ols::wald_f(
  self : Ols,
  idx : Array[Int32],
  cov : CovType,
) -> (Double, Double) {
  let q = idx.length()
  let c = self.cov_params(cov)
  let v = @linalg.Mat::zeros(q, q)
  for a in 0..<q {
    for b in 0..<q {
      v.set(a, b, c.at(idx[a], idx[b]))
    }
  }
  let vinv = @linalg.spd_inverse(v) catch {
    _ => return (@double.not_a_number, @double.not_a_number)
  }
  let mut w = 0.0
  for a in 0..<q {
    for b in 0..<q {
      w = w + self.params[idx[a]] * vinv.at(a, b) * self.params[idx[b]]
    }
  }
  let f = w / q.to_double()
  (f, @dist.f_sf(f, q.to_double(), self.df_resid()))
}

///|
/// Breusch-Godfrey test for autocorrelation up to order `nlags` (default
/// `min(10, n / 5)`): residuals are regressed on the regressors and their own
/// lags 1..nlags (zeros before the sample). LM = `n R^2 ~ chi2(nlags)`; the
/// F form tests the lag coefficients jointly.
pub fn Ols::breusch_godfrey(
  self : Ols,
  nlags? : Int32,
) -> LmTest raise RegError {
  let n = self.nobs
  let p = match nlags {
    Some(v) => v
    None => if 10 < n / 5 { 10 } else { n / 5 }
  }
  if p < 1 {
    raise Shape("nlags must be at least 1")
  }
  let first_lag = self.k + 1 - self.k_constant()
  let max_lags = n - first_lag - 1
  if p > max_lags {
    raise Shape("nlags must be at most \{max_lags} for this model")
  }
  let cols : Array[FixedArray[Double]] = []
  for j in 0..<self.k {
    cols.push(self.x.column(j))
  }
  if !self.has_intercept {
    cols.push(FixedArray::make(n, 1.0))
  }
  for lag in 1..<=p {
    cols.push(
      FixedArray::makei(n, t => if t >= lag { self.resid[t - lag] } else { 0.0 }),
    )
  }
  let names = Array::makei(cols.length(), j => "c\{j}")
  let x = @linalg.Mat::from_columns(cols) catch { _ => panic() }
  let aux = Ols::fit(self.resid, x, names)
  let lm = n.to_double() * aux.rsquared()
  let (f, fp) = aux.wald_f(Array::makei(p, j => first_lag + j), NonRobust)
  {
    lm,
    lm_pvalue: @dist.chi2_sf(lm, p.to_double()),
    lm_df: p.to_double(),
    fvalue: f,
    f_pvalue: fp,
    f_df: (p.to_double(), aux.df_resid()),
  }
}
