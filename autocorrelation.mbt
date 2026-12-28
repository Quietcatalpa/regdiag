// Residual autocorrelation: the Durbin-Watson statistic and the
// Breusch-Godfrey LM test, following statsmodels 0.15.0 `durbin_watson` and
// `acorr_breusch_godfrey` (pre-sample residuals set to zero, a constant added
// to the auxiliary regression when the model has none).

///|
/// Durbin-Watson statistic `sum (e_t - e_{t-1})^2 / sum e_t^2`; about 2 without
/// first-order autocorrelation, towards 0 for positive and towards 4 for
/// negative autocorrelation.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,1\n3,2\n2,3\n5,4\n4,5\n7,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   assert_true(m.durbin_watson() > 2.0)
/// }
/// ```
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
/// Breusch-Godfrey test for autocorrelation up to order `nlags` (default
/// `min(10, n / 5)`): residuals are regressed on the regressors and their own
/// lags `1..nlags` (zeros before the sample). `LM = n R^2 ~ chi2(nlags)`; the
/// F form tests the lag coefficients jointly.
///
/// Raises `RegError::Shape` when `nlags < 1` or `nlags` exceeds the auxiliary
/// regression's residual capacity, or `RegError::Collinear` /
/// `RegError::TooFewObservations` if the auxiliary regression fails.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv(
///     "y,x\n1,1\n3,2\n2,3\n5,4\n4,5\n7,6\n6,7\n9,8\n8,9\n11,10\n",
///   )
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   inspect(m.breusch_godfrey(nlags=1).lm_df, content="1")
/// }
/// ```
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
  let aux = fit_ols(self.resid, x, names, leverages=false)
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
