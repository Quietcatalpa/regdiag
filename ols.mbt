// Ordinary least squares with the summary statistics an econometrics
// report needs. Definitions follow statsmodels 0.15.0 (`OLS.fit()` and
// `RegressionResults`), which the golden tests compare against.

///|
/// Why a model could not be estimated.
#derive(Debug, Eq)
pub(all) suberror RegError {
  /// The named regressor is an exact linear combination of earlier ones.
  Collinear(String)
  /// Not more observations than coefficients.
  TooFewObservations(nobs~ : Int32, k~ : Int32)
  /// Arguments of incompatible sizes.
  Shape(String)
}

///|
/// Covariance estimator for the coefficients.
#derive(Debug, Eq)
pub(all) enum CovType {
  /// `s^2 (X'X)^-1`, valid under homoskedasticity.
  NonRobust
  /// White's heteroskedasticity-consistent estimator.
  HC0
  /// HC0 scaled by `n / (n - k)`.
  HC1
  /// Squared residuals divided by `1 - h_ii`.
  HC2
  /// Squared residuals divided by `(1 - h_ii)^2` (MacKinnon and White 1985).
  HC3
}

///|
/// Short label used in reports.
pub fn CovType::label(self : CovType) -> String {
  match self {
    NonRobust => "nonrobust"
    HC0 => "HC0"
    HC1 => "HC1"
    HC2 => "HC2"
    HC3 => "HC3"
  }
}

///|
/// A fitted linear regression `y = X b + e`.
pub struct Ols {
  /// Coefficient names, one per column of `x`.
  names : Array[String]
  y : FixedArray[Double]
  x : @linalg.Mat
  nobs : Int32
  /// Number of coefficients.
  k : Int32
  /// Whether `x` contains a constant column (statsmodels `k_constant`).
  has_intercept : Bool
  params : FixedArray[Double]
  fitted : FixedArray[Double]
  resid : FixedArray[Double]
  /// `(X'X)^-1`.
  xtx_inv : @linalg.Mat
  /// Diagonal of the hat matrix, `h_ii`.
  leverage : FixedArray[Double]
  /// Sum of squared residuals.
  ssr : Double
  centered_tss : Double
  uncentered_tss : Double
}

///|
fn is_constant_column(x : @linalg.Mat, j : Int32) -> Bool {
  let v = x.at(0, j)
  if v == 0.0 {
    return false
  }
  for i in 1..<x.rows {
    if x.at(i, j) != v {
      return false
    }
  }
  true
}

///|
/// Fits `y` on the columns of `x` (include a column of ones for an
/// intercept). Raises `Collinear(name)` for perfectly collinear regressors.
pub fn Ols::fit(
  y : FixedArray[Double],
  x : @linalg.Mat,
  names : Array[String],
) -> Ols raise RegError {
  let n = x.rows
  let k = x.cols
  if y.length() != n {
    raise Shape("y has \{y.length()} values but X has \{n} rows")
  }
  if names.length() != k {
    raise Shape("\{names.length()} names for \{k} columns")
  }
  if n <= k {
    raise TooFewObservations(nobs=n, k~)
  }
  let qr = @linalg.Qr::new(x) catch {
    @linalg.RankDeficient(j) => raise Collinear(names[j])
    @linalg.BadShape(msg) => raise Shape(msg)
  }
  let params = qr.solve(y)
  let fitted = x.mul_vec(params) catch { _ => panic() }
  let resid = FixedArray::makei(n, i => y[i] - fitted[i])
  let q = qr.thin_q()
  let leverage = FixedArray::makei(n, i => {
    let mut s = 0.0
    for j in 0..<k {
      s = s + q.at(i, j) * q.at(i, j)
    }
    s
  })
  let mut ssr = 0.0
  let mut ybar = 0.0
  let mut utss = 0.0
  for i in 0..<n {
    ssr = ssr + resid[i] * resid[i]
    ybar = ybar + y[i]
    utss = utss + y[i] * y[i]
  }
  ybar = ybar / n.to_double()
  let mut ctss = 0.0
  for i in 0..<n {
    ctss = ctss + (y[i] - ybar) * (y[i] - ybar)
  }
  let mut has_intercept = false
  for j in 0..<k {
    if is_constant_column(x, j) {
      has_intercept = true
    }
  }
  {
    names,
    y,
    x,
    nobs: n,
    k,
    has_intercept,
    params,
    fitted,
    resid,
    xtx_inv: qr.xtx_inverse(),
    leverage,
    ssr,
    centered_tss: ctss,
    uncentered_tss: utss,
  }
}

///|
/// Fits `y_name` on `x_names` from a table, adding an intercept column named
/// `const` first unless `intercept=false`. Rows with a missing value in any
/// of the variables are dropped; the returned `CompleteCases` says which.
pub fn Ols::from_frame(
  df : @data.DataFrame,
  y_name : String,
  x_names : Array[String],
  intercept~ : Bool = true,
) -> (Ols, @data.CompleteCases) raise {
  let vars = [y_name]
  vars.append(x_names)
  let cc = df.complete_cases(vars)
  let (x, names) = frame_design(cc, x_names, intercept)
  (Ols::fit(cc.columns[0], x, names), cc)
}

///|
fn frame_design(
  cc : @data.CompleteCases,
  x_names : Array[String],
  intercept : Bool,
) -> (@linalg.Mat, Array[String]) raise @linalg.LinalgError {
  let cols : Array[FixedArray[Double]] = []
  let names : Array[String] = []
  if intercept {
    cols.push(FixedArray::make(cc.kept.length(), 1.0))
    names.push("const")
  }
  for i in 0..<x_names.length() {
    cols.push(cc.columns[i + 1])
    names.push(x_names[i])
  }
  (@linalg.Mat::from_columns(cols), names)
}

///|
/// 1 if the model has a constant, else 0 (statsmodels `k_constant`).
pub fn Ols::k_constant(self : Ols) -> Int32 {
  if self.has_intercept {
    1
  } else {
    0
  }
}

///|
/// Residual degrees of freedom `n - k`.
pub fn Ols::df_resid(self : Ols) -> Double {
  (self.nobs - self.k).to_double()
}

///|
/// Model degrees of freedom `k - k_constant`.
pub fn Ols::df_model(self : Ols) -> Double {
  (self.k - self.k_constant()).to_double()
}

///|
/// Explained sum of squares (centred when there is an intercept).
pub fn Ols::ess(self : Ols) -> Double {
  if self.has_intercept {
    self.centered_tss - self.ssr
  } else {
    self.uncentered_tss - self.ssr
  }
}

///|
/// R-squared (uncentred when there is no intercept, as in statsmodels).
pub fn Ols::rsquared(self : Ols) -> Double {
  if self.has_intercept {
    1.0 - self.ssr / self.centered_tss
  } else {
    1.0 - self.ssr / self.uncentered_tss
  }
}

///|
/// Adjusted R-squared.
pub fn Ols::rsquared_adj(self : Ols) -> Double {
  1.0 -
  (self.nobs - self.k_constant()).to_double() /
  self.df_resid() *
  (1.0 - self.rsquared())
}

///|
/// Residual variance `s^2 = SSR / (n - k)`.
pub fn Ols::scale(self : Ols) -> Double {
  self.ssr / self.df_resid()
}

///|
/// Gaussian log-likelihood at the estimates.
pub fn Ols::llf(self : Ols) -> Double {
  let n = self.nobs.to_double()
  -0.5 * n * (@math.ln(2.0 * 3.141592653589793) + @math.ln(self.ssr / n) + 1.0)
}

///|
/// Akaike information criterion.
pub fn Ols::aic(self : Ols) -> Double {
  -2.0 * self.llf() + 2.0 * (self.df_model() + self.k_constant().to_double())
}

///|
/// Bayesian information criterion.
pub fn Ols::bic(self : Ols) -> Double {
  -2.0 * self.llf() +
  @math.ln(self.nobs.to_double()) *
  (self.df_model() + self.k_constant().to_double())
}

///|
/// `sqrt(max eigenvalue / min eigenvalue)` of `X'X` (statsmodels
/// `condition_number`); large values signal near-collinearity.
pub fn Ols::condition_number(self : Ols) -> Double {
  let ev = @linalg.symmetric_eigenvalues(self.x.gram()) catch { _ => panic() }
  (ev[ev.length() - 1] / ev[0]).sqrt()
}

///|
/// Covariance matrix of the coefficients.
pub fn Ols::cov_params(self : Ols, cov : CovType) -> @linalg.Mat {
  let k = self.k
  match cov {
    NonRobust => {
      let s2 = self.scale()
      let out = self.xtx_inv.copy()
      for i in 0..<(k * k) {
        out.data[i] = out.data[i] * s2
      }
      out
    }
    _ => {
      // sandwich (X'X)^-1 X' diag(w) X (X'X)^-1
      let w = FixedArray::makei(self.nobs, i => {
        let e2 = self.resid[i] * self.resid[i]
        match cov {
          HC2 => e2 / (1.0 - self.leverage[i])
          HC3 => e2 / ((1.0 - self.leverage[i]) * (1.0 - self.leverage[i]))
          _ => e2
        }
      })
      let meat = @linalg.Mat::zeros(k, k)
      for i in 0..<self.nobs {
        for a in 0..<k {
          let xa = self.x.at(i, a) * w[i]
          for b in 0..<k {
            meat.data[a * k + b] = meat.data[a * k + b] + xa * self.x.at(i, b)
          }
        }
      }
      let out = self.xtx_inv.mul(meat).mul(self.xtx_inv) catch { _ => panic() }
      if cov == HC1 {
        let factor = self.nobs.to_double() / self.df_resid()
        for i in 0..<(k * k) {
          out.data[i] = out.data[i] * factor
        }
      }
      out
    }
  }
}

///|
/// Standard errors.
pub fn Ols::bse(self : Ols, cov : CovType) -> FixedArray[Double] {
  let c = self.cov_params(cov)
  FixedArray::makei(self.k, j => c.at(j, j).sqrt())
}

///|
/// t (or z) statistics `b / se`.
pub fn Ols::tvalues(self : Ols, cov : CovType) -> FixedArray[Double] {
  let se = self.bse(cov)
  FixedArray::makei(self.k, j => self.params[j] / se[j])
}

///|
/// Whether coefficient inference uses Student's t (`true`) or the normal.
pub fn CovType::uses_t(self : CovType) -> Bool {
  self == NonRobust
}

///|
fn coefficient_pvalue(stat : Double, df_resid : Double, use_t : Bool) -> Double {
  if use_t {
    @dist.t_two_sided(stat, df_resid)
  } else {
    2.0 * @dist.normal_sf(stat.abs())
  }
}

///|
/// Two-sided p-values of the coefficient tests.
pub fn Ols::pvalues(self : Ols, cov : CovType) -> FixedArray[Double] {
  let t = self.tvalues(cov)
  FixedArray::makei(self.k, j => {
    coefficient_pvalue(t[j], self.df_resid(), cov.uses_t())
  })
}

///|
let default_alpha : Double = 0.05

///|
fn validate_alpha(alpha : Double) -> Unit raise RegError {
  if !(alpha > 0.0 && alpha < 1.0) {
    raise Shape("alpha must be in (0, 1)")
  }
}

///|
fn coefficient_intervals(
  params : FixedArray[Double],
  se : FixedArray[Double],
  df_resid : Double,
  use_t : Bool,
  alpha : Double,
) -> (FixedArray[Double], FixedArray[Double]) raise RegError {
  validate_alpha(alpha)
  let q = if use_t {
    @dist.t_isf(alpha / 2.0, df_resid)
  } else {
    @dist.normal_isf(alpha / 2.0)
  }
  let k = params.length()
  (
    FixedArray::makei(k, j => params[j] - q * se[j]),
    FixedArray::makei(k, j => params[j] + q * se[j]),
  )
}

///|
/// Confidence bounds `(lower, upper)` at level `1 - alpha`, using Student's t
/// for classical covariance and the standard normal for HC0–HC3.
/// Raises `Shape` unless `0 < alpha < 1`.
pub fn Ols::conf_int(
  self : Ols,
  cov : CovType,
  alpha~ : Double = default_alpha,
) -> (FixedArray[Double], FixedArray[Double]) raise RegError {
  coefficient_intervals(
    self.params,
    self.bse(cov),
    self.df_resid(),
    cov.uses_t(),
    alpha,
  )
}

///|
/// Overall F statistic for "all slopes are zero": `(ESS / df_model) /
/// (SSR / df_resid)` for the non-robust covariance, a Wald F built from the
/// chosen robust covariance otherwise.
pub fn Ols::fvalue(self : Ols, cov : CovType) -> Double {
  if cov == NonRobust {
    return self.ess() / self.df_model() / (self.ssr / self.df_resid())
  }
  let idx : Array[Int32] = []
  for j in 0..<self.k {
    if !is_constant_column(self.x, j) {
      idx.push(j)
    }
  }
  let q = idx.length()
  let c = self.cov_params(cov)
  let v = @linalg.Mat::zeros(q, q)
  for a in 0..<q {
    for b in 0..<q {
      v.set(a, b, c.at(idx[a], idx[b]))
    }
  }
  let vinv = @linalg.spd_inverse(v) catch { _ => return @double.not_a_number }
  let rb = FixedArray::makei(q, a => self.params[idx[a]])
  let mut w = 0.0
  for a in 0..<q {
    for b in 0..<q {
      w = w + rb[a] * vinv.at(a, b) * rb[b]
    }
  }
  w / q.to_double()
}

///|
/// p-value of `fvalue` from `F(df_model, df_resid)`.
pub fn Ols::f_pvalue(self : Ols, cov : CovType) -> Double {
  @dist.f_sf(self.fvalue(cov), self.df_model(), self.df_resid())
}
