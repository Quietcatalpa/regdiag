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
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for RegError with fn output(self, logger) {
  match self {
    Collinear(name) =>
      logger.write_string(
        "\{name} is an exact linear combination of the other regressors (perfect collinearity); drop it",
      )
    TooFewObservations(nobs~, k~) =>
      logger.write_string("only \{nobs} observations for \{k} coefficients")
    Shape(message) => logger.write_string(message)
  }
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
  /// Newey–West with a Bartlett kernel and no small-sample correction.
  /// Lags count positions in the fitted row order. Zero gives HC0.
  HAC(maxlags~ : UInt32)
}

///|
/// Short label used in text and JSON reports.
///
/// ```mbt check
/// test {
///   inspect(@regdiag.CovType::HC3.label(), content="HC3")
///   inspect(
///     @regdiag.CovType::HAC(maxlags=2).label(),
///     content="HAC (Newey-West, 2 lags)",
///   )
/// }
/// ```
pub fn CovType::label(self : CovType) -> String {
  match self {
    NonRobust => "nonrobust"
    HC0 => "HC0"
    HC1 => "HC1"
    HC2 => "HC2"
    HC3 => "HC3"
    HAC(maxlags~) => "HAC (Newey-West, \{maxlags} lags)"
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
  priv r : @linalg.Mat
}

///|
/// Fits `y` on the columns of `x` (include a column of ones for an
/// intercept), with coefficient labels `names`.
///
/// Raises `RegError::Shape` when `y` or `names` does not match `x`,
/// `RegError::TooFewObservations` when `n <= k`, and
/// `RegError::Collinear(name)` when a column is perfectly collinear.
///
/// ```mbt check
/// test {
///   let x = @linalg.Mat::from_rows([
///     [1.0, 1.0],
///     [1.0, 2.0],
///     [1.0, 3.0],
///     [1.0, 4.0],
///   ])
///   let m = @regdiag.Ols::fit([2.0, 4.0, 6.0, 8.0], x, ["const", "x"])
///   assert_true((m.params[1] - 2.0).abs() < 1.0e-12)
/// }
/// ```
pub fn Ols::fit(
  y : FixedArray[Double],
  x : @linalg.Mat,
  names : Array[String],
) -> Ols raise RegError {
  fit_ols(y, x, names, leverages=true)
}

///|
/// `Ols::fit`, or with `leverages=false` the same fit with an empty `leverage`.
/// The tests that run auxiliary regressions need only their sums of squares and
/// coefficients, and the leverages cost about as much as the fit itself.
fn fit_ols(
  y : FixedArray[Double],
  x : @linalg.Mat,
  names : Array[String],
  leverages~ : Bool,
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
  let qr = regression_qr(x, names)
  let params = qr.solve(y)
  let fitted = x.mul_vec(params) catch { _ => panic() }
  let resid = FixedArray::makei(n, i => y[i] - fitted[i])
  let leverage = if leverages {
    let q = qr.thin_q()
    FixedArray::makei(n, i => {
      let mut s = 0.0
      for j in 0..<k {
        s = s + q.at(i, j) * q.at(i, j)
      }
      s
    })
  } else {
    []
  }
  let (ssr, centered_tss, uncentered_tss) = regression_sums(y, resid)
  let has_intercept = has_constant_column(x)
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
    centered_tss,
    uncentered_tss,
    r: qr.r,
  }
}

///|
fn regression_qr(
  x : @linalg.Mat,
  names : Array[String],
) -> @linalg.Qr raise RegError {
  @linalg.Qr::new(x) catch {
    @linalg.RankDeficient(j) => raise Collinear(names[j])
    @linalg.BadShape(msg) => raise Shape(msg)
  }
}

///|
fn Ols::row_order(self : Ols, sort_by : Int32?) -> Array[Int32] raise RegError {
  let order = Array::makei(self.nobs, i => i)
  if sort_by is Some(column) {
    if column < 0 || column >= self.k {
      raise Shape("sort_by column \{column} is not in 0..<\{self.k}")
    }
    order.sort_by((a, b) => {
      let by_value = self.x.at(a, column).compare(self.x.at(b, column))
      if by_value == 0 {
        a.compare(b)
      } else {
        by_value
      }
    })
  }
  order
}

///|
fn Ols::subsample(
  self : Ols,
  order : Array[Int32],
  lo : Int32,
  hi : Int32,
) -> (FixedArray[Double], @linalg.Mat) {
  let n = hi - lo
  let y = FixedArray::makei(n, i => self.y[order[lo + i]])
  let x = @linalg.Mat::zeros(n, self.k)
  for i in 0..<n {
    let row = order[lo + i]
    for j in 0..<self.k {
      x.set(i, j, self.x.at(row, j))
    }
  }
  (y, x)
}

///|
/// Fits `y_name` on `x_names` from `df`, adding an intercept column named
/// `const` first unless `intercept=false`.
///
/// Rows with a missing value in any of the variables are dropped; the returned
/// `CompleteCases` records which rows were kept or dropped.
/// Raises `@data.DataError` (such as `UnknownColumn`), `@linalg.LinalgError`,
/// or `RegError` (`TooFewObservations`, `Collinear`, `Shape`).
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n2,1\n4,2\n6,3\nNA,4\n")
///   let (m, cc) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   inspect(m.nobs, content="3")
///   inspect(cc.dropped.length(), content="1")
/// }
/// ```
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
    HAC(maxlags=0) => self.cov_params(HC0)
    HAC(maxlags~) => self.hac_covariance(maxlags)
    HC0 | HC1 | HC2 | HC3 => {
      let out = @linalg.Mat::zeros(k, k)
      let weight = if cov == HC1 {
        self.nobs.to_double() / self.df_resid()
      } else {
        1.0
      }
      for i in 0..<self.nobs {
        let residual = match cov {
          HC2 => self.resid[i] / (1.0 - self.leverage[i]).sqrt()
          HC3 => self.resid[i] / (1.0 - self.leverage[i])
          _ => self.resid[i]
        }
        add_score_outer_product(out, self.covariance_score(i, residual), weight)
      }
      out
    }
  }
}

///|
fn Ols::covariance_score(
  self : Ols,
  i : Int32,
  residual : Double,
) -> FixedArray[Double] {
  // Solve R' q_i = x_i and R s_i = q_i before accumulating the sandwich.
  // This avoids multiplying the outer products by (X'X)^-1 on both sides.
  let score = self.x.row(i)
  for a in 0..<self.k {
    let mut value = score[a]
    for b in 0..<a {
      value = value - self.r.at(b, a) * score[b]
    }
    score[a] = value / self.r.at(a, a)
  }
  @linalg.solve_upper(self.r, score)
  for a in 0..<self.k {
    score[a] = score[a] * residual
  }
  score
}

///|
/// Standard errors for each coefficient under covariance estimator `cov`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n2.1,1\n3.9,2\n6.2,3\n7.8,4\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   assert_true(m.bse(@regdiag.CovType::HC3)[1] > 0.0)
/// }
/// ```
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
/// for classical covariance (`NonRobust`) and the standard normal for `HC0`–`HC3`
/// and `HAC`.
///
/// `alpha` defaults to `0.05`. Raises `RegError::Shape` unless `0 < alpha < 1`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n2.1,1\n3.9,2\n6.2,3\n7.8,4\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let (lo, hi) = m.conf_int(@regdiag.CovType::NonRobust, alpha=0.05)
///   assert_true(lo[1] < m.params[1] && m.params[1] < hi[1])
/// }
/// ```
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
  match wald_f_statistic(self.params, self.cov_params(cov), idx) {
    Some(f) => f
    None => @double.not_a_number
  }
}

///|
/// p-value of `fvalue` from `F(df_model, df_resid)`.
pub fn Ols::f_pvalue(self : Ols, cov : CovType) -> Double {
  @dist.f_sf(self.fvalue(cov), self.df_model(), self.df_resid())
}
