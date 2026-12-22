///|
/// Invalid weights supplied to a weighted least-squares fit.
#derive(Debug, Eq)
pub(all) suberror WeightError {
  /// The number of weights does not match the number of rows in `x`.
  WeightLength(expected~ : Int32, actual~ : Int32)
  /// Zero-based observation index of a nonpositive or nonfinite weight.
  InvalidWeight(row~ : Int32)
}

///|
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for WeightError with fn output(self, logger) {
  match self {
    WeightLength(expected~, actual~) =>
      logger.write_string("expected \{expected} weights, got \{actual}")
    InvalidWeight(row~) =>
      logger.write_string(
        "weight \{row + 1} must be finite and strictly positive",
      )
  }
}

///|
/// Weighted least squares with positive precision weights. Fitted values and
/// residuals are on the original response scale, and leverage is for the
/// weighted design.
pub struct Wls {
  names : Array[String]
  weight_name : String
  nobs : Int32
  k : Int32
  has_intercept : Bool
  params : FixedArray[Double]
  fitted : FixedArray[Double]
  resid : FixedArray[Double]
  leverage : FixedArray[Double]
  priv weighted : Ols
  priv constant_index : Int32?
}

///|
fn spans_constant(x : @linalg.Mat) -> Bool {
  // Detect an implicit constant on the original design so that a small
  // weight cannot hide an observation that makes the design nonconstant.
  let qr = @linalg.Qr::new(x) catch { _ => return false }
  let ones = FixedArray::make(x.rows, 1.0)
  qr.apply_qt(ones)
  let mut error2 = 0.0
  for i in x.cols..<x.rows {
    error2 = error2 + ones[i] * ones[i]
  }
  let n = x.rows.to_double()
  let tol = n * 2.220446049250313e-16
  error2 <= tol * tol * n
}

///|
/// Fits WLS by QR after multiplying each row of `x` and `y` by the square root
/// of `weights`. Include a column of ones in `x` to fit an explicit intercept.
///
/// `weight_name` labels the weight column in reports (defaults to `"weights"`).
/// Raises `WeightError::WeightLength` if `weights.length() != x.rows`,
/// `WeightError::InvalidWeight` if any weight is `<= 0`, `NaN`, or infinite,
/// and `RegError` (`Shape`, `TooFewObservations`, `Collinear`) for invalid or
/// rank-deficient designs.
///
/// ```mbt check
/// test {
///   let x = @linalg.Mat::from_rows([
///     [1.0, 1.0],
///     [1.0, 2.0],
///     [1.0, 3.0],
///     [1.0, 4.0],
///   ])
///   let m = @regdiag.Wls::fit([2.0, 4.0, 6.0, 8.0], x, [1.0, 2.0, 1.0, 2.0], [
///     "const", "x",
///   ])
///   assert_true((m.params[1] - 2.0).abs() < 1.0e-12)
/// }
/// ```
pub fn Wls::fit(
  y : FixedArray[Double],
  x : @linalg.Mat,
  weights : FixedArray[Double],
  names : Array[String],
  weight_name~ : String = "weights",
) -> Wls raise {
  let n = x.rows
  let k = x.cols
  if weights.length() != n {
    raise WeightLength(expected=n, actual=weights.length())
  }
  if y.length() != n {
    raise Shape("y has \{y.length()} values but X has \{n} rows")
  }
  let mut max_weight = 0.0
  for i in 0..<n {
    let w = weights[i]
    if w <= 0.0 || w.is_nan() || w.is_inf() {
      raise InvalidWeight(row=i)
    }
    max_weight = max_weight.max(w)
  }
  // A common weight factor cancels out of inference and R-squared.
  let root_max = max_weight.sqrt()
  let roots = FixedArray::makei(n, i => weights[i].sqrt() / root_max)
  let wy = FixedArray::makei(n, i => roots[i] * y[i])
  let wx = @linalg.Mat::zeros(n, k)
  for i in 0..<n {
    for j in 0..<k {
      wx.set(i, j, roots[i] * x.at(i, j))
    }
  }
  let fit = Ols::fit(wy, wx, names)
  let mut constant_index = None
  for j in 0..<k {
    if is_constant_column(x, j) {
      constant_index = Some(j)
      break
    }
  }
  let has_intercept = constant_index is Some(_) || spans_constant(x)
  let weight_sum = @linalg.dot(roots, roots)
  let mean = @linalg.dot(roots, wy) / weight_sum
  let mut centered_tss = 0.0
  for i in 0..<n {
    let centered = roots[i] * (y[i] - mean)
    centered_tss = centered_tss + centered * centered
  }
  let fitted = x.mul_vec(fit.params) catch { _ => panic() }
  {
    names,
    weight_name,
    nobs: n,
    k,
    has_intercept,
    params: fit.params,
    fitted,
    resid: FixedArray::makei(n, i => y[i] - fitted[i]),
    leverage: fit.leverage,
    weighted: { ..fit, has_intercept, centered_tss, },
    constant_index,
  }
}

///|
/// Fits weighted least squares on complete cases of `y_name`, `x_names`, and
/// `weight_name` from `df`, adding an intercept column `const` unless
/// `intercept=false`.
///
/// Rows with missing weights are counted in the returned `CompleteCases`.
/// Retained weights must be finite and strictly positive. `InvalidWeight`
/// reports the zero-based row index in the original table.
/// Raises `@data.DataError`, `@linalg.LinalgError`, `WeightError`, or `RegError`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x,w\n2,1,1\n4,2,2\n6,3,1\n8,4,2\n")
///   let (m, _) = @regdiag.Wls::from_frame(df, "y", ["x"], "w")
///   assert_true((m.rsquared() - 1.0).abs() < 1.0e-12)
/// }
/// ```
pub fn Wls::from_frame(
  df : @data.DataFrame,
  y_name : String,
  x_names : Array[String],
  weight_name : String,
  intercept~ : Bool = true,
) -> (Wls, @data.CompleteCases) raise {
  let vars = [y_name]
  vars.append(x_names)
  let weight_index = match vars.search(weight_name) {
    Some(i) => i
    None => {
      vars.push(weight_name)
      vars.length() - 1
    }
  }
  let cc = df.complete_cases(vars)
  let (x, names) = frame_design(cc, x_names, intercept)
  let model = Wls::fit(
    cc.columns[0],
    x,
    cc.columns[weight_index],
    names,
    weight_name~,
  ) catch {
    InvalidWeight(row~) => raise InvalidWeight(row=cc.kept[row])
    e => raise e
  }
  (model, cc)
}

///|
/// Coefficient covariance using the weighted design and whitened residuals.
pub fn Wls::cov_params(self : Wls, cov : CovType) -> @linalg.Mat {
  self.weighted.cov_params(cov)
}

///|
/// Standard errors for each coefficient under covariance estimator `cov` on the
/// weighted fit.
pub fn Wls::bse(self : Wls, cov : CovType) -> FixedArray[Double] {
  self.weighted.bse(cov)
}

///|
/// t (or z) statistics `params[j] / bse[j]` for covariance estimator `cov`.
pub fn Wls::tvalues(self : Wls, cov : CovType) -> FixedArray[Double] {
  self.weighted.tvalues(cov)
}

///|
/// Two-sided p-values for each coefficient under `cov` (Student's t for
/// `NonRobust`, standard normal for `HC0`–`HC3` and `HAC`).
pub fn Wls::pvalues(self : Wls, cov : CovType) -> FixedArray[Double] {
  self.weighted.pvalues(cov)
}

///|
/// Confidence bounds `(lower, upper)` at level `1 - alpha` using the weighted
/// fit's standard errors and the same inference distribution as `pvalues`.
///
/// `alpha` defaults to `0.05`. Raises `RegError::Shape` unless `0 < alpha < 1`.
pub fn Wls::conf_int(
  self : Wls,
  cov : CovType,
  alpha~ : Double = default_alpha,
) -> (FixedArray[Double], FixedArray[Double]) raise RegError {
  self.weighted.conf_int(cov, alpha~)
}

///|
/// Model degrees of freedom `k - k_constant`.
pub fn Wls::df_model(self : Wls) -> Double {
  self.weighted.df_model()
}

///|
/// Residual degrees of freedom `n - k`.
pub fn Wls::df_resid(self : Wls) -> Double {
  self.weighted.df_resid()
}

///|
/// Weighted R-squared, centered at the weighted mean if the design spans a
/// constant and uncentered otherwise.
pub fn Wls::rsquared(self : Wls) -> Double {
  self.weighted.rsquared()
}

///|
/// Adjusted weighted R-squared.
pub fn Wls::rsquared_adj(self : Wls) -> Double {
  self.weighted.rsquared_adj()
}

///|
/// Overall F, or Wald F for HC0–HC3 and HAC. With only an intercept or with an
/// implicit intercept and robust covariance, the test is undefined.
pub fn Wls::fvalue(self : Wls, cov : CovType) -> Double {
  if self.df_model() == 0.0 {
    return @double.not_a_number
  }
  if cov == NonRobust {
    return self.weighted.fvalue(cov)
  }
  if self.has_intercept && self.constant_index is None {
    return @double.not_a_number
  }
  let slopes : Array[Int32] = []
  for j in 0..<self.k {
    if self.constant_index != Some(j) {
      slopes.push(j)
    }
  }
  self.weighted.wald_f(slopes, cov).0
}

///|
/// p-value of the overall `fvalue(cov)` from `F(df_model, df_resid)`, or `NaN`
/// when `fvalue(cov)` is undefined.
pub fn Wls::f_pvalue(self : Wls, cov : CovType) -> Double {
  @dist.f_sf(self.fvalue(cov), self.df_model(), self.df_resid())
}
