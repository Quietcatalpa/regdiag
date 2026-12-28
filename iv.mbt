// Two-stage least squares with first-stage diagnostics. Estimates follow
// statsmodels 0.15.0 `IV2SLS`: X_hat = Z (Z'Z)^-1 Z'X, b = (X_hat'X_hat)^-1
// X_hat'y, residuals y - X b (the structural residuals, not those of the
// second-stage regression), Cov(b) = s^2 (X_hat'X_hat)^-1 with
// s^2 = SSR / (n - k).

///|
/// First-stage regression of one endogenous regressor on all instruments,
/// with the F test that the excluded instruments are jointly zero
/// (rule of thumb: F below 10 signals weak instruments).
pub struct FirstStage {
  /// The endogenous regressor.
  variable : String
  /// R-squared of the first-stage regression.
  rsquared : Double
  /// F statistic for the excluded instruments.
  fvalue : Double
  f_pvalue : Double
  /// Numerator degrees of freedom (number of excluded instruments).
  df_num : Double
  df_den : Double
}

///|
/// A fitted 2SLS model.
pub struct Iv2sls {
  names : Array[String]
  nobs : Int32
  k : Int32
  has_intercept : Bool
  params : FixedArray[Double]
  /// Structural residuals `y - X b`.
  resid : FixedArray[Double]
  ssr : Double
  centered_tss : Double
  uncentered_tss : Double
  /// `(X_hat'X_hat)^-1`.
  normalized_cov : @linalg.Mat
  first_stage : Array[FirstStage]
  // Thin QR of the projected design. Never use y - X_hat b as the IV residual.
  priv projected_q : @linalg.Mat
  priv projected_r : @linalg.Mat
}

///|
/// 2SLS of `y` on the columns of `x`, instrumenting with the columns of `z`.
/// Exogenous regressors (and the intercept) must appear in both `x` and `z`.
/// `endog` lists the indices of the endogenous columns of `x`, and `excluded`
/// lists the indices of the excluded instruments in `z` for first-stage
/// diagnostics.
///
/// Raises `RegError::Shape` for dimension/name mismatches, under-identification
/// (`z.cols < x.cols`), or out-of-range indices in `endog`/`excluded`;
/// `RegError::TooFewObservations` when `n <= z.cols`; and
/// `RegError::Collinear` for rank-deficient `z` or projected `X_hat`.
///
/// ```mbt check
/// test {
///   let x = @linalg.Mat::from_rows([
///     [1.0, 1.0],
///     [1.0, 2.0],
///     [1.0, 3.0],
///     [1.0, 4.0],
///   ])
///   let m = @regdiag.Iv2sls::fit(
///     [2.0, 4.0, 6.0, 8.0],
///     x,
///     x,
///     ["const", "x"],
///     endog=[1],
///     excluded=[1],
///   )
///   assert_true((m.params[1] - 2.0).abs() < 1.0e-12)
/// }
/// ```
pub fn Iv2sls::fit(
  y : FixedArray[Double],
  x : @linalg.Mat,
  z : @linalg.Mat,
  names : Array[String],
  endog~ : Array[Int32],
  excluded~ : Array[Int32],
) -> Iv2sls raise RegError {
  let n = x.rows
  let k = x.cols
  if z.rows != n || y.length() != n {
    raise Shape("y, X and Z must have the same number of rows")
  }
  if z.cols < k {
    raise Shape(
      "under-identified: \{z.cols} instruments for \{k} coefficients (need at least as many)",
    )
  }
  if n <= z.cols {
    raise TooFewObservations(nobs=n, k=z.cols)
  }
  validate_iv_columns(x, z, names, endog, excluded)
  let zqr = @linalg.Qr::new(z) catch {
    @linalg.RankDeficient(j) => raise Collinear("instrument \{j}")
    @linalg.BadShape(msg) => raise Shape(msg)
  }
  let xhat = project_regressors(x, z, zqr)
  let projected_qr = @linalg.Qr::new(xhat) catch {
    @linalg.RankDeficient(j) => raise Collinear(names[j])
    @linalg.BadShape(msg) => raise Shape(msg)
  }
  let params = projected_qr.solve(y)
  let structural_fit = x.mul_vec(params) catch {
    @linalg.BadShape(msg) => raise Shape(msg)
    @linalg.RankDeficient(j) => raise Collinear(names[j])
  }
  let resid = FixedArray::makei(n, i => y[i] - structural_fit[i])
  let (ssr, centered_tss, uncentered_tss) = regression_sums(y, resid)
  let has_intercept = has_constant_column(x)
  let stages = iv_first_stage(x, z, names, endog, excluded)
  {
    names,
    nobs: n,
    k,
    has_intercept,
    params,
    resid,
    ssr,
    centered_tss,
    uncentered_tss,
    normalized_cov: projected_qr.xtx_inverse(),
    first_stage: stages,
    projected_q: projected_qr.thin_q(),
    projected_r: projected_qr.r,
  }
}

///|
fn validate_iv_columns(
  x : @linalg.Mat,
  z : @linalg.Mat,
  names : Array[String],
  endog : Array[Int32],
  excluded : Array[Int32],
) -> Unit raise RegError {
  if names.length() != x.cols {
    raise Shape("\{names.length()} names for \{x.cols} columns")
  }
  for j in endog {
    if j < 0 || j >= x.cols {
      raise Shape("endog index \{j} is not in 0..<\{x.cols}")
    }
  }
  for j in excluded {
    if j < 0 || j >= z.cols {
      raise Shape("excluded index \{j} is not in 0..<\{z.cols}")
    }
  }
}

///|
fn project_regressors(
  x : @linalg.Mat,
  z : @linalg.Mat,
  zqr : @linalg.Qr,
) -> @linalg.Mat raise RegError {
  let n = x.rows
  let k = x.cols
  let xhat = @linalg.Mat::zeros(n, k)
  for j in 0..<k {
    let col = x.column(j)
    let coefficients = zqr.solve(col)
    let fitted = z.mul_vec(coefficients) catch {
      @linalg.BadShape(msg) => raise Shape(msg)
      @linalg.RankDeficient(j) => raise Collinear("instrument \{j}")
    }
    for i in 0..<n {
      xhat.set(i, j, fitted[i])
    }
  }
  xhat
}

///|
fn iv_first_stage(
  x : @linalg.Mat,
  z : @linalg.Mat,
  names : Array[String],
  endog : Array[Int32],
  excluded : Array[Int32],
) -> Array[FirstStage] raise RegError {
  let zn = Array::makei(z.cols, j => "z\{j}")
  let stages : Array[FirstStage] = []
  for j in endog {
    let fs = fit_ols(x.column(j), z, zn, leverages=false)
    let (f, p) = fs.wald_f(excluded, NonRobust)
    stages.push({
      variable: names[j],
      rsquared: fs.rsquared(),
      fvalue: f,
      f_pvalue: p,
      df_num: excluded.length().to_double(),
      df_den: fs.df_resid(),
    })
  }
  stages
}

///|
/// Fits 2SLS from `df`: `exog` are exogenous regressors (an intercept `const`
/// is added unless `intercept=false`), `endog` are endogenous regressors, and
/// `instruments` are the excluded instruments. Exogenous regressors are
/// included in both stages automatically. Rows missing any model variable
/// are dropped via listwise deletion.
///
/// Raises `@data.DataError`, `@linalg.LinalgError`, or `RegError` (`Shape`,
/// `TooFewObservations`, `Collinear`).
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv(
///     "y,w,x,z\n3.1,1,1.1,1.0\n4.9,0,2.0,2.1\n7.2,1,2.9,3.0\n8.8,0,4.1,4.0\n11.1,1,5.0,5.1\n",
///   )
///   let (m, _) = @regdiag.Iv2sls::from_frame(df, "y", exog=["w"], endog=["x"], instruments=[
///     "z",
///   ])
///   inspect(m.first_stage.length(), content="1")
/// }
/// ```
pub fn Iv2sls::from_frame(
  df : @data.DataFrame,
  y_name : String,
  exog~ : Array[String],
  endog~ : Array[String],
  instruments~ : Array[String],
  intercept~ : Bool = true,
) -> (Iv2sls, @data.CompleteCases) raise {
  let vars = [y_name]
  vars.append(exog)
  vars.append(endog)
  vars.append(instruments)
  let cc = df.complete_cases(vars)
  let n = cc.kept.length()
  let exog_offset = 1
  let endog_offset = exog_offset + exog.length()
  let instrument_offset = endog_offset + endog.length()
  let xcols : Array[FixedArray[Double]] = []
  let zcols : Array[FixedArray[Double]] = []
  let names : Array[String] = []
  if intercept {
    xcols.push(FixedArray::make(n, 1.0))
    zcols.push(FixedArray::make(n, 1.0))
    names.push("const")
  }
  for i in 0..<exog.length() {
    let col = cc.columns[exog_offset + i]
    xcols.push(col)
    zcols.push(col)
    names.push(exog[i])
  }
  let endog_idx : Array[Int32] = []
  for i in 0..<endog.length() {
    endog_idx.push(xcols.length())
    xcols.push(cc.columns[endog_offset + i])
    names.push(endog[i])
  }
  let excluded_idx : Array[Int32] = []
  for i in 0..<instruments.length() {
    excluded_idx.push(zcols.length())
    zcols.push(cc.columns[instrument_offset + i])
  }
  let x = @linalg.Mat::from_columns(xcols)
  let z = @linalg.Mat::from_columns(zcols)
  (
    Iv2sls::fit(
      cc.columns[0],
      x,
      z,
      names,
      endog=endog_idx,
      excluded=excluded_idx,
    ),
    cc,
  )
}

///|
/// Residual degrees of freedom `n - k`.
pub fn Iv2sls::df_resid(self : Iv2sls) -> Double {
  (self.nobs - self.k).to_double()
}

///|
/// Model degrees of freedom `k - k_constant`.
pub fn Iv2sls::df_model(self : Iv2sls) -> Double {
  (self.k - (if self.has_intercept { 1 } else { 0 })).to_double()
}

///|
/// `SSR / (n - k)` from the structural residuals.
pub fn Iv2sls::scale(self : Iv2sls) -> Double {
  self.ssr / self.df_resid()
}

///|
// For X_hat = Q R, column i of the left inverse is R^-1 Q[i,:]'.
fn Iv2sls::score(self : Iv2sls, i : Int32, cov : CovType) -> FixedArray[Double] {
  let score = self.projected_q.row(i)
  let mut u = self.resid[i]
  if cov == HC2 || cov == HC3 {
    let mut h = 0.0
    for j in 0..<self.k {
      h += score[j] * score[j]
    }
    // At unit leverage the HC correction is undefined.
    if 1.0 - h <= 1.0e-14 {
      return FixedArray::make(self.k, @double.not_a_number)
    }
    u = u / (if cov == HC2 { (1.0 - h).sqrt() } else { 1.0 - h })
  }
  @linalg.solve_upper(self.projected_r, score)
  for j in 0..<self.k {
    score[j] = score[j] * u
  }
  score
}

///|
/// Classical or sandwich covariance using the structural residuals.
/// HC2/HC3 use projected-design leverage and are undefined at unit leverage.
/// HAC uses the same Bartlett weights and fitted row order as OLS.
pub fn Iv2sls::cov_params(self : Iv2sls, cov : CovType) -> @linalg.Mat {
  match cov {
    NonRobust => {
      let out = self.normalized_cov.copy()
      let scale = self.scale()
      for i in 0..<(self.k * self.k) {
        out.data[i] *= scale
      }
      out
    }
    HAC(maxlags~) =>
      bartlett_covariance(self.nobs, self.k, maxlags, i => self.score(i, HC0))
    HC0 | HC1 | HC2 | HC3 => {
      let out = @linalg.Mat::zeros(self.k, self.k)
      let weight = if cov == HC1 {
        self.nobs.to_double() / self.df_resid()
      } else {
        1.0
      }
      for i in 0..<self.nobs {
        add_score_outer_product(out, self.score(i, cov), weight)
      }
      out
    }
  }
}

///|
/// 2SLS standard errors. Omitting cov preserves classical inference.
pub fn Iv2sls::bse(
  self : Iv2sls,
  cov~ : CovType = NonRobust,
) -> FixedArray[Double] {
  if cov == NonRobust {
    let s2 = self.scale()
    return FixedArray::makei(self.k, j => {
      (s2 * self.normalized_cov.at(j, j)).sqrt()
    })
  }
  let matrix = self.cov_params(cov)
  FixedArray::makei(self.k, j => matrix.at(j, j).sqrt())
}

///|
/// Coefficient divided by its classical or robust standard error.
pub fn Iv2sls::tvalues(
  self : Iv2sls,
  cov~ : CovType = NonRobust,
) -> FixedArray[Double] {
  let se = self.bse(cov~)
  FixedArray::makei(self.k, j => self.params[j] / se[j])
}

///|
/// Two-sided p-values, Student t for classical inference and normal for robust.
pub fn Iv2sls::pvalues(
  self : Iv2sls,
  cov~ : CovType = NonRobust,
) -> FixedArray[Double] {
  let t = self.tvalues(cov~)
  FixedArray::makei(self.k, j => {
    coefficient_pvalue(t[j], self.df_resid(), cov.uses_t())
  })
}

///|
/// Confidence bounds for 2SLS coefficients. Raises Shape unless 0 < alpha < 1.
pub fn Iv2sls::conf_int(
  self : Iv2sls,
  cov~ : CovType = NonRobust,
  alpha~ : Double = default_alpha,
) -> (FixedArray[Double], FixedArray[Double]) raise RegError {
  coefficient_intervals(
    self.params,
    self.bse(cov~),
    self.df_resid(),
    cov.uses_t(),
    alpha,
  )
}

///|
/// R-squared from the structural residuals (can be negative for IV).
pub fn Iv2sls::rsquared(self : Iv2sls) -> Double {
  if self.has_intercept {
    1.0 - self.ssr / self.centered_tss
  } else {
    1.0 - self.ssr / self.uncentered_tss
  }
}
