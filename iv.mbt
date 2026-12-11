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
}

///|
/// 2SLS of `y` on the columns of `x`, instrumenting with the columns of `z`.
/// Exogenous regressors (and the intercept) must appear in both `x` and `z`.
/// `endog` lists the indices of the endogenous columns of `x`, `excluded`
/// the indices of the excluded instruments in `z`; they are used for the
/// first-stage diagnostics.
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
  let zqr = @linalg.Qr::new(z) catch {
    @linalg.RankDeficient(j) => raise Collinear("instrument \{j}")
    @linalg.BadShape(msg) => raise Shape(msg)
  }
  // first stage: fitted values of every column of X
  let xhat = @linalg.Mat::zeros(n, k)
  for j in 0..<k {
    let col = x.column(j)
    let g = zqr.solve(col)
    let fitted = z.mul_vec(g) catch { _ => panic() }
    for i in 0..<n {
      xhat.set(i, j, fitted[i])
    }
  }
  let hqr = @linalg.Qr::new(xhat) catch {
    @linalg.RankDeficient(j) => raise Collinear(names[j])
    @linalg.BadShape(msg) => raise Shape(msg)
  }
  let params = hqr.solve(y)
  let fit = x.mul_vec(params) catch { _ => panic() }
  let resid = FixedArray::makei(n, i => y[i] - fit[i])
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
  // first-stage diagnostics for each endogenous regressor
  let zn = Array::makei(z.cols, j => "z\{j}")
  let stages : Array[FirstStage] = []
  for j in endog {
    let fs = Ols::fit(x.column(j), z, zn)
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
  {
    names,
    nobs: n,
    k,
    has_intercept,
    params,
    resid,
    ssr,
    centered_tss: ctss,
    uncentered_tss: utss,
    normalized_cov: hqr.xtx_inverse(),
    first_stage: stages,
  }
}

///|
/// 2SLS from a table: `exog` are exogenous regressors (an intercept is added
/// unless `intercept=false`), `endog` the endogenous ones, `instruments` the
/// excluded instruments. Rows missing any of the variables are dropped.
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
  let col = (name : String) => {
    for v in 0..<vars.length() {
      if vars[v] == name {
        return cc.columns[v]
      }
    }
    panic()
  }
  let xcols : Array[FixedArray[Double]] = []
  let zcols : Array[FixedArray[Double]] = []
  let names : Array[String] = []
  if intercept {
    xcols.push(FixedArray::make(n, 1.0))
    zcols.push(FixedArray::make(n, 1.0))
    names.push("const")
  }
  for v in exog {
    xcols.push(col(v))
    zcols.push(col(v))
    names.push(v)
  }
  let endog_idx : Array[Int32] = []
  for v in endog {
    endog_idx.push(xcols.length())
    xcols.push(col(v))
    names.push(v)
  }
  let excluded_idx : Array[Int32] = []
  for v in instruments {
    excluded_idx.push(zcols.length())
    zcols.push(col(v))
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
pub fn Iv2sls::df_resid(self : Iv2sls) -> Double {
  (self.nobs - self.k).to_double()
}

///|
pub fn Iv2sls::df_model(self : Iv2sls) -> Double {
  (self.k - (if self.has_intercept { 1 } else { 0 })).to_double()
}

///|
/// `SSR / (n - k)` from the structural residuals.
pub fn Iv2sls::scale(self : Iv2sls) -> Double {
  self.ssr / self.df_resid()
}

///|
pub fn Iv2sls::bse(self : Iv2sls) -> FixedArray[Double] {
  let s2 = self.scale()
  FixedArray::makei(self.k, j => (s2 * self.normalized_cov.at(j, j)).sqrt())
}

///|
pub fn Iv2sls::tvalues(self : Iv2sls) -> FixedArray[Double] {
  let se = self.bse()
  FixedArray::makei(self.k, j => self.params[j] / se[j])
}

///|
/// Two-sided p-values from Student's t with `n - k` degrees of freedom.
pub fn Iv2sls::pvalues(self : Iv2sls) -> FixedArray[Double] {
  let t = self.tvalues()
  FixedArray::makei(self.k, j => coefficient_pvalue(t[j], self.df_resid(), true))
}

///|
/// Student's t confidence bounds using the structural standard errors.
/// Raises `Shape` unless `0 < alpha < 1`.
pub fn Iv2sls::conf_int(
  self : Iv2sls,
  alpha~ : Double = default_alpha,
) -> (FixedArray[Double], FixedArray[Double]) raise RegError {
  coefficient_intervals(self.params, self.bse(), self.df_resid(), true, alpha)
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
