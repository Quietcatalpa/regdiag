///|
#derive(@json.FromJson)
struct RandomSettings {
  n : Int32
  k : Int32
  intercept : Bool
  alpha : Double
}

///|
#derive(@json.FromJson)
struct RandomFit {
  params : FixedArray[Double]
  resid : FixedArray[Double]
  df_model : Int32
  df_resid : Int32
  rsquared : Double
}

///|
#derive(@json.FromJson)
struct RandomInference {
  bse : FixedArray[Double]
  tvalues : FixedArray[Double]
  pvalues : FixedArray[Double]
  ci_low : FixedArray[Double]
  ci_high : FixedArray[Double]
}

///|
#derive(@json.FromJson)
struct RandomCovariance {
  kind : String
  lags : UInt32
  use_t : Bool
  matrix : Array[FixedArray[Double]]
  inference : RandomInference
  fvalue : Double
  f_pvalue : Double
  wald : FixedArray[Double]?
}

///|
#derive(@json.FromJson)
struct RandomLinear {
  settings : RandomSettings
  x : Array[Array[Double]]
  y : FixedArray[Double]
  fit : RandomFit
  fitted : FixedArray[Double]
  leverage : FixedArray[Double]
  rsquared_adj : Double
  covariances : Array[RandomCovariance]
}

///|
#derive(@json.FromJson)
struct RandomOls {
  linear : RandomLinear
  wald_indices : Array[Int32]
  ssr : Double
  ess : Double
  scale : Double
  llf : Double
  aic : Double
  bic : Double
  condition_number : Double
  diagnostics : RandomDiagnostics
}

///|
#derive(@json.FromJson)
struct RandomWls {
  linear : RandomLinear
  weights : FixedArray[Double]
}

///|
#derive(@json.FromJson)
struct RandomIv {
  settings : RandomSettings
  x : Array[Array[Double]]
  y : FixedArray[Double]
  z : Array[Array[Double]]
  fit : RandomFit
  inference : RandomInference
  normalized_cov : Array[FixedArray[Double]]
  ssr : Double
  scale : Double
  endog : Array[Int32]
  excluded : Array[Int32]
  stages : Array[RandomFirstStage]
}

///|
#derive(@json.FromJson)
struct RandomFirstStage {
  rsquared : Double
  fvalue : Double
  f_pvalue : Double
  df_num : Int32
  df_resid : Int32
}

///|
#derive(@json.FromJson)
struct RandomDiagnostics {
  bg_lags : Int32
  bg : FixedArray[Double]
  bg_df_resid : Int32
  reset_power : Int32
  reset : FixedArray[Double]
  reset_df_resid : Int32
  sort_column : Int32
  drop : Int32
  gq : Array[FixedArray[Double]]
  chow : RandomChow
  dw : Double
  dw_bounds : RandomDwBounds?
  jb : FixedArray[Double]
  vif : FixedArray[Double]
  influence : RandomInfluence
  bp : FixedArray[Double]?
  koenker : FixedArray[Double]?
  white : FixedArray[Double]?
}

///|
#derive(@json.FromJson)
struct RandomChow {
  split : Int32
  sort_column : Int32?
  fvalue : Double
  pvalue : Double
  df1 : Int32
  df2 : Int32
}

///|
#derive(@json.FromJson)
struct RandomDwBounds {
  values : FixedArray[Double]
  decision : String
}

///|
#derive(@json.FromJson)
struct RandomInfluence {
  leverage : FixedArray[Double]
  internal : FixedArray[Double]
  external : FixedArray[Double]
  cooks : FixedArray[Double]
  cooks_pvalue : FixedArray[Double]
  dffits : FixedArray[Double]
  dfbetas : FixedArray[Double]
}

///|
fn check_random_scalars(
  values : Array[(String, Double, Double)],
) -> Unit raise Error {
  for (label, got, want) in values {
    check_vec(label, [got], [want])
  }
}

///|
fn check_random_matrix(
  label : String,
  got : @linalg.Mat,
  want : Array[FixedArray[Double]],
) -> Unit raise Error {
  assert_eq(got.rows, want.length(), msg=label)
  for i in 0..<want.length() {
    check_vec("\{label} row \{i}", got.row(i), want[i])
  }
}

///|
fn check_random_fit(
  want : RandomFit,
  params : FixedArray[Double],
  resid : FixedArray[Double],
  df_model : Double,
  df_resid : Double,
  rsquared : Double,
) -> Unit raise Error {
  check_vec("params", params, want.params)
  check_vec("resid", resid, want.resid)
  assert_eq(df_model, want.df_model.to_double())
  assert_eq(df_resid, want.df_resid.to_double())
  check_vec("R²", [rsquared], [want.rsquared])
}

///|
fn RandomCovariance::cov_type(
  self : RandomCovariance,
) -> @regdiag.CovType raise Error {
  match self.kind {
    "NonRobust" => NonRobust
    "HC0" => HC0
    "HC1" => HC1
    "HC2" => HC2
    "HC3" => HC3
    "HAC" => HAC(maxlags=self.lags)
    kind => fail("unexpected covariance type \{kind}")
  }
}

///|
fn check_random_inference(
  label : String,
  want : RandomInference,
  bse : FixedArray[Double],
  tvalues : FixedArray[Double],
  pvalues : FixedArray[Double],
  intervals : (FixedArray[Double], FixedArray[Double]),
) -> Unit raise Error {
  check_vec("\{label} bse", bse, want.bse)
  check_vec("\{label} tvalues", tvalues, want.tvalues)
  check_vec("\{label} pvalues", pvalues, want.pvalues)
  check_vec("\{label} ci_low", intervals.0, want.ci_low)
  check_vec("\{label} ci_high", intervals.1, want.ci_high)
}

///|
fn check_random_ols(case : RandomOls) -> Unit raise Error {
  let data = case.linear
  let settings = data.settings
  let x = @linalg.Mat::from_rows(data.x)
  let names = Array::makei(x.cols, j => "x\{j}")
  let m = @regdiag.Ols::fit(data.y, x, names)
  assert_eq(
    (m.nobs, m.k, m.has_intercept),
    (settings.n, settings.k, settings.intercept),
  )
  check_random_fit(
    data.fit,
    m.params,
    m.resid,
    m.df_model(),
    m.df_resid(),
    m.rsquared(),
  )
  check_vec("fitted", m.fitted, data.fitted)
  check_vec("leverage", m.leverage, data.leverage)
  check_random_scalars([
    ("adjusted R²", m.rsquared_adj(), data.rsquared_adj),
    ("SSR", m.ssr, case.ssr),
    ("ESS", m.ess(), case.ess),
    ("scale", m.scale(), case.scale),
    ("log likelihood", m.llf(), case.llf),
    ("AIC", m.aic(), case.aic),
    ("BIC", m.bic(), case.bic),
    ("condition number", m.condition_number(), case.condition_number),
  ])
  for want in data.covariances {
    let cov = want.cov_type()
    assert_eq(cov.uses_t(), want.use_t)
    check_random_matrix(
      "\{want.kind} covariance",
      m.cov_params(cov),
      want.matrix,
    )
    check_random_inference(
      want.kind,
      want.inference,
      m.bse(cov),
      m.tvalues(cov),
      m.pvalues(cov),
      m.conf_int(cov, alpha=settings.alpha),
    )
    check_random_scalars([
      ("\{want.kind} F", m.fvalue(cov), want.fvalue),
      ("\{want.kind} F p-value", m.f_pvalue(cov), want.f_pvalue),
    ])
    guard want.wald is Some(wald) else { fail("missing Wald F reference") }
    let (f, p) = m.wald_f(case.wald_indices, cov)
    check_random_scalars([
      ("\{want.kind} Wald F", f, wald[0]),
      ("\{want.kind} Wald F p-value", p, wald[1]),
    ])
  }
  check_random_diagnostics(m, case.diagnostics, settings.alpha)
}

///|
fn check_random_wls(case : RandomWls) -> Unit raise Error {
  let data = case.linear
  let settings = data.settings
  let x = @linalg.Mat::from_rows(data.x)
  let names = Array::makei(x.cols, j => "x\{j}")
  let m = @regdiag.Wls::fit(data.y, x, case.weights, names)
  assert_eq(
    (m.nobs, m.k, m.has_intercept),
    (settings.n, settings.k, settings.intercept),
  )
  check_random_fit(
    data.fit,
    m.params,
    m.resid,
    m.df_model(),
    m.df_resid(),
    m.rsquared(),
  )
  check_vec("fitted", m.fitted, data.fitted)
  check_vec("weighted leverage", m.leverage, data.leverage)
  check_vec("adjusted R²", [m.rsquared_adj()], [data.rsquared_adj])
  for want in data.covariances {
    let cov = want.cov_type()
    assert_eq(cov.uses_t(), want.use_t)
    check_random_matrix(
      "\{want.kind} covariance",
      m.cov_params(cov),
      want.matrix,
    )
    check_random_inference(
      want.kind,
      want.inference,
      m.bse(cov),
      m.tvalues(cov),
      m.pvalues(cov),
      m.conf_int(cov, alpha=settings.alpha),
    )
    check_random_scalars([
      ("\{want.kind} F", m.fvalue(cov), want.fvalue),
      ("\{want.kind} F p-value", m.f_pvalue(cov), want.f_pvalue),
    ])
  }
}

///|
fn check_random_iv(case : RandomIv) -> Unit raise Error {
  let settings = case.settings
  let x = @linalg.Mat::from_rows(case.x)
  let z = @linalg.Mat::from_rows(case.z)
  let names = Array::makei(x.cols, j => "x\{j}")
  let m = @regdiag.Iv2sls::fit(
    case.y,
    x,
    z,
    names,
    endog=case.endog,
    excluded=case.excluded,
  )
  assert_eq(
    (m.nobs, m.k, m.has_intercept),
    (settings.n, settings.k, settings.intercept),
  )
  check_random_fit(
    case.fit,
    m.params,
    m.resid,
    m.df_model(),
    m.df_resid(),
    m.rsquared(),
  )
  check_random_matrix(
    "2SLS normalized covariance",
    m.normalized_cov,
    case.normalized_cov,
  )
  check_random_inference(
    "2SLS",
    case.inference,
    m.bse(),
    m.tvalues(),
    m.pvalues(),
    m.conf_int(alpha=settings.alpha),
  )
  check_random_scalars([
    ("SSR", m.ssr, case.ssr),
    ("scale", m.scale(), case.scale),
  ])
  assert_eq(m.first_stage.length(), case.stages.length())
  for i, want in case.stages {
    let stage = m.first_stage[i]
    assert_eq(stage.variable, names[case.endog[i]])
    assert_eq(stage.df_num, want.df_num.to_double())
    assert_eq(stage.df_den, want.df_resid.to_double())
    check_random_scalars([
      ("first stage \{i} R²", stage.rsquared, want.rsquared),
      ("first stage \{i} F", stage.fvalue, want.fvalue),
      ("first stage \{i} F p-value", stage.f_pvalue, want.f_pvalue),
    ])
  }
}

///|
fn check_random_lm(
  label : String,
  model : @regdiag.LmTest,
  values : FixedArray[Double],
  df : Double,
  df_resid : Double,
) -> Unit raise Error {
  check_vec(
    label,
    [model.lm, model.lm_pvalue, model.fvalue, model.f_pvalue],
    values,
  )
  assert_eq(model.lm_df, df, msg=label)
  assert_eq(model.f_df, (df, df_resid), msg=label)
}

///|
fn check_random_heteroskedasticity(
  m : @regdiag.Ols,
  want : RandomDiagnostics,
) -> Unit raise Error {
  if m.has_intercept {
    guard want.bp is Some(bp) &&
      want.koenker is Some(koenker) &&
      want.white is Some(white) else {
      fail("missing heteroskedasticity reference")
    }
    check_random_lm(
      "Breusch-Pagan",
      m.breusch_pagan(robust=false),
      bp,
      m.df_model(),
      m.df_resid(),
    )
    check_random_lm(
      "Koenker",
      m.breusch_pagan(),
      koenker,
      m.df_model(),
      m.df_resid(),
    )
    let products = m.k * (m.k + 1) / 2
    check_random_lm(
      "White",
      m.white(),
      white,
      (products - 1).to_double(),
      (m.nobs - products).to_double(),
    )
  }
  let alternatives : Array[@regdiag.Alternative] = [
    Increasing,
    Decreasing,
    TwoSided,
  ]
  assert_eq(want.gq.length(), alternatives.length())
  for i, alternative in alternatives {
    let split = want.chow.split
    let gq = m.goldfeld_quandt(
      sort_by=want.sort_column,
      split~,
      drop=want.drop,
      alternative~,
    )
    check_vec("Goldfeld-Quandt \{i}", [gq.fvalue, gq.pvalue], want.gq[i])
    assert_eq(gq.alternative, alternative)
    assert_eq(gq.split, split)
    assert_eq(gq.df1, (split - m.k).to_double())
    assert_eq(gq.df2, (m.nobs - split - want.drop - m.k).to_double())
  }
}

///|
fn check_random_influence(
  inf : @regdiag.Influence,
  want : RandomInfluence,
) -> Unit raise Error {
  check_vec("influence leverage", inf.leverage, want.leverage)
  check_vec(
    "internally studentized residuals",
    inf.student_internal,
    want.internal,
  )
  check_vec(
    "externally studentized residuals",
    inf.student_external,
    want.external,
  )
  check_vec("Cook's distance", inf.cooks_d, want.cooks)
  check_vec("Cook's p-value", inf.cooks_pvalue, want.cooks_pvalue)
  check_vec("DFFITS", inf.dffits, want.dffits)
  check_dfbetas(inf.dfbetas, want.dfbetas)
}

///|
fn check_random_diagnostics(
  m : @regdiag.Ols,
  want : RandomDiagnostics,
  alpha : Double,
) -> Unit raise Error {
  check_random_heteroskedasticity(m, want)
  check_random_lm(
    "Breusch-Godfrey",
    m.breusch_godfrey(nlags=want.bg_lags),
    want.bg,
    want.bg_lags.to_double(),
    want.bg_df_resid.to_double(),
  )
  let reset_df = (want.reset_power - 1).to_double()
  check_reset(
    m.ramsey_reset(power=want.reset_power),
    want.reset,
    f_df=(reset_df, want.reset_df_resid.to_double()),
    chi2_df=reset_df,
  )
  let chow = m.chow(split=want.chow.split, sort_by?=want.chow.sort_column)
  check_random_scalars([
    ("Chow F", chow.fvalue, want.chow.fvalue),
    ("Chow p-value", chow.pvalue, want.chow.pvalue),
  ])
  assert_eq(
    (chow.split, chow.df1, chow.df2),
    (want.chow.split, want.chow.df1.to_double(), want.chow.df2.to_double()),
  )
  check_vec("Durbin-Watson", [m.durbin_watson()], [want.dw])
  if want.dw_bounds is Some(bounds) {
    let dw = m.durbin_watson_test(alpha~)
    check_vec(
      "Durbin-Watson bounds",
      [dw.lower, dw.upper],
      bounds.values,
      tol=1.0e-8,
    )
    assert_eq(dw.decision, bounds.decision)
    assert_eq(dw.alpha, alpha)
  }
  let jb = m.jarque_bera()
  check_vec(
    "Jarque-Bera",
    [jb.statistic, jb.pvalue, jb.skew, jb.kurtosis],
    want.jb,
  )
  check_vec("VIF", m.vif(), want.vif)
  check_random_influence(m.influence(), want.influence)
}
