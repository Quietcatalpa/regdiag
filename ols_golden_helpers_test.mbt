///|
/// Relative tolerance against statsmodels.
let golden_tol : Double = 1.0e-9

///|
/// Elementwise agreement relative to each value, with a floor of 1e-6 of
/// the largest magnitude in the vector (for entries that are nearly zero).
fn check_vec(
  what : String,
  got : FixedArray[Double],
  want : FixedArray[Double],
  tol~ : Double = golden_tol,
  relative_floor~ : Double = 1.0e-6,
) -> Unit raise Error {
  assert_eq(got.length(), want.length(), msg="\{what}: length")
  let mut scale = 0.0
  for w in want {
    scale = scale.max(w.abs())
  }
  for i in 0..<want.length() {
    let denom = want[i].abs().max(relative_floor * scale)
    let ok = if denom == 0.0 {
      got[i] == 0.0
    } else {
      (got[i] - want[i]).abs() <= tol * denom
    }
    assert_true(ok, msg="\{what}[\{i}] = \{got[i]}, statsmodels \{want[i]}")
  }
}

///|
fn fit_frame(
  df : @data.DataFrame,
  y : String,
  xs : Array[String],
  intercept : Bool,
) -> @regdiag.Ols raise {
  @regdiag.Ols::from_frame(df, y, xs, intercept~).0
}

///|
/// nobs and, in order: rsquared, rsquared_adj, llf, aic, bic, ssr, ess,
/// df_model, df_resid, condition_number, scale.
fn check_summary(
  df : @data.DataFrame,
  y : String,
  xs : Array[String],
  intercept : Bool,
  nobs~ : Int32,
  values~ : FixedArray[Double],
) -> Unit raise Error {
  let m = fit_frame(df, y, xs, intercept)
  assert_eq(m.nobs, nobs)
  let got : FixedArray[Double] = [
    m.rsquared(),
    m.rsquared_adj(),
    m.llf(),
    m.aic(),
    m.bic(),
    m.ssr,
    m.ess(),
    m.df_model(),
    m.df_resid(),
    m.condition_number(),
    m.scale(),
  ]
  let labels = [
    "rsquared", "rsquared_adj", "llf", "aic", "bic", "ssr", "ess", "df_model", "df_resid",
    "condition_number", "scale",
  ]
  for i in 0..<values.length() {
    check_vec(labels[i], [got[i]], [values[i]])
  }
}

///|
fn check_coefs(
  df : @data.DataFrame,
  y : String,
  xs : Array[String],
  intercept : Bool,
  cov : @regdiag.CovType,
  params~ : FixedArray[Double],
  bse~ : FixedArray[Double],
  tvalues~ : FixedArray[Double],
  pvalues~ : FixedArray[Double],
  ci_low~ : FixedArray[Double],
  ci_high~ : FixedArray[Double],
  fvalue~ : Double,
  f_pvalue~ : Double,
  relative_floor~ : Double = 1.0e-6,
) -> Unit raise Error {
  let m = fit_frame(df, y, xs, intercept)
  check_vec("params", m.params, params, relative_floor~)
  check_vec("bse", m.bse(cov), bse, relative_floor~)
  check_vec("tvalues", m.tvalues(cov), tvalues, relative_floor~)
  check_vec("pvalues", m.pvalues(cov), pvalues, relative_floor~)
  let (lo, hi) = m.conf_int(cov)
  check_vec("ci_low", lo, ci_low, relative_floor~)
  check_vec("ci_high", hi, ci_high, relative_floor~)
  check_vec("fvalue", [m.fvalue(cov)], [fvalue])
  check_vec("f_pvalue", [m.f_pvalue(cov)], [f_pvalue])
}

///|
fn check_conf_int(
  bounds : (FixedArray[Double], FixedArray[Double]),
  json : Json,
  alpha : Double,
  lower : FixedArray[Double],
  upper : FixedArray[Double],
) -> Unit raise Error {
  guard json is Object(report) &&
    report.get("coefficients") is Some(Array(rows)) else {
    fail("missing coefficient table")
  }
  assert_eq(report.get("alpha"), Some(Json::number(alpha)))
  for
    (key, got, want) in [
      ("ci_low", bounds.0, lower),
      ("ci_high", bounds.1, upper),
    ] {
    assert_eq(got.length(), want.length())
    assert_eq(rows.length(), want.length())
    for j in 0..<want.length() {
      guard rows[j] is Object(row) && row.get(key) is Some(Number(value, ..)) else {
        fail("missing \{key} at coefficient \{j}")
      }
      check_vec("\{key}[\{j}] alpha=\{alpha}", [got[j]], [want[j]])
      check_vec("JSON \{key}[\{j}] alpha=\{alpha}", [value], [want[j]])
    }
  }
}

///|
/// `[lm, lm_pvalue, fvalue, f_pvalue]` against statsmodels.
fn check_lm(t : @regdiag.LmTest, want : FixedArray[Double]) -> Unit raise Error {
  check_vec("lm test", [t.lm, t.lm_pvalue, t.fvalue, t.f_pvalue], want)
}

///|
/// DFBETAS row by row against statsmodels' (n x k) matrix, flattened.
fn check_dfbetas(
  got : Array[FixedArray[Double]],
  want : FixedArray[Double],
) -> Unit raise Error {
  let flat : Array[Double] = []
  for row in got {
    for v in row {
      flat.push(v)
    }
  }
  check_vec("dfbetas", FixedArray::from_array(flat), want)
}
