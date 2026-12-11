///|
fn check_wls_stat(
  label : String,
  got : Double,
  want : Double,
) -> Unit raise Error {
  if want.is_nan() {
    assert_true(got.is_nan(), msg="\{label}: expected NaN, got \{got}")
  } else {
    check_vec(label, [got], [want])
  }
}

///|
fn check_wls_json_stat(
  fields : Map[String, Json],
  label : String,
  want : Double,
) -> Unit raise Error {
  if want.is_nan() {
    assert_eq(fields.get(label), Some(Json::null()))
  } else {
    guard fields.get(label) is Some(Number(got, ..)) else {
      fail("missing WLS statistic \{label}")
    }
    check_wls_stat(label, got, want)
  }
}

///|
fn check_wls_golden(
  m : @regdiag.Wls,
  cov : @regdiag.CovType,
  coefficients : Array[FixedArray[Double]],
  covariance : FixedArray[Double],
  summary : FixedArray[Double],
) -> Unit raise Error {
  let se = m.bse(cov)
  let t = m.tvalues(cov)
  let p = m.pvalues(cov)
  let (lo, hi) = m.conf_int(cov)
  let fields = ["coef", "std_err", "stat", "pvalue", "ci_low", "ci_high"]
  guard m.to_json(cov~) is Object(report) &&
    report.get("coefficients") is Some(Array(reported)) else {
    fail("missing WLS coefficient table")
  }
  assert_eq(reported.length(), coefficients.length())
  for j in 0..<coefficients.length() {
    guard reported[j] is Object(row) else {
      fail("missing WLS coefficient row")
    }
    assert_eq(row.get("name"), Some(Json::string(m.names[j])))
    let got = [m.params[j], se[j], t[j], p[j], lo[j], hi[j]]
    for i in 0..<fields.length() {
      let want = coefficients[j][i]
      check_wls_stat("\{fields[i]}[\{j}]", got[i], want)
      check_wls_json_stat(row, fields[i], want)
    }
  }
  let fit = [m.rsquared(), m.rsquared_adj(), m.fvalue(cov), m.f_pvalue(cov)]
  let labels = ["rsquared", "rsquared_adj", "fvalue", "f_pvalue"]
  for i in 0..<labels.length() {
    check_wls_stat(labels[i], fit[i], summary[i])
    check_wls_json_stat(report, labels[i], summary[i])
  }
  let got_covariance = m.cov_params(cov).data
  assert_eq(got_covariance.length(), covariance.length())
  for i in 0..<covariance.length() {
    check_wls_stat("covariance[\{i}]", got_covariance[i], covariance[i])
  }
}

///|
test "WLS checks the number of weights" {
  let x = @linalg.Mat::from_rows([[1.0], [2.0], [3.0]])
  try {
    ignore(@regdiag.Wls::fit([1.0, 2.0, 4.0], x, [1.0, 1.0], ["x"]))
    fail("accepted the wrong number of weights")
  } catch {
    @regdiag.WeightLength(expected~, actual~) =>
      assert_eq((expected, actual), (3, 2))
    e => raise e
  }
}

///|
test "WLS rejects nonpositive and nonfinite weights" {
  let x = @linalg.Mat::from_rows([[1.0], [2.0], [3.0]])
  for bad in [0.0, -1.0, @double.not_a_number, @double.infinity] {
    try {
      ignore(@regdiag.Wls::fit([1.0, 2.0, 4.0], x, [1.0, bad, 1.0], ["x"]))
      fail("accepted an invalid weight")
    } catch {
      @regdiag.InvalidWeight(row~) => assert_eq(row, 1)
      e => raise e
    }
  }
}

///|
test "WLS preserves the original response scale with constant weights" {
  let (ols, _) = @regdiag.Ols::from_frame(data_small20(), "y", ["x1", "x2"])
  let wls = @regdiag.Wls::fit(
    ols.y,
    ols.x,
    FixedArray::make(ols.nobs, 1.0e300),
    ols.names,
  )
  check_vec("parameters", wls.params, ols.params)
  check_vec("fitted values", wls.fitted, ols.fitted)
  check_vec("residuals", wls.resid, ols.resid)
  check_vec("leverage", wls.leverage, ols.leverage)
  check_vec("HC3 errors", wls.bse(HC3), ols.bse(HC3))
  check_wls_stat("weighted R-squared", wls.rsquared(), ols.rsquared())
}

///|
test "WLS detects constants before applying weights" {
  let x = @linalg.Mat::from_rows([[1.0], [2.0], [1.0], [1.0], [1.0]])
  let m = @regdiag.Wls::fit(
    [3.0, 5.0, 2.0, 6.0, 5.0],
    x,
    [1.0, 1.0e-24, 1.0, 1.0, 1.0],
    ["x"],
  )
  assert_false(m.has_intercept)
  check_wls_stat("uncentered R-squared", m.rsquared(), 64.0 / 74.0)
}

///|
test "WLS text omits undefined overall F statistics" {
  let (constant, _) = @regdiag.Wls::from_frame(data_wls_small20(), "y", [], "w")
  assert_true(constant.fvalue(NonRobust).is_nan())
  assert_false(constant.summary().contains("F-statistic"))

  let (implicit, _) = @regdiag.Wls::from_frame(
    data_wls_implicit(),
    "y",
    ["group_a", "group_b"],
    "w",
    intercept=false,
  )
  assert_true(implicit.fvalue(HC3).is_nan())
  assert_false(implicit.summary(cov=HC3).contains("F-statistic"))
  assert_true(implicit.summary().contains("Prob(F-statistic)"))
  guard constant.to_json() is Object(cj) else { fail("expected JSON object") }
  assert_eq(cj.get("fvalue"), Some(Json::null()))
  assert_eq(cj.get("f_pvalue"), Some(Json::null()))
  guard implicit.to_json(cov=HC3) is Object(ij) else {
    fail("expected JSON object")
  }
  assert_eq(ij.get("fvalue"), Some(Json::null()))
  assert_eq(ij.get("f_pvalue"), Some(Json::null()))
}

///|
test "WLS checks response shape, propagates fit errors, and maps invalid weight rows" {
  let x = @linalg.Mat::from_rows([[1.0], [2.0], [3.0]])
  let shape_err = try {
    ignore(@regdiag.Wls::fit([1.0, 2.0], x, [1.0, 1.0, 1.0], ["x"]))
    "ok"
  } catch {
    @regdiag.Shape(msg) => msg
    _ => "other"
  }
  assert_eq(shape_err, "y has 2 values but X has 3 rows")

  let df = @data.parse_csv("y,x,w\n1,1,1\nNA,2,1\n3,3,0\n4,4,2\n")
  let weight_err = try {
    ignore(@regdiag.Wls::from_frame(df, "y", ["x"], "w"))
    None
  } catch {
    @regdiag.InvalidWeight(row~) => Some(row)
    _ => None
  }
  assert_eq(weight_err, Some(2))

  let col_df = @data.parse_csv(
    "y,x1,x2,w\n1,1,2,1\n2,2,4,2\n3,3,6,1\n4,4,8,2\n",
  )
  let col_err = try {
    ignore(@regdiag.Wls::from_frame(col_df, "y", ["x1", "x2"], "w"))
    "ok"
  } catch {
    @regdiag.Collinear(name) => name
    _ => "other"
  }
  assert_eq(col_err, "x2")
}
