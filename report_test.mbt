///|
test "fixed-decimal formatting" {
  inspect(@regdiag.fmt_fixed(3.14159, 2), content="3.14")
  inspect(@regdiag.fmt_fixed(-0.0004, 3), content="0.000")
  inspect(@regdiag.fmt_fixed(-2.5, 0), content="-3")
  inspect(@regdiag.fmt_fixed(1.0e-20, 4), content="0.0000")
  inspect(@regdiag.fmt_fixed(123456.789, 1), content="123456.8")
  inspect(@regdiag.fmt_fixed(0.05, 4), content="0.0500")
  inspect(@regdiag.fmt_fixed(@double.not_a_number, 2), content="NaN")
}

///|
test "text report of the n = 20 data set" {
  let (m, cc) = @regdiag.Ols::from_frame(data_small20(), "y", ["x1", "x2"])
  inspect(
    m.summary(y_name="y", missing_note=cc.summary()),
    content=(
      #|Dependent Variable: y
      #|Method: Least Squares
      #|Included observations: 20
      #|Missing values: no rows dropped (20 complete)
      #|Coefficient covariance: nonrobust
      #|Confidence level: 95%
      #|
      #|Variable           Coefficient    Std. Error   t-Statistic     Prob.      CI Lower      CI Upper
      #|const                 1.089010      0.106494     10.226001    0.0000      0.864327      1.313693
      #|x1                    2.098329      0.097363     21.551507    0.0000      1.892910      2.303748
      #|x2                   -0.972178      0.121891     -7.975813    0.0000     -1.229345     -0.715011
      #|
      #|R-squared                   0.966903    Mean dependent var            1.303525
      #|Adjusted R-squared          0.963010    S.D. dependent var            2.385716
      #|S.E. of regression          0.458841    AIC                            28.3451
      #|Sum squared resid             3.5791    BIC                            31.3323
      #|Log likelihood              -11.1726    Durbin-Watson stat            2.354425
      #|F-statistic                 248.3243    Prob(F-statistic)             0.000000
      #|Condition number                1.46                                          
      #|
      #|Diagnostics
      #|  Breusch-Pagan (Koenker)     LM = 6.641, df = 2, p = 0.0361
      #|  White                       LM = 8.868, df = 5, p = 0.1144
      #|  Durbin-Watson               d = 2.3544, 5% bounds 1.100 / 1.537
      #|  Breusch-Godfrey (4 lags)    LM = 4.802, p = 0.3083
      #|  Ramsey RESET                F(2, 15) = 1.950, p = 0.1767
      #|  Jarque-Bera                 JB = 0.459, skew = -0.258, kurtosis = 2.467, p = 0.7949
      #|  Largest VIF                 1.01 (x1)
      #|  Cook's distance > 4/n       3 observations: 3, 4, 17
      #|
      #|Conclusions
      #|  - Breusch-Pagan (Koenker) (p = 0.0361): heteroskedasticity: use robust standard errors (--robust hc3)
      #|  - Ramsey RESET (p = 0.1767): fail to reject the specified functional form at the 5% level
      #|  - Cook's distance > 4/n: influential observations: check them for errors and compare the estimates without them
      #|
    ),
  )
}

///|
test "robust report names the covariance and adapts the advice" {
  let (m, _) = @regdiag.Ols::from_frame(data_wage1000(), "wage", [
    "educ", "exper", "expersq",
  ])
  let text = m.summary(cov=HC3, y_name="wage")
  assert_true(text.contains("z-Statistic"))
  assert_true(text.contains("robust HC3 standard errors are already in use"))
  let flagged = m.diagnose(cov=HC3).filter(f => f.flagged).map(f => f.name)
  debug_inspect(
    flagged,
    content=(
      #|[
      #|  "Breusch-Pagan (Koenker)",
      #|  "Ramsey RESET",
      #|  "Jarque-Bera",
      #|  "Largest VIF",
      #|  "Cook's distance > 4/n",
      #|]
    ),
  )
}

///|
test "JSON report round-trips through the parser" {
  let (m, _) = @regdiag.Ols::from_frame(data_single30(), "y", ["x"])
  let text = m.to_json(cov=HC1).stringify()
  assert_true(
    text.contains(
      "fail to reject the specified functional form at the 5% level",
    ),
  )
  let back = @json.parse(text)
  match back {
    Object(obj) => {
      debug_inspect(
        obj.get("covariance"),
        content=(
          #|Some(String("HC1"))
        ),
      )
      match obj.get("coefficients") {
        Some(Array(cs)) => inspect(cs.length(), content="2")
        _ => fail("no coefficients")
      }
    }
    _ => fail("not an object")
  }
}

///|
test "RESET appears with its verdict in text and JSON reports" {
  let m = fit_frame(data_ar1_100(), "y", ["x"], true)
  let reset = m.ramsey_reset()
  let summary = m.summary(cov=HC3)
  let verdict = "reject the specified functional form at the 5% level"
  assert_true(summary.contains("Ramsey RESET                F(2, 96) = 7.782"))
  assert_true(summary.contains("- Ramsey RESET (p = 0.0007): " + verdict))
  guard m.to_json(cov=HC3) is Object(report) else { fail("not a JSON object") }
  guard report.get("diagnostics") is Some(Array(diagnostics)) else {
    fail("no JSON diagnostics")
  }
  for diagnostic in diagnostics {
    if diagnostic is Object(item) &&
      item.get("test") == Some(Json::string("Ramsey RESET")) {
      assert_eq(item.get("statistic"), Some(Json::string("F(2, 96) = 7.782")))
      assert_eq(item.get("pvalue"), Some(Json::number(reset.f_pvalue)))
      assert_eq(item.get("flagged"), Some(Json::boolean(true)))
      guard item.get("advice") is Some(String(advice)) else {
        fail("no RESET advice")
      }
      assert_true(advice.has_prefix(verdict))
      return
    }
  }
  fail("no RESET diagnostic")
}

///|
fn check_report_gq(
  m : @regdiag.Ols,
  column : Int32,
  variable : String,
  want : FixedArray[Double],
  df~ : (Double, Double),
) -> Unit raise Error {
  guard m.to_json(gq_sort=column) is Object(report) &&
    report.get("gq") is Some(Object(gq)) &&
    gq.get("fvalue") is Some(Number(fvalue, ..)) &&
    gq.get("pvalue") is Some(Number(pvalue, ..)) else {
    fail("missing Goldfeld-Quandt result")
  }
  assert_eq(gq.get("sort_by"), Some(Json::string(variable)))
  assert_eq(gq.get("df1"), Some(Json::number(df.0)))
  assert_eq(gq.get("df2"), Some(Json::number(df.1)))
  check_vec("GQ F", [fvalue], [want[0]])
  check_vec("GQ p-value", [pvalue], [want[1]])
}

///|
fn check_report_bg(
  m : @regdiag.Ols,
  lags : Int32,
  want : FixedArray[Double],
) -> Unit raise Error {
  let findings = m.diagnose(bg_lags=lags)
  guard findings.search_by(f => f.name == "Breusch-Godfrey (\{lags} lags)")
    is Some(j) else {
    fail("missing Breusch-Godfrey diagnostic")
  }
  let bg = m.breusch_godfrey(nlags=lags)
  check_vec("BG LM", [bg.lm], [want[0]])
  check_vec("BG report p-value", [findings[j].pvalue], [want[1]])
  check_vec("BG F", [bg.fvalue], [want[2]])
  check_vec("BG F p-value", [bg.f_pvalue], [want[3]])
  assert_eq(
    findings[j].statistic,
    "LM = \{@regdiag.fmt_fixed(want[0], 3)}, lags = \{lags}",
  )
}

///|
test "Goldfeld-Quandt is opt-in and flags increasing residual variance" {
  let m = fit_frame(
    data_example_wage(),
    "wage",
    ["educ", "exper", "expersq"],
    true,
  )
  let name = "Goldfeld-Quandt (sorted by educ)"
  assert_false(m.diagnose().any(f => f.name.has_prefix("Goldfeld-Quandt")))
  guard m.to_json() is Object(default_report) else {
    fail("expected JSON object")
  }
  assert_eq(default_report.get("gq"), None)
  assert_eq(default_report.get("bg_lags"), None)
  let findings = m.diagnose(gq_sort=1)
  guard findings.search_by(f => f.name == name) is Some(j) else {
    fail("missing Goldfeld-Quandt diagnostic")
  }
  assert_true(findings[j].flagged)
  assert_true(
    findings[j].advice.contains("residual variance increases with educ"),
  )
  assert_true(findings[j].advice.contains("WLS"))
  let text = m.summary(gq_sort=1)
  assert_true(text.contains("  " + name + " F(258, 257) = 4.042"))
  assert_true(
    text.contains(
      "- " + name + " (p = 0.0000): residual variance increases with educ",
    ),
  )
}

///|
test "report alpha controls p-value findings and preserves rule-of-thumb cutoffs" {
  let m = fit_frame(data_small20(), "y", ["x1", "x2"], true)
  let baseline = m.diagnose(gq_sort=1, bg_lags=2)
  for alpha in [0.01, 0.2, 0.95] {
    let findings = m.diagnose(gq_sort=1, bg_lags=2, alpha~)
    guard m.to_json(gq_sort=1, bg_lags=2, alpha~) is Object(report) &&
      report.get("diagnostics") is Some(Array(rows)) else {
      fail("missing diagnostics")
    }
    assert_eq(findings.length(), rows.length())
    for i in 0..<rows.length() {
      let f = findings[i]
      guard rows[i] is Object(row) else { fail("missing diagnostic row") }
      assert_eq(row.get("test"), Some(Json::string(f.name)))
      assert_eq(row.get("flagged"), Some(Json::boolean(f.flagged)))
      if !f.pvalue.is_nan() {
        assert_eq(f.pvalue, baseline[i].pvalue)
        assert_eq(f.flagged, f.pvalue < alpha, msg=f.name)
      } else if f.name != "Durbin-Watson" {
        assert_eq(f.flagged, baseline[i].flagged, msg=f.name)
      }
    }
  }
}

///|
let invalid_alphas : Array[Double] = [
  -@double.infinity,
  -0.05,
  0.0,
  1.0,
  1.05,
  @double.infinity,
  @double.not_a_number,
]

///|
fn expect_invalid_alpha(f : () -> Unit raise @regdiag.RegError) -> Unit raise {
  let error = try {
    f()
    None
  } catch {
    e => Some(e)
  }
  assert_eq(error, Some(@regdiag.Shape("alpha must be in (0, 1)")))
}

///|
test "OLS rejects invalid alpha whether or not DW bounds apply" {
  for intercept in [true, false] {
    let (m, _) = @regdiag.Ols::from_frame(
      data_single30(),
      "y",
      ["x"],
      intercept~,
    )
    assert_eq(m.diagnose().any(f => f.name == "Durbin-Watson"), intercept)
    for alpha in invalid_alphas {
      expect_invalid_alpha(() => ignore(m.conf_int(HC3, alpha~)))
      expect_invalid_alpha(() => ignore(m.diagnose(alpha~)))
      expect_invalid_alpha(() => ignore(m.summary(alpha~)))
      expect_invalid_alpha(() => ignore(m.to_json(alpha~)))
      expect_invalid_alpha(() => ignore(m.durbin_watson_test(alpha~)))
    }
  }
}

///|
test "WLS rejects invalid alpha in inference and reports" {
  let (m, _) = @regdiag.Wls::from_frame(
    data_wls_small20(),
    "y",
    ["x1", "x2"],
    "w",
  )
  for alpha in invalid_alphas {
    expect_invalid_alpha(() => ignore(m.conf_int(HC3, alpha~)))
    expect_invalid_alpha(() => ignore(m.summary(cov=HC3, alpha~)))
    expect_invalid_alpha(() => ignore(m.to_json(cov=HC3, alpha~)))
  }
}

///|
test "2SLS rejects invalid alpha in inference and reports" {
  let (m, _) = @regdiag.Iv2sls::from_frame(
    iv_frame(),
    "y",
    exog=["w"],
    endog=["x"],
    instruments=["z1", "z2"],
  )
  for alpha in invalid_alphas {
    expect_invalid_alpha(() => ignore(m.conf_int(alpha~)))
    expect_invalid_alpha(() => ignore(m.summary(alpha~)))
    expect_invalid_alpha(() => ignore(m.to_json(alpha~)))
  }
}

///|
test "report uses the requested level when no diagnostic is flagged" {
  let df = @data.parse_csv("y\n1\n2\n3\n4")
  let (m, _) = @regdiag.Ols::from_frame(df, "y", [])
  let text = m.summary(alpha=0.025)
  assert_true(text.contains("Confidence level: 97.5%"))
  assert_true(text.contains("No diagnostic flags a problem at the 2.5% level."))
}

///|
fn cooks_report_fixture(
  outliers : Int32,
  missing~ : Bool = false,
) -> (@regdiag.Ols, Array[Int32]) raise {
  let values = ["y"]
  for i in 0..<48 {
    if missing && (i == 0 || i == 5) {
      values.push("NA")
    }
    if outliers == 0 {
      values.push(if i % 2 == 0 { "1" } else { "-1" })
    } else if i % 3 == 0 && i / 3 < outliers {
      values.push(if i % 2 == 0 { "10" } else { "-10" })
    } else {
      values.push("0")
    }
  }
  let df = @data.parse_csv(values.join("\n"))
  let (m, cc) = @regdiag.Ols::from_frame(df, "y", [])
  (m, cc.kept)
}

///|
fn check_cooks_report(
  m : @regdiag.Ols,
  count : Int32,
  statistic : String,
  rows? : Array[Int32],
) -> Unit raise {
  let cutoff = 4.0 / m.nobs.to_double()
  let mut expected_count = 0
  for distance in m.influence().cooks_d {
    if distance > cutoff {
      expected_count = expected_count + 1
    }
  }
  assert_eq(expected_count, count)
  let name = "Cook's distance > 4/n"
  let findings = m.diagnose(rows?)
  guard findings.search_by(f => f.name == name) is Some(i) else {
    fail("missing Cook's distance finding")
  }
  assert_eq(findings[i].statistic, statistic)
  assert_eq(findings[i].flagged, count > 0)
  assert_true(findings[i].pvalue.is_nan())
  assert_true(m.summary(rows?).contains("  \{name}       \{statistic}\n"))
}

///|
test "Cook's report lists no rows when none exceed the cutoff" {
  let (m, _) = cooks_report_fixture(0)
  check_cooks_report(m, 0, "0 observations")
}

///|
test "Cook's report lists exactly eight rows without an ellipsis" {
  let (m, _) = cooks_report_fixture(8)
  check_cooks_report(m, 8, "8 observations: 1, 4, 7, 10, 13, 16, 19, 22")
}

///|
test "Cook's report truncates the list and uses original rows after dropping missing values" {
  let (m, kept) = cooks_report_fixture(10, missing=true)
  check_cooks_report(m, 10, "10 observations: 1, 4, 7, 10, 13, 16, 19, 22, ...")
  check_cooks_report(
    m,
    10,
    "10 observations: 2, 5, 9, 12, 15, 18, 21, 24, ...",
    rows=kept,
  )
}

///|
let small_diagnostic_csv : String =
  #|y,x1,x2,x3
  #|1,1,0,0
  #|2,0,1,0
  #|4,0,0,1
  #|7,1,1,0
  #|3,1,0,1

///|
test "White reports insufficient degrees of freedom without stopping the OLS report" {
  let df = @data.parse_csv(small_diagnostic_csv + "\n8,0,1,1\n6,2,3,4")
  let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x1", "x2", "x3"])
  let error = try {
    ignore(m.white())
    None
  } catch {
    e => Some(e)
  }
  assert_eq(error, Some(@regdiag.TooFewObservations(nobs=7, k=10)))
  let reason = "unavailable (only 7 observations for 10 coefficients)"
  let report = m.summary()
  assert_true(report.contains("Breusch-Pagan (Koenker)     LM = "))
  assert_true(report.contains("  White                       " + reason + "\n"))
  assert_true(report.contains("Jarque-Bera                 JB = "))
  guard m.to_json() is Object(json) &&
    json.get("diagnostics") is Some(Array(diagnostics)) else {
    fail("missing OLS diagnostics")
  }
  guard diagnostics[1] is Object(white) else {
    fail("missing White diagnostic after Breusch-Pagan")
  }
  assert_eq(white.get("test"), Some(Json::string("White")))
  assert_eq(white.get("statistic"), Some(Json::string(reason)))
  assert_eq(white.get("pvalue"), Some(Json::null()))
  assert_eq(white.get("flagged"), Some(Json::boolean(false)))
  assert_eq(white.get("advice"), Some(Json::string("")))
  assert_true(
    diagnostics.any(item => {
      item is Object(row) &&
      row.get("test") == Some(Json::string("Jarque-Bera"))
    }),
  )
}

///|
test "report retains an unavailable finding for explicitly requested Breusch-Godfrey" {
  let df = @data.parse_csv(small_diagnostic_csv)
  let (m, _) = @regdiag.Ols::from_frame(
    df,
    "y",
    ["x1", "x2", "x3"],
    intercept=false,
  )
  let findings = m.diagnose(bg_lags=1)
  guard findings.search_by(f => f.name == "Breusch-Godfrey (1 lags)") is Some(i) else {
    fail("missing explicitly requested Breusch-Godfrey diagnostic")
  }
  let bg = findings[i]
  assert_eq(
    bg.statistic,
    "unavailable (nlags must be at most 0 for this model)",
  )
  assert_true(bg.pvalue.is_nan())
  assert_false(bg.flagged)
  assert_eq(bg.advice, "")
}

///|
test "fmt_fixed and summary handle infinities, extreme alpha, and wide names" {
  inspect(@regdiag.fmt_fixed(@double.infinity, 2), content="Inf")
  inspect(@regdiag.fmt_fixed(@double.neg_infinity, 2), content="-Inf")
  assert_eq(@regdiag.fmt_fixed(1.0e16, 2), 1.0e16.to_string())
  inspect(@regdiag.fmt_fixed(2.5, 0), content="3")
  inspect(@regdiag.fmt_fixed(-1.25, 2), content="-1.25")

  let df_const = @data.parse_csv("y\n1\n2\n3\n4")
  let (m_const, _) = @regdiag.Ols::from_frame(df_const, "y", [])
  let extreme_text = m_const.summary(alpha=1.0e-11)
  let pct_alpha = (100.0 * 1.0e-11).to_string()
  assert_false(pct_alpha == "0")
  assert_true(extreme_text.contains("Confidence level: 99.999999999%\n"))
  assert_true(
    extreme_text.contains(
      "  No diagnostic flags a problem at the \{pct_alpha}% level.\n",
    ),
  )

  let df_wide = @data.parse_csv(
    "y,very_long_predictor_name\n1,1\n3,2\n4,3\n8,4\n9,5\n12,6\n",
  )
  let (m_wide, _) = @regdiag.Ols::from_frame(df_wide, "y", [
    "very_long_predictor_name",
  ])
  assert_true(
    m_wide
    .summary()
    .contains(
      "\nvery_long_predictor_name      2.200000      0.174574     12.602083",
    ),
  )
}

///|
test "intercept-only OLS to_json encodes undefined F statistics as null and valid JSON" {
  let df = @data.parse_csv("y\n1\n2\n3\n4")
  let (m, _) = @regdiag.Ols::from_frame(df, "y", [])
  for cov in [@regdiag.CovType::NonRobust, @regdiag.CovType::HC3] {
    let encoded = m.to_json(cov~).stringify()
    guard @json.parse(encoded) is Object(parsed) else {
      fail("expected JSON object")
    }
    assert_eq(parsed.get("dependent"), Some(Json::string("y")))
    assert_eq(parsed.get("fvalue"), Some(Json::null()))
    assert_eq(parsed.get("f_pvalue"), Some(Json::null()))
    guard parsed.get("nobs") is Some(Number(4.0, ..)) else {
      fail("expected nobs = 4")
    }
  }
}

///|
test "report handles unavailable Goldfeld-Quandt, robust GQ advice, and omitted default BG" {
  let df = @data.parse_csv(
    "y,x\n1,1\n2,1\n3,1\n4,1\n5,1\n6,2\n7,3\n8,4\n9,5\n10,6\n",
  )
  let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
  let bad_col = m.diagnose(gq_sort=99)
  guard bad_col.search_by(f => f.name == "Goldfeld-Quandt (sorted by column 99)")
    is Some(i_bad) else {
    fail("missing out-of-range GQ unavailable finding")
  }
  assert_true(bad_col[i_bad].statistic.has_prefix("unavailable ("))
  assert_true(bad_col[i_bad].pvalue.is_nan())
  guard m.to_json(gq_sort=99) is Object(json_bad) else {
    fail("expected JSON object")
  }
  assert_eq(json_bad.get("gq"), Some(Json::null()))

  let col_sub = m.diagnose(gq_sort=1)
  guard col_sub.search_by(f => f.name == "Goldfeld-Quandt (sorted by x)")
    is Some(i_col) else {
    fail("missing collinear GQ unavailable finding")
  }
  assert_eq(
    col_sub[i_col].statistic,
    "unavailable (x is collinear in the test regression)",
  )

  let wage = fit_frame(
    data_example_wage(),
    "wage",
    ["educ", "exper", "expersq"],
    true,
  )
  let robust_gq = wage.diagnose(cov=HC3, gq_sort=1)
  guard robust_gq.search_by(f => f.name == "Goldfeld-Quandt (sorted by educ)")
    is Some(i_rob) else {
    fail("missing robust GQ finding")
  }
  assert_true(
    robust_gq[i_rob].advice.contains("already uses robust HC3 standard errors"),
  )

  let small_no_const = fit_frame(
    @data.parse_csv(small_diagnostic_csv),
    "y",
    ["x1", "x2", "x3"],
    false,
  )
  let findings_no_const = small_no_const.diagnose()
  assert_false(findings_no_const.any(f => f.name.has_prefix("Breusch-Godfrey")))
  assert_true(findings_no_const.any(f => f.name == "Largest VIF"))
}

///|
test "2SLS text summary flags weak first-stage instruments" {
  let (iv, _) = @regdiag.Iv2sls::from_frame(
    data_iv_weak200(),
    "y",
    exog=["w"],
    endog=["x"],
    instruments=["z1", "z2"],
  )
  let text = iv.summary()
  assert_true(text.contains("weak instruments for x (F < 10)"))
}

///|
test "small and large magnitudes use scientific notation" {
  let x : FixedArray[Double] = [
    100000.0, 250000.0, 400000.0, 550000.0, 700000.0, 900000.0,
  ]
  let y : FixedArray[Double] = [
    3.1e-4, 7.4e-4, 1.21e-3, 1.66e-3, 2.09e-3, 2.71e-3,
  ]
  let small = @data.DataFrame::from_columns(["y", "x"], [y, x])
  let text = fit_frame(small, "y", ["x"], true).summary()
  assert_true(text.contains("x                 3.000769E-09"))
  assert_false(text.contains("  0.000000      0.000000"))
  let large = @data.DataFrame::from_columns(["y", "x"], [
    y.map(v => v * 1.0e13),
    x,
  ])
  let text = fit_frame(large, "y", ["x"], true).summary()
  assert_true(text.contains("1.453333E+10"))
  // Columns stay aligned: every table row has the width of its header.
  let lines = text.split("\n").map(line => line.to_owned()).collect()
  guard lines.search_by(line => line.has_prefix("Variable")) is Some(header) else {
    fail("missing coefficient table")
  }
  for line in [lines[header + 1], lines[header + 2]] {
    assert_eq(line.length(), lines[header].length())
  }
}

///|
test "autocorrelation advice depends on the covariance in use" {
  let m = fit_frame(data_ar1_100(), "y", ["x"], true)
  let advice = (cov : @regdiag.CovType, prefix : String) => {
    let findings = m.diagnose(cov~)
    guard findings.search_by(f => f.name.has_prefix(prefix)) is Some(j) else {
      fail("missing \{prefix}")
    }
    assert_true(findings[j].flagged)
    findings[j].advice
  }
  for test_name in ["Durbin-Watson", "Breusch-Godfrey"] {
    for cov in [@regdiag.NonRobust, HC3, HAC(maxlags=0)] {
      assert_true(advice(cov, test_name).contains("(--robust hac)"))
    }
    assert_true(
      advice(HAC(maxlags=4), test_name).has_suffix(
        "HAC (Newey-West, 4 lags) standard errors are already in use",
      ),
    )
  }
}

///|
test "errors print their reason" {
  let message = (f : () -> Unit raise) => {
    try {
      f()
      "no error"
    } catch {
      e => "\{e}"
    }
  }
  let df = @data.parse_csv("y,x,w\n1,2,1\n2,4,1\n3,6,-1\n")
  let longer = @data.parse_csv("y,x\n1,2\n2,4\n3,6\n5,7\n")
  inspect(
    message(() => ignore(@regdiag.Ols::from_frame(longer, "y", ["x", "x"]))),
    content="x is an exact linear combination of the other regressors (perfect collinearity); drop it",
  )
  inspect(
    message(() => ignore(@regdiag.Ols::from_frame(df, "y", ["x", "w"]))),
    content="only 3 observations for 3 coefficients",
  )
  inspect(
    message(() => ignore(@regdiag.Ols::from_frame(df, "y", ["z"]))),
    content="no column named z",
  )
  inspect(
    message(() => ignore(@regdiag.Wls::from_frame(df, "y", ["x"], "w"))),
    content="weight 3 must be finite and strictly positive",
  )
  inspect(
    message(() => ignore(@regdiag.dw_critical_bounds(3, 1))),
    content="need k' >= 1 and at least 3 residual degrees of freedom",
  )
  inspect(
    message(() => ignore(@linalg.Mat::from_rows([[1.0], [1.0, 2.0]]))),
    content="row 1 has 2 entries, expected 1",
  )
}
