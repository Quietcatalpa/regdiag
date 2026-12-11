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
      #|
      #|Variable           Coefficient    Std. Error   t-Statistic     Prob.
      #|const                 1.089010      0.106494     10.226001    0.0000
      #|x1                    2.098329      0.097363     21.551507    0.0000
      #|x2                   -0.972178      0.121891     -7.975813    0.0000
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
      #|  - Cook's distance > 4/n: influential observations: check them and re-estimate without them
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
