///|
test "Chow requires more than k observations on each side" {
  let m = fit_frame(data_small20(), "y", ["x1", "x2"], true)
  for split in [@int.MIN_VALUE, 0, 3, 17, 20, @int.MAX_VALUE] {
    try m.chow(split~) catch {
      @regdiag.Shape(msg) =>
        assert_eq(
          msg,
          "Chow split \{split} must be in 4..=16 so each segment has more than 3 observations",
        )
      _ => fail("expected Shape")
    } noraise {
      _ => fail("accepted split \{split}")
    }
  }
}

///|
test "Chow rejects a model with too many coefficients for any split" {
  let df = @data.parse_csv(
    "y,x,z\n0,1,0\n1,2,1\n4,3,1\n0,4,0\n2,5,1\n3,6,0\n1,7,0",
  )
  let m = fit_frame(df, "y", ["x", "z"], true)
  try m.chow(split=4) catch {
    @regdiag.Shape(msg) =>
      assert_eq(
        msg, "Chow test needs two segments with more than 3 observations each, but the model has only 7",
      )
    _ => fail("expected Shape")
  } noraise {
    _ =>
      fail(
        "accepted a split with no residual degrees of freedom in one segment",
      )
  }
}

///|
test "Chow validates the zero-based design sort column" {
  let m = fit_frame(data_small20(), "y", ["x1", "x2"], true)
  for column in [-1, 3] {
    try m.chow(split=10, sort_by=column) catch {
      @regdiag.Shape(msg) =>
        assert_eq(msg, "sort_by column \{column} is not in 0..<3")
      _ => fail("expected Shape")
    } noraise {
      _ => fail("accepted sort column \{column}")
    }
  }
  let sorted_by_constant = m.chow(split=10, sort_by=0)
  assert_eq(sorted_by_constant.fvalue, m.chow(split=10).fvalue)
}

///|
test "Chow rejects a rank-deficient segment" {
  let df = @data.parse_csv("y,x\n2,1\n1,1\n3,1\n2,2\n1,3\n5,4")
  let m = fit_frame(df, "y", ["x"], true)
  try m.chow(split=3) catch {
    @regdiag.Collinear(name) => assert_eq(name, "x")
    _ => fail("expected Collinear")
  } noraise {
    _ => fail("accepted a rank-deficient segment")
  }
}

///|
test "Chow reports an undefined statistic when both residual sums are zero" {
  let df = @data.parse_csv("y,x\n0,1\n0,2\n0,3\n0,4")
  let m = fit_frame(df, "y", ["x"], false)
  try m.chow(split=2) catch {
    @regdiag.Shape(msg) =>
      assert_eq(msg, "Chow statistic is undefined or exceeds the numeric range")
    _ => fail("expected Shape")
  } noraise {
    _ => fail("accepted a Chow statistic with a zero denominator")
  }
}

///|
test "Chow reports the same F and p and uses strict alpha comparison" {
  let m = fit_frame(data_noconst50(), "y", ["x"], false)
  let result = m.chow(split=36, sort_by=0)
  let p = result.pvalue
  let alpha = (p + 1.0) / 2.0
  assert_false(m.diagnose().any(f => f.name == "Chow"))
  let findings = m.diagnose(chow_break=36, chow_sort=0, alpha=p)
  guard findings.search_by(f => f.name == "Chow") is Some(i) else {
    fail("missing Chow finding")
  }
  assert_false(findings[i].flagged)
  assert_eq(findings[i].pvalue, p)
  let json = m.to_json(chow_break=36, chow_sort=0, alpha~)
  guard json is Object(report) && report.get("chow") is Some(Object(chow)) else {
    fail("missing Chow JSON result")
  }
  assert_eq(chow.get("fvalue"), Some(Json::number(result.fvalue)))
  assert_eq(chow.get("pvalue"), Some(Json::number(p)))
  assert_eq(chow.get("split"), Some(Json::number(36.0)))
  assert_eq(chow.get("df1"), Some(Json::number(result.df1)))
  assert_eq(chow.get("df2"), Some(Json::number(result.df2)))
  assert_eq(chow.get("sort_by"), Some(Json::string("x")))
  let encoded = json.stringify()
  assert_true(
    encoded.contains("reject equality of the coefficients across the break"),
  )
  assert_false(encoded.contains("fail to reject equality of the coefficients"))
}

///|
test "OLS report API requires a break when sorting for Chow" {
  try
    fit_frame(data_small20(), "y", ["x1", "x2"], true).summary(chow_sort=1)
  catch {
    @regdiag.Shape(msg) => assert_eq(msg, "chow_sort requires chow_break")
    _ => fail("expected Shape")
  } noraise {
    _ => fail("accepted Chow sorting without a break")
  }
}

///|
test "Chow rejects models with zero coefficients" {
  let m = @regdiag.Ols::fit([1.0, 2.0], @linalg.Mat::zeros(2, 0), [])
  try m.chow(split=1) catch {
    @regdiag.Shape(msg) =>
      assert_eq(msg, "Chow test requires at least one coefficient")
    _ => fail("expected Shape")
  } noraise {
    _ => fail("accepted a zero-coefficient Chow test")
  }
}
