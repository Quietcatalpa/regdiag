///|
fn check_reset(
  reset : @regdiag.ResetTest,
  want : FixedArray[Double],
  f_df~ : (Double, Double),
  chi2_df~ : Double,
) -> Unit raise Error {
  check_vec("RESET F", [reset.fvalue], [want[0]])
  check_vec("RESET F p-value", [reset.f_pvalue], [want[1]])
  check_vec("RESET Wald chi-square", [reset.chi2], [want[2]])
  check_vec("RESET Wald chi-square p-value", [reset.chi2_pvalue], [want[3]])
  assert_eq(reset.f_df, f_df)
  assert_eq(reset.chi2_df, chi2_df)
}

///|
test "RESET validates the power range" {
  let m = fit_frame(data_small20(), "y", ["x1", "x2"], true)
  for power in [1, 11] {
    try m.ramsey_reset(power~) catch {
      @regdiag.Shape(msg) =>
        inspect(msg, content="RESET power must be between 2 and 10")
      _ => fail("expected Shape")
    } noraise {
      _ => fail("accepted power \{power}")
    }
  }
  let upper = m.ramsey_reset(power=10)
  assert_eq(upper.f_df, (9.0, 8.0))
  assert_true(upper.f_pvalue > 0.0 && upper.f_pvalue <= 1.0)
}

///|
test "RESET requires residual degrees of freedom in the augmented model" {
  let df = @data.DataFrame::from_columns(["y", "x"], [
    [1.0, 2.0, 2.0, 4.0],
    [1.0, 2.0, 3.0, 4.0],
  ])
  let m = fit_frame(df, "y", ["x"], true)
  try m.ramsey_reset() catch {
    @regdiag.TooFewObservations(nobs~, k~) => assert_eq((nobs, k), (4, 4))
    _ => fail("expected TooFewObservations")
  } noraise {
    _ =>
      fail("accepted an augmented model with zero residual degrees of freedom")
  }
}

///|
test "RESET requires a nonconstant regressor" {
  let m = fit_frame(data_small20(), "y", [], true)
  try m.ramsey_reset() catch {
    @regdiag.Shape(msg) =>
      inspect(msg, content="RESET requires a nonconstant regressor")
    _ => fail("expected Shape")
  } noraise {
    _ => fail("accepted an intercept-only model")
  }
}

///|
test "RESET rejects a collinear fitted power and reports still work" {
  let df = @data.DataFrame::from_columns(["y", "x"], [
    [2.0, 4.0, 1.0, 5.0, 4.0, 3.0, 0.0, 1.0],
    [0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0],
  ])
  let m = fit_frame(df, "y", ["x"], true)
  try m.ramsey_reset() catch {
    @regdiag.Collinear(name) => inspect(name, content="fitted^2")
    _ => fail("expected Collinear")
  } noraise {
    _ => fail("accepted a collinear fitted power")
  }
  assert_false(m.summary().contains("Ramsey RESET"))
  assert_false(m.to_json().stringify().contains("Ramsey RESET"))
}

///|
test "RESET rejects zero fitted values and exact zero-residual fits" {
  let zero_y = @data.DataFrame::from_columns(["y", "x"], [
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
  ])
  let m0 = fit_frame(zero_y, "y", ["x"], true)
  try m0.ramsey_reset() catch {
    @regdiag.Collinear(name) => inspect(name, content="fitted^2")
    _ => fail("expected Collinear")
  } noraise {
    _ => fail("accepted zero fitted values")
  }

  let exact_df = @data.DataFrame::from_columns(["y", "x"], [
    [0.0, 2.0, 2.0, 4.0, 6.0, 2.0],
    [0.0, 2.0, 2.0, 4.0, 6.0, 2.0],
  ])
  let m_exact = fit_frame(exact_df, "y", ["x"], false)
  try m_exact.ramsey_reset() catch {
    @regdiag.Shape(msg) => inspect(msg, content="RESET statistic is undefined")
    _ => fail("expected Shape")
  } noraise {
    _ => fail("accepted an undefined RESET statistic")
  }
}
