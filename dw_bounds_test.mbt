///|
test "AR(1) errors are flagged as positive autocorrelation" {
  let (m, _) = @regdiag.Ols::from_frame(data_ar1_100(), "y", ["x"])
  let t = m.durbin_watson_test()
  inspect(t.decision, content="positive autocorrelation")
  assert_true(t.statistic < t.lower)
  // independent errors: no evidence
  let (m2, _) = @regdiag.Ols::from_frame(data_small20(), "y", ["x1", "x2"])
  let t2 = m2.durbin_watson_test()
  assert_true(t2.lower < t2.upper)
  assert_true(t2.decision != "positive autocorrelation")
}

///|
test "bounds need an intercept and enough degrees of freedom" {
  let (m, _) = @regdiag.Ols::from_frame(
    data_noconst50(),
    "y",
    ["x"],
    intercept=false,
  )
  let r = try {
    ignore(m.durbin_watson_test())
    "ok"
  } catch {
    @regdiag.Shape(_) => "Shape"
    _ => "other"
  }
  inspect(r, content="Shape")
  let r2 = try {
    ignore(@regdiag.dw_critical_bounds(4, 1))
    "ok"
  } catch {
    @regdiag.Shape(_) => "Shape"
    _ => "other"
  }
  inspect(r2, content="Shape")
}

///|
test "Imhof probabilities match closed forms" {
  // P(X1 - X2 < 0) = 1/2 by symmetry
  let p = @regdiag.quadratic_form_negative_prob([1.0, -1.0])
  assert_true((p - 0.5).abs() < 1.0e-10)
  // P(X1 - 3 X2 < 0) = P(F(1,1) < 3) = 2/pi * atan(sqrt 3) = 2/3
  let q = @regdiag.quadratic_form_negative_prob([1.0, -3.0])
  assert_true((q - 2.0 / 3.0).abs() < 1.0e-10)
  // P(X1 + X2 - 2 X3 < 0) = P(F(2,1) < 1) = 1/2 - ... = 1 - 1/sqrt(3)
  let r = @regdiag.quadratic_form_negative_prob([1.0, 1.0, -2.0])
  assert_true((r - (1.0 - 1.0 / 3.0.sqrt())).abs() < 1.0e-9, msg="\{r}")
}
