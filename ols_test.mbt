///|
test "perfect collinearity names the offending regressor" {
  let df = @data.DataFrame::from_columns(["y", "x1", "x2", "x3"], [
    [1.0, 2.0, 2.5, 4.0, 3.5, 6.0],
    [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
    [0.5, 0.1, 0.9, 0.3, 0.2, 0.8],
    [1.5, 2.1, 3.9, 4.3, 5.2, 6.8],
  ])
  let r = try {
    ignore(@regdiag.Ols::from_frame(df, "y", ["x1", "x2", "x3"]))
    "fitted"
  } catch {
    @regdiag.Collinear(name) => "Collinear(\{name})"
    _ => "other"
  }
  inspect(r, content="Collinear(x3)")
  // a regressor equal to the intercept column
  let df2 = @data.DataFrame::from_columns(["y", "one"], [
    [1.0, 2.0, 3.0],
    [1.0, 1.0, 1.0],
  ])
  let r2 = try {
    ignore(@regdiag.Ols::from_frame(df2, "y", ["one"]))
    "fitted"
  } catch {
    @regdiag.Collinear(name) => "Collinear(\{name})"
    _ => "other"
  }
  inspect(r2, content="Collinear(one)")
}

///|
test "too few observations and shape errors" {
  let x = @linalg.Mat::from_rows([[1.0, 2.0], [1.0, 3.0]])
  let r = try {
    ignore(@regdiag.Ols::fit([1.0, 2.0], x, ["const", "x"]))
    "fitted"
  } catch {
    @regdiag.TooFewObservations(nobs~, k~) => "TooFewObservations \{nobs} \{k}"
    _ => "other"
  }
  inspect(r, content="TooFewObservations 2 2")
  let r2 = try {
    ignore(@regdiag.Ols::fit([1.0, 2.0, 3.0], x, ["const", "x"]))
    "fitted"
  } catch {
    @regdiag.Shape(_) => "Shape"
    _ => "other"
  }
  inspect(r2, content="Shape")
}

///|
test "exact fit has zero residuals and R-squared one" {
  let df = @data.DataFrame::from_columns(["y", "x"], [
    [3.0, 5.0, 7.0, 9.0, 11.0],
    [1.0, 2.0, 3.0, 4.0, 5.0],
  ])
  let (m, cc) = @regdiag.Ols::from_frame(df, "y", ["x"])
  debug_inspect(
    m.names,
    content=(
      #|["const", "x"]
    ),
  )
  assert_true((m.params[0] - 1.0).abs() < 1.0e-12)
  assert_true((m.params[1] - 2.0).abs() < 1.0e-12)
  assert_true(m.ssr < 1.0e-20)
  assert_true((m.rsquared() - 1.0).abs() < 1.0e-12)
  inspect(
    cc.summary(),
    content=(
      #|no rows dropped (5 complete)
    ),
  )
  inspect(m.has_intercept, content="true")
}

///|
test "no intercept uses uncentred R-squared and keeps all slopes in F" {
  let df = @data.DataFrame::from_columns(["y", "x"], [
    [2.1, 3.9, 6.2, 7.8],
    [1.0, 2.0, 3.0, 4.0],
  ])
  let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"], intercept=false)
  debug_inspect(
    m.names,
    content=(
      #|["x"]
    ),
  )
  inspect(m.has_intercept, content="false")
  inspect(m.df_model(), content="1")
  let r2 = 1.0 - m.ssr / m.uncentered_tss
  assert_true((m.rsquared() - r2).abs() < 1.0e-15)
}

///|
test "leverages sum to the number of coefficients" {
  let df = @data.DataFrame::from_columns(["y", "a", "b"], [
    [1.0, 3.0, 2.0, 5.0, 4.0, 6.0, 8.0],
    [0.1, 0.4, 0.2, 0.9, 0.7, 0.3, 1.1],
    [5.0, 3.0, 4.0, 1.0, 2.0, 2.5, 0.5],
  ])
  let (m, _) = @regdiag.Ols::from_frame(df, "y", ["a", "b"])
  let mut s = 0.0
  for h in m.leverage {
    s = s + h
  }
  assert_true((s - 3.0).abs() < 1.0e-12)
  inspect(@regdiag.CovType::HC3.label(), content="HC3")
  inspect(@regdiag.CovType::NonRobust.uses_t(), content="true")
}

///|
test "Wald F preserves explicit constraint order" {
  let (m, _) = @regdiag.Ols::from_frame(data_small20(), "y", ["x1", "x2"])
  let want_f = 132.87864135346564
  let want_p = 4.185993372687457e-11
  let (f12, p12) = m.wald_f([1, 2], HC3)
  let (f21, p21) = m.wald_f([2, 1], HC3)
  check_vec(
    "wald_f [1, 2]",
    [f12, p12],
    [want_f, want_p],
    tol=1.0e-12,
    relative_floor=0.0,
  )
  check_vec(
    "wald_f [2, 1]",
    [f21, p21],
    [want_f, want_p],
    tol=1.0e-12,
    relative_floor=0.0,
  )
  check_vec(
    "wald_f order invariance",
    [f21, p21],
    [f12, p12],
    tol=1.0e-12,
    relative_floor=0.0,
  )
}

///|
test "Ols::fit checks coefficient name count and covariance metadata" {
  let x = @linalg.Mat::from_rows([[1.0, 2.0], [1.0, 3.0], [1.0, 4.0]])
  let r = try {
    ignore(@regdiag.Ols::fit([1.0, 2.0, 3.0], x, ["const"]))
    "fitted"
  } catch {
    @regdiag.Shape(msg) => msg
    _ => "other"
  }
  assert_eq(r, "1 names for 2 columns")
  assert_eq(@regdiag.CovType::NonRobust.label(), "nonrobust")
  assert_eq(@regdiag.CovType::HC0.label(), "HC0")
  assert_eq(@regdiag.CovType::HC1.label(), "HC1")
  assert_eq(@regdiag.CovType::HC2.label(), "HC2")
  assert_eq(
    @regdiag.CovType::HAC(maxlags=0).label(),
    "HAC (Newey-West, 0 lags)",
  )
  assert_false(@regdiag.CovType::HC0.uses_t())
  assert_false(@regdiag.CovType::HAC(maxlags=2).uses_t())
}

///|
test "exact fit Wald F and non-unit constant column detection" {
  let df = @data.parse_csv("y,x\n3,1\n5,2\n7,3\n9,4\n")
  let (exact, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
  let (f, p) = exact.wald_f([1], HC0)
  assert_true(f.is_nan() && p.is_nan())
  assert_true(exact.fvalue(HC3).is_nan())
  assert_true(exact.f_pvalue(HC3).is_nan())

  let scaled_const = @linalg.Mat::from_rows([
    [2.0, 1.0],
    [2.0, 2.0],
    [2.0, 3.0],
    [2.0, 4.0],
  ])
  let m = @regdiag.Ols::fit([1.0, 3.0, 2.0, 5.0], scaled_const, ["c2", "x"])
  assert_true(m.has_intercept)
  assert_eq(m.k_constant(), 1)

  let (only_const, _) = @regdiag.Ols::from_frame(df, "y", [])
  assert_true(only_const.fvalue(HC3).is_nan())
}
