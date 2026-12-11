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
  assert_eq(m.wald_f([1, 2], HC3), (132.87864135346564, 4.185993372687457e-11))
  assert_eq(m.wald_f([2, 1], HC3), (132.87864135346567, 4.185993372687457e-11))
}
