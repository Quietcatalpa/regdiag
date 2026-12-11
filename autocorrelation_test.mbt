///|
test "Durbin-Watson extremes" {
  // alternating residuals push DW towards 4, smooth ones towards 0
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  let zig = [1.0, 3.0, 2.0, 5.0, 4.0, 7.0, 6.0, 9.0]
  let smooth = [1.0, 1.2, 1.9, 3.5, 5.5, 7.0, 7.6, 7.9]
  let df = @data.DataFrame::from_columns(["zig", "smooth", "x"], [
    FixedArray::from_array(zig),
    FixedArray::from_array(smooth),
    FixedArray::from_array(x),
  ])
  let (a, _) = @regdiag.Ols::from_frame(df, "zig", ["x"])
  let (b, _) = @regdiag.Ols::from_frame(df, "smooth", ["x"])
  // statsmodels durbin_watson on the same data: 3.6361929520508376 and
  // 1.2334799071699032
  assert_true((a.durbin_watson() - 3.6361929520508376).abs() < 1.0e-12)
  assert_true((b.durbin_watson() - 1.2334799071699032).abs() < 1.0e-12)
}

///|
test "Breusch-Godfrey argument checks and default lag count" {
  let n = 30
  let x = FixedArray::makei(n, i => i.to_double())
  let y = FixedArray::makei(n, i => {
    (i * 7 % 11).to_double() + 0.5 * i.to_double()
  })
  let df = @data.DataFrame::from_columns(["y", "x"], [y, x])
  let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
  let r = try {
    ignore(m.breusch_godfrey(nlags=0))
    "ok"
  } catch {
    @regdiag.Shape(_) => "Shape"
    _ => "other"
  }
  inspect(r, content="Shape")
  // default: min(10, n / 5) = 6 lags
  inspect(m.breusch_godfrey().lm_df, content="6")
  let (f, p) = m.wald_f([1], @regdiag.CovType::NonRobust)
  // a single restriction: F equals t^2
  let t = m.tvalues(@regdiag.CovType::NonRobust)[1]
  assert_true((f - t * t).abs() < 1.0e-9 * f)
  assert_true(p >= 0.0 && p <= 1.0)
}

///|
test "Breusch-Godfrey rejects excessive lags, tiny samples, and zero residuals" {
  let n = 30
  let x = FixedArray::makei(n, i => i.to_double())
  let y = FixedArray::makei(n, i => {
    (i * 7 % 11).to_double() + 0.5 * i.to_double()
  })
  let df = @data.DataFrame::from_columns(["y", "x"], [y, x])
  let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
  let too_large = try {
    ignore(m.breusch_godfrey(nlags=28))
    "ok"
  } catch {
    @regdiag.Shape(msg) => msg
    _ => "other"
  }
  assert_eq(too_large, "nlags must be at most 27 for this model")

  let tiny_df = @data.parse_csv("y,x\n1,1\n2,2\n4,3\n3,4\n")
  let (tiny, _) = @regdiag.Ols::from_frame(tiny_df, "y", ["x"])
  let tiny_default = try {
    ignore(tiny.breusch_godfrey())
    "ok"
  } catch {
    @regdiag.Shape(msg) => msg
    _ => "other"
  }
  assert_eq(tiny_default, "nlags must be at least 1")

  let exact_df = @data.parse_csv("y,x\n0,0\n2,2\n2,2\n4,4\n6,6\n2,2\n")
  let (exact, _) = @regdiag.Ols::from_frame(
    exact_df,
    "y",
    ["x"],
    intercept=false,
  )
  let col_bg = try {
    ignore(exact.breusch_godfrey(nlags=1))
    "ok"
  } catch {
    @regdiag.Collinear(name) => name
    _ => "other"
  }
  assert_eq(col_bg, "c2")
}
