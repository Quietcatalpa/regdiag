///|
fn iv_frame() -> @data.DataFrame raise {
  @data.DataFrame::from_columns(["y", "x", "w", "z1", "z2"], [
    [3.1, 4.9, 7.2, 8.8, 11.1, 13.0, 14.8, 17.2, 19.1, 20.8],
    [1.0, 2.1, 2.9, 4.2, 5.0, 6.1, 6.8, 8.2, 9.1, 9.9],
    [0.5, -0.2, 0.3, 0.1, -0.4, 0.2, 0.0, -0.1, 0.3, -0.3],
    [0.9, 2.0, 3.1, 3.9, 5.2, 5.8, 7.1, 7.9, 9.0, 10.2],
    [1.2, 0.8, 1.5, 0.7, 1.1, 0.9, 1.4, 0.6, 1.0, 1.3],
  ])
}

///|
test "under-identified models are rejected" {
  let df = iv_frame()
  let r = try {
    ignore(
      @regdiag.Iv2sls::from_frame(df, "y", exog=["w"], endog=["x", "z2"], instruments=[
        "z1",
      ]),
    )
    "fitted"
  } catch {
    @regdiag.Shape(msg) =>
      if msg.contains("under-identified") {
        "under-identified"
      } else {
        msg
      }
    _ => "other"
  }
  inspect(r, content="under-identified")
}

///|
test "IV with the regressor as its own instrument equals OLS" {
  let df = iv_frame()
  let (iv, _) = @regdiag.Iv2sls::from_frame(df, "y", exog=["w"], endog=["x"], instruments=[
    "x",
  ])
  let (ols, _) = @regdiag.Ols::from_frame(df, "y", ["w", "x"])
  for j in 0..<3 {
    assert_true((iv.params[j] - ols.params[j]).abs() < 1.0e-10)
  }
  inspect(iv.first_stage.length(), content="1")
  // an exact first stage has R^2 = 1
  assert_true((iv.first_stage[0].rsquared - 1.0).abs() < 1.0e-12)
}
