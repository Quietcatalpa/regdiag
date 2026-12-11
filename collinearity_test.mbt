///|
test "VIF returns 1 for single-column models and clips near-collinear R-squared" {
  let df1 = @data.parse_csv("y,x\n2,1\n4,2\n6,3\n8,4\n")
  let (only_const, _) = @regdiag.Ols::from_frame(df1, "y", [])
  assert_eq(only_const.vif(), [1.0])
  let (single_slope, _) = @regdiag.Ols::from_frame(
    df1,
    "y",
    ["x"],
    intercept=false,
  )
  assert_eq(single_slope.vif(), [1.0])

  let x1 = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
  let perturb = [0.0, 1.0, -1.0, 0.0, 1.0, -1.0]
  let x2 = FixedArray::makei(6, i => x1[i] + 1.0e-8 * perturb[i])
  let df_near = @data.DataFrame::from_columns(["y", "x1", "x2"], [
    [1.0, 3.0, 2.0, 5.0, 4.0, 7.0],
    FixedArray::from_array(x1),
    x2,
  ])
  let (near, _) = @regdiag.Ols::from_frame(df_near, "y", ["x1", "x2"])
  let v = near.vif()
  assert_true(v[1] > 1.0e13 && v[2] > 1.0e13)
}
