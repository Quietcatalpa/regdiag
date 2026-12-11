///|
test "Cook's screen excludes the cutoff and NaN and includes infinity" {
  let df = @data.parse_csv("y\n1\n2\n3\n4")
  let (fit, _) = Ols::from_frame(df, "y", [])
  // Set the diagnostic inputs directly to make D exactly 4/n in row zero.
  let m = {
    ..fit,
    ssr: 3.0,
    resid: [0.5.sqrt(), 0.0, 1.0, 0.0],
    leverage: [0.5, 1.0, 1.0, 0.5],
  }
  let distances = m.influence().cooks_d
  assert_eq(distances[0], 4.0 / m.nobs.to_double())
  assert_true(distances[1].is_nan())
  assert_eq(distances[2], @double.infinity)
  assert_eq(m.cooks_screen(), (1, [2]))
}
