///|
test "boundary values" {
  debug_inspect(
    @dist.beta_inc(2.0, 3.0, 0.0),
    content=(
      #|(0, 1)
    ),
  )
  debug_inspect(
    @dist.beta_inc(2.0, 3.0, 1.0),
    content=(
      #|(1, 0)
    ),
  )
  debug_inspect(
    @dist.gamma_inc(2.0, 0.0),
    content=(
      #|(0, 1)
    ),
  )
  inspect(@dist.chi2_sf(0.0, 3.0), content="1")
  inspect(@dist.f_sf(-1.0, 3.0, 4.0), content="1")
  inspect(@dist.normal_cdf(0.0), content="0.5")
}

///|
test "tails are complementary and symmetric" {
  for df in [1.0, 4.0, 25.0] {
    for t in [0.3, 1.7, 6.0] {
      let up = @dist.t_sf(t, df)
      let down = @dist.t_sf(-t, df)
      assert_true((up + down - 1.0).abs() < 1.0e-14)
      assert_true((@dist.t_two_sided(t, df) - 2.0 * up).abs() < 1.0e-14)
    }
  }
  for x in [-3.0, -0.4, 0.8, 2.2] {
    assert_true(
      (@dist.normal_cdf(x) + @dist.normal_sf(x) - 1.0).abs() < 1.0e-15,
    )
  }
  // chi-square with 2 degrees of freedom is exponential: P(X > x) = exp(-x/2)
  for x in [0.5, 4.0, 40.0] {
    let want = @math.exp(-0.5 * x)
    assert_true((@dist.chi2_sf(x, 2.0) - want).abs() <= 1.0e-14 * want)
  }
}

///|
test "F with one numerator degree of freedom is a squared t" {
  for df in [3.0, 12.0, 60.0] {
    for t in [0.5, 2.0, 7.5] {
      let a = @dist.f_sf(t * t, 1.0, df)
      let b = @dist.t_two_sided(t, df)
      assert_true((a - b).abs() <= 1.0e-13 * b)
    }
  }
}

///|
test "negative bounds, f_cdf, reflection gamma, and inverse tails" {
  let want_lg = @math.ln(2.0 * 3.141592653589793.sqrt())
  assert_true((@dist.ln_gamma(-0.5) - want_lg).abs() < 1.0e-13)
  debug_inspect(
    @dist.gamma_inc(2.0, -1.0),
    content=(
      #|(0, 1)
    ),
  )
  debug_inspect(
    @dist.beta_inc(2.0, 3.0, -0.5),
    content=(
      #|(0, 1)
    ),
  )
  debug_inspect(
    @dist.beta_inc(2.0, 3.0, 1.5),
    content=(
      #|(1, 0)
    ),
  )
  inspect(@dist.chi2_sf(-1.0, 3.0), content="1")
  inspect(@dist.f_cdf(0.0, 2.0, 5.0), content="0")
  inspect(@dist.f_cdf(-2.0, 2.0, 5.0), content="0")
  assert_true(
    (@dist.f_cdf(2.5, 3.0, 10.0) + @dist.f_sf(2.5, 3.0, 10.0) - 1.0).abs() <
    1.0e-14,
  )
  inspect(@dist.normal_isf(0.5), content="0")
  assert_true(
    (@dist.normal_isf(0.975) + @dist.normal_isf(0.025)).abs() < 1.0e-12,
  )
  assert_true(
    (@dist.normal_sf(@dist.normal_isf(0.025)) - 0.025).abs() < 1.0e-12,
  )
  inspect(@dist.t_isf(0.5, 5.0), content="0")
  assert_true(
    (@dist.t_isf(0.975, 5.0) + @dist.t_isf(0.025, 5.0)).abs() < 1.0e-12,
  )
  assert_true(
    (@dist.t_sf(@dist.t_isf(1.0e-6, 1.0), 1.0) - 1.0e-6).abs() < 1.0e-12,
  )
}
