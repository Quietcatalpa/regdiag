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

///|
test "DW bounds reject nonpositive k_prime and test inconclusive and no-evidence decisions" {
  let k0 = try {
    ignore(@regdiag.dw_critical_bounds(20, 0))
    "ok"
  } catch {
    @regdiag.Shape(_) => "Shape"
    _ => "other"
  }
  inspect(k0, content="Shape")

  let (m_small, _) = @regdiag.Ols::from_frame(data_small20(), "y", ["x1", "x2"])
  inspect(
    m_small.durbin_watson_test().decision,
    content="no evidence of positive autocorrelation",
  )

  let df_inc = @data.DataFrame::from_columns(["y", "x"], [
    [
      1.0, 2.0, 0.0, 0.0, -1.0, -2.0, 0.0, 0.0, 0.0, -2.0, -1.0, 0.0, 0.0, 2.0, 1.0,
    ],
    [
      -7.0, -6.0, -5.0, -4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0,
      7.0,
    ],
  ])
  let (m_inc, _) = @regdiag.Ols::from_frame(df_inc, "y", ["x"])
  let dw = m_inc.durbin_watson_test()
  assert_true(dw.lower <= dw.statistic && dw.statistic <= dw.upper)
  inspect(dw.decision, content="inconclusive")
}

///|
/// `nu_j` of the Durbin-Watson matrix for `j` in `from..<to`.
fn dw_weights(n : Int32, from : Int32, to : Int32) -> FixedArray[Double] {
  FixedArray::makei(to - from, i => {
    let j = (from + i).to_double()
    2.0 * (1.0 - @math.cos(3.141592653589793 * j / n.to_double()))
  })
}

///|
test "closed-form bounds agree with summing over every eigenvalue" {
  for design in [(6, 1), (9, 5), (25, 3), (120, 7), (600, 2)] {
    let (n, k_prime) = design
    for alpha in [0.01, 0.05, 0.5, 0.9] {
      let (lo, hi) = @regdiag.dw_critical_bounds(n, k_prime, alpha~)
      let below = @regdiag.quadratic_form_negative_prob(
        dw_weights(n, 1, n - k_prime).map(nu => nu - lo),
      )
      let above = @regdiag.quadratic_form_negative_prob(
        dw_weights(n, 1 + k_prime, n).map(nu => nu - hi),
      )
      assert_true((below - alpha).abs() < 1.0e-10)
      assert_true((above - alpha).abs() < 1.0e-10)
    }
  }
}

///|
test "bounds stay exact and cheap for very large samples" {
  // The statistic is asymptotically N(2, 4/n), and the bounds close in on
  // that limit like k/n.
  let z = @dist.normal_isf(0.05)
  for n in [100000, 10000000, 1000000000] {
    let (lo, hi) = @regdiag.dw_critical_bounds(n, 3)
    let limit = 2.0 - z * 2.0 / n.to_double().sqrt()
    assert_true(lo < limit && limit < hi)
    assert_true(hi - lo < 20.0 / n.to_double())
  }
}

///|
test "an empty or zero quadratic form is never negative" {
  inspect(@regdiag.quadratic_form_negative_prob([]), content="0")
  inspect(@regdiag.quadratic_form_negative_prob([0.0, 0.0]), content="0")
}
