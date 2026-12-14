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

///|
fn assert_iv_fit_shape(
  names : Array[String],
  endog : Array[Int32],
  excluded : Array[Int32],
  expected : String,
) -> Unit raise {
  let cc = iv_frame().complete_cases(["y", "w", "x", "z1", "z2"])
  let cols = cc.columns
  let intercept = FixedArray::make(cc.kept.length(), 1.0)
  let x = @linalg.Mat::from_columns([intercept, cols[1], cols[2]])
  let z = @linalg.Mat::from_columns([intercept, cols[1], cols[3], cols[4]])
  try @regdiag.Iv2sls::fit(cols[0], x, z, names, endog~, excluded~) catch {
    @regdiag.Shape(msg) => assert_eq(msg, expected)
    err => raise err
  } noraise {
    _ => fail("expected Shape: \{expected}")
  }
}

///|
test "low-level 2SLS rejects too few or too many coefficient names" {
  assert_iv_fit_shape(["const", "w"], [2], [2, 3], "2 names for 3 columns")
  assert_iv_fit_shape(
    ["const", "w", "x", "extra"],
    [2],
    [2, 3],
    "4 names for 3 columns",
  )
}

///|
test "low-level 2SLS rejects out-of-range endogenous indices" {
  let names = ["const", "w", "x"]
  assert_iv_fit_shape(names, [-1], [2, 3], "endog index -1 is not in 0..<3")
  assert_iv_fit_shape(names, [3], [2, 3], "endog index 3 is not in 0..<3")
}

///|
test "low-level 2SLS rejects out-of-range excluded instrument indices" {
  let names = ["const", "w", "x"]
  assert_iv_fit_shape(names, [2], [2, -1], "excluded index -1 is not in 0..<4")
  assert_iv_fit_shape(names, [2], [2, 4], "excluded index 4 is not in 0..<4")
}

///|
test "low-level 2SLS checks row counts, degrees of freedom, and rank" {
  let x = @linalg.Mat::from_rows([
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
  ])
  let short_z = @linalg.Mat::from_rows([[1.0, 1.0], [1.0, 2.0], [1.0, 3.0]])
  let row_err1 = try {
    ignore(
      @regdiag.Iv2sls::fit(
        [1.0, 2.0, 3.0, 4.0],
        x,
        short_z,
        ["const", "x"],
        endog=[1],
        excluded=[1],
      ),
    )
    "ok"
  } catch {
    @regdiag.Shape(msg) => msg
    _ => "other"
  }
  assert_eq(row_err1, "y, X and Z must have the same number of rows")

  let row_err2 = try {
    ignore(
      @regdiag.Iv2sls::fit([1.0, 2.0, 3.0], x, x, ["const", "x"], endog=[1], excluded=[
        1,
      ]),
    )
    "ok"
  } catch {
    @regdiag.Shape(msg) => msg
    _ => "other"
  }
  assert_eq(row_err2, "y, X and Z must have the same number of rows")

  let wide_z = @linalg.Mat::from_rows([
    [1.0, 1.0, 0.0, 1.0],
    [1.0, 2.0, 1.0, 0.0],
    [1.0, 3.0, 0.0, 1.0],
    [1.0, 4.0, 1.0, 1.0],
  ])
  let df_err = try {
    ignore(
      @regdiag.Iv2sls::fit(
        [1.0, 2.0, 3.0, 4.0],
        x,
        wide_z,
        ["const", "x"],
        endog=[1],
        excluded=[1, 2, 3],
      ),
    )
    "ok"
  } catch {
    @regdiag.TooFewObservations(nobs~, k~) => "\{nobs} \{k}"
    _ => "other"
  }
  assert_eq(df_err, "4 4")

  let bad_z = @linalg.Mat::from_rows([
    [1.0, 1.0, 2.0],
    [1.0, 2.0, 4.0],
    [1.0, 3.0, 6.0],
    [1.0, 4.0, 8.0],
    [1.0, 5.0, 10.0],
  ])
  let x5 = @linalg.Mat::from_rows([
    [1.0, 1.0],
    [1.0, 2.0],
    [1.0, 3.0],
    [1.0, 4.0],
    [1.0, 5.0],
  ])
  let inst_col = try {
    ignore(
      @regdiag.Iv2sls::fit(
        [1.0, 2.0, 3.0, 4.0, 5.0],
        x5,
        bad_z,
        ["const", "x"],
        endog=[1],
        excluded=[1, 2],
      ),
    )
    "ok"
  } catch {
    @regdiag.Collinear(name) => name
    _ => "other"
  }
  assert_eq(inst_col, "instrument 2")

  let orth_x = @linalg.Mat::from_rows([
    [1.0, 0.0],
    [0.0, 0.0],
    [0.0, 1.0],
    [0.0, 0.0],
  ])
  let orth_z = @linalg.Mat::from_rows([
    [1.0, 0.0],
    [0.0, 1.0],
    [0.0, 0.0],
    [0.0, 0.0],
  ])
  let proj_col = try {
    ignore(
      @regdiag.Iv2sls::fit(
        [1.0, 2.0, 3.0, 4.0],
        orth_x,
        orth_z,
        ["const", "x"],
        endog=[1],
        excluded=[1],
      ),
    )
    "ok"
  } catch {
    @regdiag.Collinear(name) => name
    _ => "other"
  }
  assert_eq(proj_col, "x")
}

///|
test "2SLS without intercept computes uncentered R-squared and reports" {
  let (iv, _) = @regdiag.Iv2sls::from_frame(
    iv_frame(),
    "y",
    exog=["w"],
    endog=["x"],
    instruments=["z1", "z2"],
    intercept=false,
  )
  assert_false(iv.has_intercept)
  assert_eq(iv.df_model(), 2.0)
  assert_eq(iv.df_resid(), 8.0)
  assert_true((iv.scale() - iv.ssr / 8.0).abs() < 1.0e-12)
  assert_true(
    (iv.rsquared() - (1.0 - iv.ssr / iv.uncentered_tss)).abs() < 1.0e-12,
  )
  let text = iv.summary()
  assert_true(text.contains("R-squared (structural residuals)"))
  assert_false(text.contains("\nconst "))
  assert_true(iv.to_json().stringify().contains("\"method\":\"2SLS\""))
}

///|
// Independent NumPy reference on iv_frame: H = Z @ lstsq(Z, X)[0],
// A = pinv(H), u = y - X @ (A @ y), h = diag(H @ A).
// Check all unique entries in (A * adjusted_u_squared) @ A.T and
// A @ diag(u) @ Bartlett(2) @ diag(u) @ A.T.
test "IV sandwich matrices agree with an independent SVD reference" {
  let (iv, _) = @regdiag.Iv2sls::from_frame(
    iv_frame(),
    "y",
    exog=["w"],
    endog=["x"],
    instruments=["z1", "z2"],
  )
  let cases : Array[(@regdiag.CovType, Array[Double])] = [
    (
      HC0,
      [
        0.033046780630520925, -0.00697792779504383, -0.003603681417157373, 0.051885507030816694,
        0.001005414927011433, 0.0004557389845185676,
      ],
    ),
    (
      HC1,
      [
        0.047209686615029896, -0.009968468278634039, -0.005148116310224818, 0.0741221529011667,
        0.001436307038587761, 0.0006510556921693824,
      ],
    ),
    (
      HC2,
      [
        0.04756443018748506, -0.017015334130175832, -0.005358829034622811, 0.08362740679293924,
        0.0022238730960900907, 0.0006879499119606847,
      ],
    ),
    (
      HC3,
      [
        0.07090899944481144, -0.035521324160386426, -0.008233665559219236, 0.13704737249455104,
        0.004458905964829911, 0.0010719616449337951,
      ],
    ),
    (
      HAC(maxlags=2),
      [
        0.008756256087328811, -0.010420384147589147, -0.0009116655560481795, 0.07554923837725752,
        0.0014819815257632934, 0.00011212126306398035,
      ],
    ),
  ]
  for (cov, expected) in cases {
    let v = iv.cov_params(cov)
    let mut index = 0
    for i in 0..<3 {
      for j in i..<3 {
        assert_true((v.at(i, j) - expected[index]).abs() < 1.0e-11)
        assert_eq(v.at(i, j), v.at(j, i))
        index += 1
      }
    }
  }
}

///|
test "IV inference uses normal quantiles and leaves classical inference intact" {
  let (iv, _) = @regdiag.Iv2sls::from_frame(
    iv_frame(),
    "y",
    exog=["w"],
    endog=["x"],
    instruments=["z1", "z2"],
  )
  let classic = iv.bse()
  let se = iv.bse(cov=HC3)
  let (lo, hi) = iv.conf_int(cov=HC3, alpha=0.10)
  for i in 0..<iv.k {
    assert_true(
      ((hi[i] - lo[i]) / se[i] - 2.0 * 1.6448536269514722).abs() < 1.0e-8,
    )
    assert_true((iv.tvalues(cov=HC3)[i] - iv.params[i] / se[i]).abs() < 1.0e-10)
    assert_eq(iv.bse(cov=NonRobust)[i], classic[i])
    assert_eq(iv.bse(cov=HAC(maxlags=0))[i], iv.bse(cov=HC0)[i])
  }
  assert_true((iv.pvalues(cov=HC3)[1] - 0.7246021164795284).abs() < 1.0e-9)
}

///|
test "IV without an intercept reduces to OLS when X is its own instrument" {
  let df = iv_frame()
  let (iv, _) = @regdiag.Iv2sls::from_frame(
    df,
    "y",
    exog=["w"],
    endog=["x"],
    instruments=["x"],
    intercept=false,
  )
  let (ols, _) = @regdiag.Ols::from_frame(df, "y", ["w", "x"], intercept=false)
  let covs : Array[@regdiag.CovType] = [
    NonRobust,
    HC0,
    HC1,
    HC2,
    HC3,
    HAC(maxlags=1),
  ]
  for cov in covs {
    for i in 0..<iv.k {
      assert_true((iv.bse(cov~)[i] - ols.bse(cov)[i]).abs() < 1.0e-10)
    }
  }
}

///|
test "IV unit leverage gives null HC3 uncertainty in JSON" {
  let df = @data.parse_csv("y,x,z\n1,1,1\n3,2,0\n4,3,0\n5,4,0\n")
  let (iv, _) = @regdiag.Iv2sls::from_frame(df, "y", exog=[], endog=["x"], instruments=[
    "z",
  ])
  assert_true(iv.bse(cov=HC2)[0].is_nan())
  assert_true(iv.to_json(cov=HC3).stringify().contains("\"std_err\":null"))
  assert_false(iv.bse(cov=HC1)[0].is_nan())
}
