///|
test "Goldfeld-Quandt rejects bad arguments" {
  let df = @data.DataFrame::from_columns(["y", "x"], [
    [1.0, 2.2, 2.9, 4.1, 5.2, 5.8, 7.3, 7.9, 9.4, 9.8],
    [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0],
  ])
  let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
  let r1 = try {
    ignore(m.goldfeld_quandt(sort_by=5))
    "ok"
  } catch {
    @regdiag.Shape(_) => "Shape"
    _ => "other"
  }
  inspect(r1, content="Shape")
  let r2 = try {
    ignore(m.goldfeld_quandt(split=2))
    "ok"
  } catch {
    @regdiag.TooFewObservations(..) => "TooFewObservations"
    _ => "other"
  }
  inspect(r2, content="TooFewObservations")
  let gq = m.goldfeld_quandt(sort_by=1)
  inspect(gq.split, content="5")
  inspect(gq.df1, content="3")
  inspect(gq.df2, content="3")
}

///|
test "BP and White statistics do not depend on the units of y" {
  let x = [0.3, 1.1, 1.9, 2.4, 3.2, 4.0, 4.7, 5.5, 6.1, 7.0, 7.8, 8.6]
  let y = [1.0, 2.9, 2.1, 5.3, 3.9, 8.8, 5.1, 11.0, 6.0, 14.2, 7.7, 16.9]
  let y10 = y.map(v => v * 10.0)
  let df = @data.DataFrame::from_columns(["y", "y10", "x"], [
    FixedArray::from_array(y),
    FixedArray::from_array(y10),
    FixedArray::from_array(x),
  ])
  let (m1, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
  let (m2, _) = @regdiag.Ols::from_frame(df, "y10", ["x"])
  let a = m1.breusch_pagan()
  let b = m2.breusch_pagan()
  assert_true((a.lm - b.lm).abs() < 1.0e-10 * a.lm)
  let c = m1.breusch_pagan(robust=false)
  let d = m2.breusch_pagan(robust=false)
  assert_true((c.lm - d.lm).abs() < 1.0e-10 * c.lm)
  let w1 = m1.white()
  let w2 = m2.white()
  assert_true((w1.lm - w2.lm).abs() < 1.0e-10 * w1.lm)
  inspect(a.lm_df, content="1")
  inspect(w1.lm_df, content="2")
}
