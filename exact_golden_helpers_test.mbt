///|
/// Checks a fit with intercept against values from exact rational arithmetic.
/// `tol` bounds the relative error of every single number.
fn check_exact_fit(
  y : FixedArray[Double],
  columns : Array[FixedArray[Double]],
  names : Array[String],
  params~ : FixedArray[Double],
  bse? : FixedArray[Double],
  hc3? : FixedArray[Double],
  tol~ : Double,
) -> Unit raise Error {
  let ones = FixedArray::make(y.length(), 1.0)
  let x = @linalg.Mat::from_columns([ones] + columns)
  let m = @regdiag.Ols::fit(y, x, ["const"] + names)
  check_vec("coefficients", m.params, params, tol~, relative_floor=0.0)
  if bse is Some(want) {
    check_vec("s.e.", m.bse(NonRobust), want, tol~, relative_floor=0.0)
  }
  if hc3 is Some(want) {
    check_vec("HC3 s.e.", m.bse(HC3), want, tol~, relative_floor=0.0)
  }
}
