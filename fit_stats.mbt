///|
/// Residual, centered total, and uncentered total sums of squares.
fn regression_sums(
  y : FixedArray[Double],
  resid : FixedArray[Double],
) -> (Double, Double, Double) {
  let n = y.length()
  let mut ssr = 0.0
  let mut ybar = 0.0
  let mut utss = 0.0
  for i in 0..<n {
    ssr = ssr + resid[i] * resid[i]
    ybar = ybar + y[i]
    utss = utss + y[i] * y[i]
  }
  ybar = ybar / n.to_double()
  let mut ctss = 0.0
  for i in 0..<n {
    ctss = ctss + (y[i] - ybar) * (y[i] - ybar)
  }
  (ssr, ctss, utss)
}

///|
fn is_constant_column(x : @linalg.Mat, j : Int32) -> Bool {
  let v = x.at(0, j)
  if v == 0.0 {
    return false
  }
  for i in 1..<x.rows {
    if x.at(i, j) != v {
      return false
    }
  }
  true
}

///|
fn has_constant_column(x : @linalg.Mat) -> Bool {
  let mut has_intercept = false
  for j in 0..<x.cols {
    if is_constant_column(x, j) {
      has_intercept = true
    }
  }
  has_intercept
}
