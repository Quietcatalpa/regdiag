///|
/// Result of a Chow test at a specified split.
pub struct ChowTest {
  fvalue : Double
  pvalue : Double
  /// Numerator (k) and denominator (n - 2k) degrees of freedom.
  df1 : Double
  df2 : Double
  /// Number of fitted observations before the break.
  split : Int32
}

///|
fn Ols::subsample_ssr(
  self : Ols,
  order : Array[Int32],
  lo : Int32,
  hi : Int32,
) -> Double raise RegError {
  let (y, x) = self.subsample(order, lo, hi)
  let qr = regression_qr(x, self.names)
  // The trailing coordinates of Q' y give the residual sum of squares.
  qr.apply_qt(y)
  let mut ssr = 0.0
  for i in self.k..<y.length() {
    ssr = ssr + y[i] * y[i]
  }
  ssr
}

///|
/// Tests equality of all coefficients across two subsamples using the
/// classical Chow F statistic. `split` is the number of fitted observations
/// in the first subsample. `sort_by` is a zero-based design column for stable
/// ascending order. Without it, the fitted row order is used.
///
/// Both segments must have more observations than coefficients and a
/// full-rank design. The classical F reference assumes common error variance.
/// Raises `Shape` for an invalid split or sort column, or an undefined F
/// statistic. Raises `Collinear` when a segment has dependent columns.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,1\n2.1,2\n2.9,3\n4.2,4\n4.8,5\n6.3,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let c = m.chow(split=3)
///   assert_eq((c.df1, c.df2), (2.0, 2.0))
/// }
/// ```
pub fn Ols::chow(
  self : Ols,
  split~ : Int32,
  sort_by? : Int32,
) -> ChowTest raise RegError {
  let n = self.nobs
  let k = self.k
  if k == 0 {
    raise Shape("Chow test requires at least one coefficient")
  }
  if n - k <= k + 1 {
    raise Shape(
      "Chow test needs two segments with more than \{k} observations each, but the model has only \{n}",
    )
  }
  if split <= k || split >= n - k {
    raise Shape(
      "Chow split \{split} must be in \{k + 1}..=\{n - k - 1} so each segment has more than \{k} observations",
    )
  }
  let order = self.row_order(sort_by)
  let separate_ssr = self.subsample_ssr(order, 0, split) +
    self.subsample_ssr(order, split, n)
  let df1 = k.to_double()
  let df2 = (n - 2 * k).to_double()
  // A nested model cannot increase SSR. Clamp negative roundoff at zero.
  let extra_ssr = self.ssr - separate_ssr
  let fvalue = extra_ssr.max(0.0) / df1 / (separate_ssr / df2)
  if extra_ssr.is_nan() || fvalue.is_nan() || fvalue.is_inf() {
    raise Shape("Chow statistic is undefined or exceeds the numeric range")
  }
  { fvalue, pvalue: @dist.f_sf(fvalue, df1, df2), df1, df2, split, }
}
