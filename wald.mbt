///|
fn wald_f_statistic(
  params : FixedArray[Double],
  covariance : @linalg.Mat,
  indices : Array[Int32],
) -> Double? {
  let q = indices.length()
  let v = @linalg.Mat::zeros(q, q)
  for a in 0..<q {
    for b in 0..<q {
      v.set(a, b, covariance.at(indices[a], indices[b]))
    }
  }
  let vinv = @linalg.spd_inverse(v) catch { _ => return None }
  let mut w = 0.0
  for a in 0..<q {
    for b in 0..<q {
      w = w + params[indices[a]] * vinv.at(a, b) * params[indices[b]]
    }
  }
  Some(w / q.to_double())
}

///|
/// Wald F test that the coefficients at positions `idx` are all zero, with
/// the given covariance; returns `(F, p-value)` with `F(q, df_resid)`.
pub fn Ols::wald_f(
  self : Ols,
  idx : Array[Int32],
  cov : CovType,
) -> (Double, Double) {
  match wald_f_statistic(self.params, self.cov_params(cov), idx) {
    Some(f) => (f, @dist.f_sf(f, idx.length().to_double(), self.df_resid()))
    None => (@double.not_a_number, @double.not_a_number)
  }
}
