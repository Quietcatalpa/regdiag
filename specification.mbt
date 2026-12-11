///|
/// Result of a Ramsey RESET test with nonrobust covariance.
pub struct ResetTest {
  fvalue : Double
  f_pvalue : Double
  /// `(numerator, denominator)` degrees of freedom of the F test.
  f_df : (Double, Double)
  /// Wald chi-square statistic (`fvalue * f_df.0`).
  chi2 : Double
  chi2_pvalue : Double
  chi2_df : Double
}

///|
/// Ramsey RESET for neglected nonlinearity. Adds fitted values raised to
/// powers 2 through `power` to the original design and tests their joint
/// significance. Returns the F and Wald chi-square forms, as in statsmodels
/// `linear_reset` with `test_type="fitted"` and `cov_type="nonrobust"`.
///
/// `power` defaults to `3` and must be in `2..=10`. Raises `RegError::Shape`
/// when `power` is out of range or the model has no nonconstant regressor,
/// `RegError::TooFewObservations` if the augmented regression has no residual
/// degrees of freedom, and `RegError::Collinear` for dependent columns.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1.0,1\n2.9,2\n2.1,3\n5.3,4\n3.9,5\n8.8,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let reset = m.ramsey_reset(power=3)
///   assert_eq(reset.f_df, (2.0, 2.0))
/// }
/// ```
pub fn Ols::ramsey_reset(
  self : Ols,
  power~ : Int32 = 3,
) -> ResetTest raise RegError {
  if power < 2 || power > 10 {
    raise Shape("RESET power must be between 2 and 10")
  }
  if self.k == self.k_constant() {
    raise Shape("RESET requires a nonconstant regressor")
  }
  let n = self.nobs
  let k = self.k + power - 1
  if n <= k {
    raise TooFewObservations(nobs=n, k~)
  }
  let mut max_fitted = 0.0
  for value in self.fitted {
    max_fitted = max_fitted.max(value.abs())
  }
  if max_fitted == 0.0 {
    raise Collinear("fitted^2")
  }
  // Scaling the fitted values keeps their powers bounded and preserves their span.
  let fitted = FixedArray::makei(n, i => self.fitted[i] / max_fitted)
  let augmented = @linalg.Mat::zeros(n, k)
  for i in 0..<n {
    for j in 0..<self.k {
      augmented.set(i, j, self.x.at(i, j))
    }
    let mut fitted_power = fitted[i]
    for j in self.k..<k {
      fitted_power = fitted_power * fitted[i]
      augmented.set(i, j, fitted_power)
    }
  }
  let qr = @linalg.Qr::new(augmented) catch {
    @linalg.RankDeficient(j) => {
      if j < self.k {
        raise Collinear(self.names[j])
      }
      raise Collinear("fitted^\{j - self.k + 2}")
    }
    @linalg.BadShape(msg) => raise Shape(msg)
  }
  // The original columns come first, so later QR coordinates are orthogonal
  // to the original fit. Projecting its residuals gives the extra sum of
  // squares directly and avoids subtracting two residual sums.
  let qty = self.resid.copy()
  qr.apply_qt(qty)
  let mut extra_ss = 0.0
  for j in self.k..<k {
    extra_ss = extra_ss + qty[j] * qty[j]
  }
  let mut resid_ss = 0.0
  for j in k..<n {
    resid_ss = resid_ss + qty[j] * qty[j]
  }
  let df_num = (power - 1).to_double()
  let df_den = (n - k).to_double()
  let chi2 = extra_ss / (resid_ss / df_den)
  if chi2.is_nan() {
    raise Shape("RESET statistic is undefined")
  }
  let fvalue = chi2 / df_num
  {
    fvalue,
    f_pvalue: @dist.f_sf(fvalue, df_num, df_den),
    f_df: (df_num, df_den),
    chi2,
    chi2_pvalue: if chi2.is_inf() {
      0.0
    } else {
      @dist.chi2_sf(chi2, df_num)
    },
    chi2_df: df_num,
  }
}
