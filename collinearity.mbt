// Collinearity and normality diagnostics: variance inflation factors and the
// Jarque-Bera test, following statsmodels 0.15.0
// `variance_inflation_factor(standardize=True)` and `jarque_bera`.

///|
/// Variance inflation factor of every column of `x`, `1 / (1 - R_j^2)`
/// where `R_j^2` comes from regressing column `j` on the other columns.
///
/// As in statsmodels, non-constant columns are standardised first (which
/// does not change the result when the model has an intercept), and `R^2` is
/// clipped below `1 - 1e-15`. Exactly collinear designs never reach this
/// point because `Ols::fit` rejects them. Rule of thumb: above 10 is high.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n2,1\n4,2\n6,3\n8,4\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   assert_true((m.vif()[1] - 1.0).abs() < 1.0e-12)
/// }
/// ```
pub fn Ols::vif(self : Ols) -> FixedArray[Double] {
  let n = self.nobs
  let k = self.k
  let work : Array[FixedArray[Double]] = []
  for j in 0..<k {
    let col = self.x.column(j)
    let mut mean = 0.0
    for v in col {
      mean = mean + v
    }
    mean = mean / n.to_double()
    let mut ss = 0.0
    for v in col {
      ss = ss + (v - mean) * (v - mean)
    }
    let sd = (ss / n.to_double()).sqrt()
    if sd > 1.0e-10 {
      work.push(FixedArray::makei(n, i => (col[i] - mean) / sd))
    } else {
      work.push(col)
    }
  }
  FixedArray::makei(k, j => {
    let others : Array[FixedArray[Double]] = []
    for c in 0..<k {
      if c != j {
        others.push(work[c])
      }
    }
    if others.length() == 0 {
      return 1.0
    }
    let aux = aux_fit(work[j], others)
    let r2 = aux.rsquared()
    let clipped = if r2 < 0.0 {
      0.0
    } else if r2 > 1.0 - 1.0e-15 {
      1.0 - 1.0e-15
    } else {
      r2
    }
    1.0 / (1.0 - clipped)
  })
}

///|
/// Jarque-Bera normality test of the residuals.
pub struct JarqueBera {
  /// `n / 6 * (S^2 + (K - 3)^2 / 4)`.
  statistic : Double
  /// From chi-square with 2 degrees of freedom.
  pvalue : Double
  /// Sample skewness `m3 / m2^1.5` (population moments).
  skew : Double
  /// Sample kurtosis `m4 / m2^2` (3 for a normal distribution).
  kurtosis : Double
}

///|
/// Jarque-Bera test that the residuals are normally distributed.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1.0,1\n2.9,2\n2.1,3\n5.3,4\n3.9,5\n8.8,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let jb = m.jarque_bera()
///   assert_true(jb.statistic >= 0.0 && jb.pvalue <= 1.0)
/// }
/// ```
pub fn Ols::jarque_bera(self : Ols) -> JarqueBera {
  let n = self.nobs.to_double()
  let mut mean = 0.0
  for e in self.resid {
    mean = mean + e
  }
  mean = mean / n
  let mut m2 = 0.0
  let mut m3 = 0.0
  let mut m4 = 0.0
  for e in self.resid {
    let d = e - mean
    m2 = m2 + d * d
    m3 = m3 + d * d * d
    m4 = m4 + d * d * d * d
  }
  m2 = m2 / n
  m3 = m3 / n
  m4 = m4 / n
  let skew = m3 / @math.pow(m2, 1.5)
  let kurt = m4 / (m2 * m2)
  let jb = n / 6.0 * (skew * skew + 0.25 * (kurt - 3.0) * (kurt - 3.0))
  { statistic: jb, pvalue: @dist.chi2_sf(jb, 2.0), skew, kurtosis: kurt, }
}
