// Exact Durbin-Watson critical bounds, computed instead of looked up.
//
// For n observations and k regressors (intercept included), Durbin and
// Watson (1950, 1951) bound the statistic between
//
//   d_L = sum_{i=1}^{n-k} nu_i xi_i^2 / sum xi_i^2  and
//   d_U = sum_{i=1}^{n-k} nu_{i+k-1} xi_i^2 / sum xi_i^2,
//
// where nu_j = 2 (1 - cos(pi j / n)) are the eigenvalues of the
// Durbin-Watson matrix and xi_i are independent standard normals. The
// critical value c of each bound solves P(sum (nu_i - c) xi_i^2 < 0) = alpha;
// that probability is computed with Imhof's (1961) inversion formula
//
//   P(Q < 0) = 1/2 - 1/pi * int_0^inf sin(theta(u)) / (u rho(u)) du,
//   theta(u) = 1/2 sum atan(l_i u),  rho(u) = prod (1 + l_i^2 u^2)^(1/4),
//
// integrated with adaptive Gauss-Kronrod (G7-K15) quadrature, and c is found
// by the Illinois variant of regula falsi. Both sums have a closed form over
// the whole spectrum nu_1, ..., nu_{n-1} (see `DwSpectrum::sums`), so one
// evaluation costs O(k) instead of O(n) and the bounds stay exact for any n.
// The results reproduce the published 5% tables (Savin and White 1977) to the
// digits printed.

///|
let pi_dw : Double = 3.141592653589793

///|
/// Gauss-Kronrod 15-point nodes and weights on [-1, 1] (QUADPACK qk15):
/// nodes `xgk[0..7]` (positive half, the last one is 0), Kronrod weights
/// `wgk`, and the 7-point Gauss weights `wg` for nodes xgk[1], xgk[3],
/// xgk[5] and 0.
let xgk : FixedArray[Double] = [
  0.991455371120812639206854697526329, 0.949107912342758524526189684047851, 0.864864423359769072789712788640926,
  0.741531185599394439863864773280788, 0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
  0.207784955007898467600689403773245, 0.0,
]

///|
let wgk : FixedArray[Double] = [
  0.022935322010529224963732008058970, 0.063092092629978553290700663189204, 0.104790010322250183839876322541518,
  0.140653259715525918745189590510238, 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
  0.204432940075298892414161999234649, 0.209482141084727828012999174891714,
]

///|
let wg : FixedArray[Double] = [
  0.129484966168869693270611432679082, 0.279705391489276667901467771423780, 0.381830050505118944950369775488975,
  0.417959183673469387755102040816327,
]

///|
/// `(Kronrod estimate, |Kronrod - Gauss|)` of the integral of g over [a, b].
fn gk15(g : (Double) -> Double, a : Double, b : Double) -> (Double, Double) {
  let c = 0.5 * (a + b)
  let h = 0.5 * (b - a)
  let fc = g(c)
  let mut resk = fc * wgk[7]
  let mut resg = fc * wg[3]
  for j in 0..<7 {
    let dx = h * xgk[j]
    let f1 = g(c - dx)
    let f2 = g(c + dx)
    resk = resk + wgk[j] * (f1 + f2)
    if j % 2 == 1 {
      resg = resg + wg[j / 2] * (f1 + f2)
    }
  }
  (resk * h, ((resk - resg) * h).abs())
}

///|
/// Adaptive Gauss-Kronrod integration to an absolute tolerance.
fn integrate_adaptive(
  g : (Double) -> Double,
  a : Double,
  b : Double,
  tol : Double,
  depth : Int32,
) -> Double {
  let (val, err) = gk15(g, a, b)
  if err <= tol || depth <= 0 {
    val
  } else {
    let m = 0.5 * (a + b)
    integrate_adaptive(g, a, m, 0.5 * tol, depth - 1) +
    integrate_adaptive(g, m, b, 0.5 * tol, depth - 1)
  }
}

///|
/// Imhof's formula for `P(sum l_i chi2_1 < 0)`.
///
/// `sums(u)` returns `(sum atan(l_i u), sum ln(1 + l_i^2 u^2))`, `trace` is
/// `sum l_i` and `sum_sq` is `sum l_i^2`. Measuring `u` in units of
/// `1 / sqrt(sum_sq)` keeps the integrand at unit width however many terms
/// there are, so the quadrature cannot step over it.
fn imhof_negative_prob(
  sums : (Double) -> (Double, Double),
  trace~ : Double,
  sum_sq~ : Double,
) -> Double {
  let unit = 1.0 / sum_sq.sqrt()
  let integrand = (t : Double) => {
    if t >= 1.0 {
      return 0.0
    }
    let v = t / (1.0 - t)
    let value = if v == 0.0 {
      0.5 * trace * unit
    } else {
      let (theta, log_modulus) = sums(unit * v)
      @math.sin(0.5 * theta) * @math.exp(-0.25 * log_modulus) / v
    }
    value / ((1.0 - t) * (1.0 - t))
  }
  0.5 - integrate_adaptive(integrand, 0.0, 1.0, 1.0e-12, 50) / pi_dw
}

///|
/// Computes `P(sum_i lam[i] chi2_1 < 0)` for independent chi-square(1) random
/// variables with weights `lam` via Imhof's inversion formula.
///
/// ```mbt check
/// test {
///   let p = @regdiag.quadratic_form_negative_prob([1.0, -1.0])
///   assert_true((p - 0.5).abs() < 1.0e-10)
/// }
/// ```
pub fn quadratic_form_negative_prob(lam : FixedArray[Double]) -> Double {
  let mut trace = 0.0
  let mut sum_sq = 0.0
  for l in lam {
    trace = trace + l
    sum_sq = sum_sq + l * l
  }
  if sum_sq == 0.0 {
    return 0.0
  }
  imhof_negative_prob(
    u => {
      let mut theta = 0.0
      let mut log_modulus = 0.0
      for l in lam {
        theta = theta + @math.atan(l * u)
        log_modulus = log_modulus + @math.ln_1p(l * u * (l * u))
      }
      (theta, log_modulus)
    },
    trace~,
    sum_sq~,
  )
}

///|
/// The eigenvalues behind one Durbin-Watson bound: `nu_1, ..., nu_{n-1}`
/// without the `k'` listed in `excluded` (the largest for `d_L`, the smallest
/// for `d_U`).
priv struct DwSpectrum {
  n : Double
  excluded : FixedArray[Double]
}

///|
fn dw_eigenvalue(j : Int32, n : Int32) -> Double {
  2.0 * (1.0 - @math.cos(pi_dw * j.to_double() / n.to_double()))
}

///|
/// Number, sum and sum of squares of the eigenvalues that remain. Over the
/// whole spectrum the sums are `2 (n - 1)` and `6 n - 8`.
fn DwSpectrum::moments(self : DwSpectrum) -> (Double, Double, Double) {
  let mut sum = 2.0 * (self.n - 1.0)
  let mut sum_sq = 6.0 * self.n - 8.0
  for nu in self.excluded {
    sum = sum - nu
    sum_sq = sum_sq - nu * nu
  }
  (self.n - 1.0 - self.excluded.length().to_double(), sum, sum_sq)
}

///|
/// `(sum atan(l_j u), sum ln(1 + l_j^2 u^2))` over the remaining
/// `l_j = nu_j - c`, without visiting them one by one.
///
/// Both are read off the logarithm of `prod (1 - i u l_j)`. Over the whole
/// spectrum the factors are `z + 2 i u cos(pi j / n)` with
/// `z = 1 - i u (2 - c)`, so the product is the determinant of a tridiagonal
/// Toeplitz matrix, `(p^n - q^n) / (p - q)`, where `p + q = z` and
/// `p q = -u^2`. The excluded factors are then divided out.
fn DwSpectrum::sums(
  self : DwSpectrum,
  c : Double,
  u : Double,
) -> (Double, Double) {
  let v = u * (2.0 - c)
  // (p - q)^2 = z^2 + 4 u^2 = 1 + excess - 2 i v. Its real part is at least 1
  // for 0 <= c <= 4, so every argument below stays on its principal branch.
  // The moduli are within O(1/n) of 1 where the integrand matters. Working
  // with their distance from 1 keeps n * ln|p| accurate for any n.
  let excess = 4.0 * u * u - v * v
  let square_abs = @math.hypot(1.0 + excess, 2.0 * v)
  let square_abs_m1 = (excess * (2.0 + excess) + 4.0 * v * v) /
    (square_abs + 1.0)
  let diff_re = (0.5 * (square_abs + 1.0 + excess)).sqrt()
  let diff_re_m1 = 0.5 * (square_abs_m1 + excess) / (diff_re + 1.0)
  let diff_im = -v / diff_re
  let p_re_m1 = 0.5 * diff_re_m1
  let p_im = 0.5 * (diff_im - v)
  let p_arg = @math.atan(p_im / (1.0 + p_re_m1))
  let p_log = 0.5 * @math.ln_1p(p_re_m1 * (2.0 + p_re_m1) + p_im * p_im)
  // (q / p)^n = (-u^2 / p^2)^n
  let ratio_abs = @math.exp(2.0 * self.n * (@math.ln(u) - p_log))
  let ratio_arg = self.n * (pi_dw - 2.0 * p_arg)
  let tail_re = 1.0 - ratio_abs * @math.cos(ratio_arg)
  let tail_im = -ratio_abs * @math.sin(ratio_arg)
  let mut theta = @math.atan(diff_im / diff_re) -
    self.n * p_arg -
    @math.atan2(tail_im, tail_re)
  let mut log_modulus = 2.0 *
    (self.n * p_log + @math.ln(@math.hypot(tail_re, tail_im))) -
    @math.ln_1p(square_abs_m1)
  for nu in self.excluded {
    let lu = (nu - c) * u
    theta = theta - @math.atan(lu)
    log_modulus = log_modulus - @math.ln_1p(lu * lu)
  }
  (theta, log_modulus)
}

///|
/// `P(sum (nu_j - c) xi_j^2 < 0)`, the distribution function of the bound.
fn DwSpectrum::cdf(self : DwSpectrum, c : Double) -> Double {
  let (count, sum, sum_sq) = self.moments()
  imhof_negative_prob(
    u => self.sums(c, u),
    trace=sum - count * c,
    sum_sq=sum_sq - 2.0 * c * sum + count * c * c,
  )
}

///|
/// Value `c` with `cdf(c) = alpha`, between the smallest and the largest
/// remaining eigenvalue.
fn DwSpectrum::critical(
  self : DwSpectrum,
  alpha : Double,
  smallest : Double,
  largest : Double,
) -> Double {
  let mut lo = smallest
  let mut hi = largest
  let mut flo = -alpha
  let mut fhi = 1.0 - alpha
  // The distribution has mean `sum / count` and concentrates like 1/sqrt(n).
  // Start from a bracket of that width when it holds the root.
  let (count, sum, sum_sq) = self.moments()
  let mean = sum / count
  let sd = (2.0 * (sum_sq / count - mean * mean) / (count + 2.0)).sqrt()
  let bracket_sds = 8.0
  for c in [mean - bracket_sds * sd, mean + bracket_sds * sd] {
    if c > lo && c < hi {
      let fc = self.cdf(c) - alpha
      if fc < 0.0 {
        lo = c
        flo = fc
      } else {
        hi = c
        fhi = fc
      }
    }
  }
  // Regula falsi with the Illinois modification keeps the bracket and
  // converges superlinearly.
  let mut side = 0
  for _it in 0..<100 {
    let c = (lo * fhi - hi * flo) / (fhi - flo)
    let fc = self.cdf(c) - alpha
    if fc.abs() < 1.0e-14 || hi - lo < 1.0e-13 {
      return c
    }
    if fc < 0.0 {
      lo = c
      flo = fc
      if side == -1 {
        fhi = 0.5 * fhi
      }
      side = -1
    } else {
      hi = c
      fhi = fc
      if side == 1 {
        flo = 0.5 * flo
      }
      side = 1
    }
  }
  0.5 * (lo + hi)
}

///|
/// Lower and upper critical values `(d_L, d_U)` of the Durbin-Watson test
/// at level `alpha` (default `0.05`, one-sided against positive
/// autocorrelation) for `n` observations and `k_prime` regressors besides the
/// intercept.
///
/// Raises `RegError::Shape` unless `0 < alpha < 1`, `k_prime >= 1`, and
/// `n - (k_prime + 1) >= 3`.
///
/// ```mbt check
/// test {
///   let (dl, du) = @regdiag.dw_critical_bounds(20, 1)
///   assert_true((dl - 1.201).abs() < 0.002 && (du - 1.411).abs() < 0.002)
/// }
/// ```
pub fn dw_critical_bounds(
  n : Int32,
  k_prime : Int32,
  alpha~ : Double = default_alpha,
) -> (Double, Double) raise RegError {
  validate_alpha(alpha)
  let k = k_prime + 1
  if k_prime < 1 || n - k < 3 {
    raise Shape("need k' >= 1 and at least 3 residual degrees of freedom")
  }
  let nu = j => dw_eigenvalue(j, n)
  let lower : DwSpectrum = {
    n: n.to_double(),
    excluded: FixedArray::makei(k_prime, i => nu(n - k_prime + i)),
  }
  let upper : DwSpectrum = {
    n: n.to_double(),
    excluded: FixedArray::makei(k_prime, i => nu(1 + i)),
  }
  (
    lower.critical(alpha, nu(1), nu(n - k)),
    upper.critical(alpha, nu(k), nu(n - 1)),
  )
}

///|
/// The Durbin-Watson statistic with its exact bounds and the textbook
/// decision for positive first-order autocorrelation.
pub struct DwTest {
  statistic : Double
  lower : Double
  upper : Double
  alpha : Double
  /// "positive autocorrelation" (d < d_L), "inconclusive" (d_L <= d <= d_U)
  /// or "no evidence of positive autocorrelation" (d > d_U).
  decision : String
}

///|
/// Durbin-Watson test against positive first-order autocorrelation at
/// significance level `alpha` (default `0.05`).
///
/// Raises `RegError::Shape` unless `0 < alpha < 1`, the model has an
/// intercept, `k - 1 >= 1`, and `n - k >= 3`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv(
///     "y,x\n1,1\n3,2\n2,3\n5,4\n4,5\n7,6\n6,7\n9,8\n8,9\n11,10\n",
///   )
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let dw = m.durbin_watson_test()
///   assert_true(dw.lower < dw.upper)
/// }
/// ```
pub fn Ols::durbin_watson_test(
  self : Ols,
  alpha~ : Double = default_alpha,
) -> DwTest raise RegError {
  validate_alpha(alpha)
  if !self.has_intercept {
    raise Shape("the Durbin-Watson bounds require a model with an intercept")
  }
  let d = self.durbin_watson()
  let (lo, hi) = dw_critical_bounds(self.nobs, self.k - 1, alpha~)
  let decision = if d < lo {
    "positive autocorrelation"
  } else if d <= hi {
    "inconclusive"
  } else {
    "no evidence of positive autocorrelation"
  }
  { statistic: d, lower: lo, upper: hi, alpha, decision, }
}
