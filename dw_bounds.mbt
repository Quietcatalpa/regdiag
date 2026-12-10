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
// integrated adaptively, and c is found by bisection. The results reproduce
// the published 5% tables (Savin and White 1977) to the digits printed.

///|
let pi_dw : Double = 3.141592653589793

///|
/// Imhof's integrand at `u` for weights `lam`.
fn imhof_integrand(lam : FixedArray[Double], u : Double) -> Double {
  if u == 0.0 {
    let mut s = 0.0
    for l in lam {
      s = s + l
    }
    return 0.5 * s
  }
  let mut theta = 0.0
  let mut log_rho = 0.0
  for l in lam {
    theta = theta + @math.atan(l * u)
    log_rho = log_rho + @math.ln_1p(l * u * (l * u))
  }
  @math.sin(0.5 * theta) / (u * @math.exp(0.25 * log_rho))
}

///|
/// Adaptive Simpson on [a, b] with the integrand mapped from t to
/// u = t / (1 - t).
fn simpson_adaptive(
  g : (Double) -> Double,
  a : Double,
  b : Double,
  fa : Double,
  fm : Double,
  fb : Double,
  whole : Double,
  tol : Double,
  depth : Int32,
) -> Double {
  let m = 0.5 * (a + b)
  let lm = 0.5 * (a + m)
  let rm = 0.5 * (m + b)
  let flm = g(lm)
  let frm = g(rm)
  let left = (m - a) / 6.0 * (fa + 4.0 * flm + fm)
  let right = (b - m) / 6.0 * (fm + 4.0 * frm + fb)
  let diff = left + right - whole
  if depth <= 0 || diff.abs() <= 15.0 * tol {
    left + right + diff / 15.0
  } else {
    simpson_adaptive(g, a, m, fa, flm, fm, left, 0.5 * tol, depth - 1) +
    simpson_adaptive(g, m, b, fm, frm, fb, right, 0.5 * tol, depth - 1)
  }
}

///|
/// `P(sum_i lam_i chi2_1 < 0)` for independent chi-square(1) variables.
pub fn quadratic_form_negative_prob(lam : FixedArray[Double]) -> Double {
  let g = (t : Double) => {
    if t >= 1.0 {
      0.0
    } else {
      let u = t / (1.0 - t)
      imhof_integrand(lam, u) / ((1.0 - t) * (1.0 - t))
    }
  }
  let a = 0.0
  let b = 1.0
  let fa = g(a)
  let fm = g(0.5)
  let fb = g(b)
  let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb)
  let integral = simpson_adaptive(g, a, b, fa, fm, fb, whole, 1.0e-12, 40)
  0.5 - integral / pi_dw
}

///|
/// Value `c` with `P(sum (w_i - c) chi2_1 < 0) = alpha`, by bisection over
/// the range of the weights.
fn dw_critical(w : FixedArray[Double], alpha : Double) -> Double {
  let mut lo = w[0]
  let mut hi = w[0]
  for v in w {
    if v < lo {
      lo = v
    }
    if v > hi {
      hi = v
    }
  }
  let shifted = FixedArray::make(w.length(), 0.0)
  for _it in 0..<60 {
    let mid = 0.5 * (lo + hi)
    for i in 0..<w.length() {
      shifted[i] = w[i] - mid
    }
    if quadratic_form_negative_prob(shifted) < alpha {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

///|
/// Lower and upper critical values `(d_L, d_U)` of the Durbin-Watson test
/// at level `alpha` (one-sided, positive autocorrelation) for `n`
/// observations and `k_prime` regressors besides the intercept.
pub fn dw_critical_bounds(
  n : Int32,
  k_prime : Int32,
  alpha~ : Double = 0.05,
) -> (Double, Double) raise RegError {
  let k = k_prime + 1
  if k_prime < 1 || n - k < 3 {
    raise Shape("need k' >= 1 and at least 3 residual degrees of freedom")
  }
  if !(alpha > 0.0 && alpha < 1.0) {
    raise Shape("alpha must be in (0, 1)")
  }
  let nu = FixedArray::makei(n - 1, j => {
    2.0 * (1.0 - @math.cos(pi_dw * (j + 1).to_double() / n.to_double()))
  })
  let lower_w = FixedArray::makei(n - k, i => nu[i])
  let upper_w = FixedArray::makei(n - k, i => nu[i + k - 1])
  (dw_critical(lower_w, alpha), dw_critical(upper_w, alpha))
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
/// Durbin-Watson test against positive first-order autocorrelation. The
/// model must have an intercept (the bounds assume one).
pub fn Ols::durbin_watson_test(
  self : Ols,
  alpha~ : Double = 0.05,
) -> DwTest raise RegError {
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
