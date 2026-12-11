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
// integrated with adaptive Gauss-Kronrod (G7-K15) quadrature, and c is found by the Illinois variant of regula
// falsi. The results reproduce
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
  let g = (t : Double) => {
    if t >= 1.0 {
      0.0
    } else {
      let u = t / (1.0 - t)
      imhof_integrand(lam, u) / ((1.0 - t) * (1.0 - t))
    }
  }
  let integral = integrate_adaptive(g, 0.0, 1.0, 1.0e-12, 50)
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
  // f(c) = P(sum (w_i - c) X_i < 0) - alpha increases from -alpha at the
  // smallest weight to 1 - alpha at the largest. Regula falsi with the
  // Illinois modification keeps the bracket and converges superlinearly.
  let f = (c : Double) => {
    for i in 0..<w.length() {
      shifted[i] = w[i] - c
    }
    quadratic_form_negative_prob(shifted) - alpha
  }
  let mut flo = -alpha
  let mut fhi = 1.0 - alpha
  let mut side = 0
  for _it in 0..<100 {
    let c = (lo * fhi - hi * flo) / (fhi - flo)
    let fc = f(c)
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
