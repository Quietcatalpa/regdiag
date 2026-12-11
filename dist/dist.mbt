// Special functions and the four distributions regression tests report
// p-values from (normal, t, chi-square, F).
//
// Tail probabilities are computed directly (never as 1 - CDF when the CDF is
// close to 1), so tiny p-values keep their relative accuracy. Algorithms:
// Lanczos log-gamma (g = 7), the regularised incomplete gamma by series /
// Legendre continued fraction, and the regularised incomplete beta by the
// continued fraction of DLMF 8.17.22 evaluated with the modified Lentz method.

///|
let eps : Double = 2.220446049250313e-16

///|
let tiny : Double = 1.0e-300

///|
let lanczos : FixedArray[Double] = [
  0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
  -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
  1.5056327351493116e-7,
]

///|
let pi : Double = 3.141592653589793

///|
/// Natural logarithm of the gamma function, `ln |Gamma(x)|`, for `x > 0`
/// (and non-integer negative `x` via the reflection formula).
///
/// ```mbt check
/// test {
///   assert_true(@dist.ln_gamma(1.0).abs() < 1.0e-14)
/// }
/// ```
pub fn ln_gamma(x : Double) -> Double {
  if x < 0.5 {
    // reflection: Gamma(x) Gamma(1 - x) = pi / sin(pi x)
    return @math.ln(pi / @math.sin(pi * x).abs()) - ln_gamma(1.0 - x)
  }
  let z = x - 1.0
  let mut s = lanczos[0]
  for k in 1..<9 {
    s = s + lanczos[k] / (z + k.to_double())
  }
  let t = z + 7.5
  0.5 * @math.ln(2.0 * pi) + (z + 0.5) * @math.ln(t) - t + @math.ln(s)
}

///|
/// Regularised lower and upper incomplete gamma functions `(P(a, x), Q(a, x))`
/// for shape `a > 0` and argument `x >= 0`, each computed so that the smaller
/// one keeps full relative accuracy.
///
/// ```mbt check
/// test {
///   let (p, q) = @dist.gamma_inc(1.0, 0.0)
///   inspect(p, content="0")
///   inspect(q, content="1")
/// }
/// ```
pub fn gamma_inc(a : Double, x : Double) -> (Double, Double) {
  if x <= 0.0 {
    return (0.0, 1.0)
  }
  let log_front = a * @math.ln(x) - x - ln_gamma(a)
  if x < a + 1.0 {
    // series for P
    let mut ap = a
    let mut sum = 1.0 / a
    let mut del = sum
    for _n in 0..<10000 {
      ap = ap + 1.0
      del = del * x / ap
      sum = sum + del
      if del.abs() < sum.abs() * eps {
        break
      }
    }
    let p = sum * @math.exp(log_front)
    (p, 1.0 - p)
  } else {
    // continued fraction for Q (modified Lentz)
    let mut b = x + 1.0 - a
    let mut c = 1.0 / tiny
    let mut d = 1.0 / b
    let mut h = d
    for i in 1..<10000 {
      let an = -i.to_double() * (i.to_double() - a)
      b = b + 2.0
      d = an * d + b
      if d.abs() < tiny {
        d = tiny
      }
      c = b + an / c
      if c.abs() < tiny {
        c = tiny
      }
      d = 1.0 / d
      let del = d * c
      h = h * del
      if (del - 1.0).abs() < eps {
        break
      }
    }
    let q = @math.exp(log_front) * h
    (1.0 - q, q)
  }
}

///|
/// Continued fraction for the incomplete beta (modified Lentz).
fn beta_cf(a : Double, b : Double, x : Double) -> Double {
  let qab = a + b
  let qap = a + 1.0
  let qam = a - 1.0
  let mut c = 1.0
  let mut d = 1.0 - qab * x / qap
  if d.abs() < tiny {
    d = tiny
  }
  d = 1.0 / d
  let mut h = d
  for m in 1..<10000 {
    let mf = m.to_double()
    let m2 = 2.0 * mf
    let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2))
    d = 1.0 + aa * d
    if d.abs() < tiny {
      d = tiny
    }
    c = 1.0 + aa / c
    if c.abs() < tiny {
      c = tiny
    }
    d = 1.0 / d
    h = h * d * c
    let aa2 = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2))
    d = 1.0 + aa2 * d
    if d.abs() < tiny {
      d = tiny
    }
    c = 1.0 + aa2 / c
    if c.abs() < tiny {
      c = tiny
    }
    d = 1.0 / d
    let del = d * c
    h = h * del
    if (del - 1.0).abs() < eps {
      break
    }
  }
  h
}

///|
/// Regularised incomplete beta `(I_x(a, b), 1 - I_x(a, b))` for `a > 0`,
/// `b > 0`, and `x` in `[0, 1]`, with the smaller tail computed directly.
///
/// ```mbt check
/// test {
///   let (lo, hi) = @dist.beta_inc(1.0, 1.0, 0.25)
///   assert_true((lo - 0.25).abs() < 1.0e-14)
///   assert_true((hi - 0.75).abs() < 1.0e-14)
/// }
/// ```
pub fn beta_inc(a : Double, b : Double, x : Double) -> (Double, Double) {
  if x <= 0.0 {
    return (0.0, 1.0)
  }
  if x >= 1.0 {
    return (1.0, 0.0)
  }
  let log_front = ln_gamma(a + b) -
    ln_gamma(a) -
    ln_gamma(b) +
    a * @math.ln(x) +
    b * @math.ln_1p(-x)
  if x < (a + 1.0) / (a + b + 2.0) {
    let i = @math.exp(log_front) * beta_cf(a, b, x) / a
    (i, 1.0 - i)
  } else {
    let j = @math.exp(log_front) * beta_cf(b, a, 1.0 - x) / b
    (1.0 - j, j)
  }
}

///|
/// Complementary error function `erfc(x) = 1 - erf(x)`.
///
/// ```mbt check
/// test {
///   assert_true((@dist.erfc(0.0) - 1.0).abs() < 1.0e-14)
/// }
/// ```
pub fn erfc(x : Double) -> Double {
  if x >= 0.0 {
    gamma_inc(0.5, x * x).1
  } else {
    1.0 + gamma_inc(0.5, x * x).0
  }
}

///|
/// Standard normal cumulative distribution function `P(Z <= x)`.
///
/// ```mbt check
/// test {
///   inspect(@dist.normal_cdf(0.0), content="0.5")
/// }
/// ```
pub fn normal_cdf(x : Double) -> Double {
  0.5 * erfc(-x / 2.0.sqrt())
}

///|
/// Standard normal upper tail (survival function) `P(Z > x)`.
///
/// ```mbt check
/// test {
///   inspect(@dist.normal_sf(0.0), content="0.5")
/// }
/// ```
pub fn normal_sf(x : Double) -> Double {
  0.5 * erfc(x / 2.0.sqrt())
}

///|
/// Upper tail of Student's t distribution with `df > 0` degrees of freedom,
/// `P(T > t)`.
///
/// ```mbt check
/// test {
///   assert_true((@dist.t_sf(0.0, 10.0) - 0.5).abs() < 1.0e-14)
/// }
/// ```
pub fn t_sf(t : Double, df : Double) -> Double {
  let x = df / (df + t * t)
  let tail = 0.5 * beta_inc(0.5 * df, 0.5, x).0
  if t >= 0.0 {
    tail
  } else {
    1.0 - tail
  }
}

///|
/// Two-sided p-value of a Student's t statistic with `df > 0` degrees of
/// freedom, `P(|T| > |t|)`.
///
/// ```mbt check
/// test {
///   assert_true((@dist.t_two_sided(0.0, 10.0) - 1.0).abs() < 1.0e-14)
/// }
/// ```
pub fn t_two_sided(t : Double, df : Double) -> Double {
  beta_inc(0.5 * df, 0.5, df / (df + t * t)).0
}

///|
/// Upper tail of the chi-square distribution with `df > 0` degrees of freedom,
/// `P(X > x)`.
///
/// ```mbt check
/// test {
///   inspect(@dist.chi2_sf(0.0, 2.0), content="1")
/// }
/// ```
pub fn chi2_sf(x : Double, df : Double) -> Double {
  if x <= 0.0 {
    1.0
  } else {
    gamma_inc(0.5 * df, 0.5 * x).1
  }
}

///|
/// Upper tail of the F distribution with `(df1, df2)` degrees of freedom,
/// `P(F > f)`.
///
/// ```mbt check
/// test {
///   inspect(@dist.f_sf(0.0, 2.0, 10.0), content="1")
/// }
/// ```
pub fn f_sf(f : Double, df1 : Double, df2 : Double) -> Double {
  if f <= 0.0 {
    1.0
  } else {
    beta_inc(0.5 * df2, 0.5 * df1, df2 / (df2 + df1 * f)).0
  }
}

///|
/// Solves `sf(x) = q` for a decreasing survival function by bracketing and
/// bisection to full double precision.
fn invert_sf(sf : (Double) -> Double, q : Double) -> Double {
  let mut lo = 0.0
  let mut hi = 1.0
  while sf(hi) > q && hi < 1.0e300 {
    lo = hi
    hi = hi * 2.0
  }
  for _i in 0..<2000 {
    let mid = 0.5 * (lo + hi)
    if mid <= lo || mid >= hi {
      break
    }
    if sf(mid) > q {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

///|
/// Inverse upper tail of Student's t with `df > 0` degrees of freedom:
/// returns `t` such that `P(T > t) = q` for `0 < q < 1`.
///
/// ```mbt check
/// test {
///   inspect(@dist.t_isf(0.5, 10.0), content="0")
/// }
/// ```
pub fn t_isf(q : Double, df : Double) -> Double {
  if q == 0.5 {
    0.0
  } else if q < 0.5 {
    invert_sf(t => t_sf(t, df), q)
  } else {
    -invert_sf(t => t_sf(t, df), 1.0 - q)
  }
}

///|
/// Inverse upper tail of the standard normal distribution: returns `z` such
/// that `P(Z > z) = q` for `0 < q < 1`.
///
/// ```mbt check
/// test {
///   inspect(@dist.normal_isf(0.5), content="0")
/// }
/// ```
pub fn normal_isf(q : Double) -> Double {
  if q == 0.5 {
    0.0
  } else if q < 0.5 {
    invert_sf(normal_sf, q)
  } else {
    -invert_sf(normal_sf, 1.0 - q)
  }
}

///|
/// Lower tail of the F distribution with `(df1, df2)` degrees of freedom,
/// `P(F <= f)`, computed directly.
///
/// ```mbt check
/// test {
///   inspect(@dist.f_cdf(0.0, 2.0, 10.0), content="0")
/// }
/// ```
pub fn f_cdf(f : Double, df1 : Double, df2 : Double) -> Double {
  if f <= 0.0 {
    0.0
  } else {
    beta_inc(0.5 * df1, 0.5 * df2, df1 * f / (df1 * f + df2)).0
  }
}
