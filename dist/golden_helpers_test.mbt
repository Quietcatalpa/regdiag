///|
/// Relative agreement with SciPy. Values below 1e-300 only need to be tiny.
fn agrees(got : Double, want : Double, tol : Double) -> Bool {
  if want.abs() < 1.0e-300 {
    return got.abs() < 1.0e-290
  }
  (got - want).abs() <= tol * want.abs()
}

///|
/// Evaluates `name` at each row of arguments and compares with SciPy to a
/// relative 1e-11.
fn check_dist(
  name : String,
  a : FixedArray[Double],
  b : FixedArray[Double],
  c : FixedArray[Double],
  want : FixedArray[Double],
) -> Unit raise Error {
  let mut worst = 0.0
  for k in 0..<want.length() {
    let got = match name {
      "ln_gamma" => @dist.ln_gamma(a[k])
      "gamma_inc_p" => @dist.gamma_inc(a[k], b[k]).0
      "gamma_inc_q" => @dist.gamma_inc(a[k], b[k]).1
      "beta_inc_i" => @dist.beta_inc(a[k], b[k], c[k]).0
      "beta_inc_c" => @dist.beta_inc(a[k], b[k], c[k]).1
      "normal_cdf" => @dist.normal_cdf(a[k])
      "normal_sf" => @dist.normal_sf(a[k])
      "erfc" => @dist.erfc(a[k])
      "t_sf" => @dist.t_sf(a[k], b[k])
      "t_two_sided" => @dist.t_two_sided(a[k], b[k])
      "chi2_sf" => @dist.chi2_sf(a[k], b[k])
      "f_sf" => @dist.f_sf(a[k], b[k], c[k])
      _ => fail("unknown function \{name}")
    }
    if want[k].abs() >= 1.0e-300 {
      worst = worst.max((got - want[k]).abs() / want[k].abs())
    }
    let ok = if name == "ln_gamma" {
      // log scale: absolute error matters near the zeros at 1 and 2
      (got - want[k]).abs() <= 1.0e-13 * (1.0 + want[k].abs())
    } else {
      agrees(got, want[k], 1.0e-11)
    }
    assert_true(
      ok,
      msg="\{name}(\{a[k]}, \{if b.length() > k { b[k] } else { 0.0 }}, \{if c.length() > k { c[k] } else { 0.0 }}) = \{got}, scipy \{want[k]}",
    )
  }
  ignore(worst)
}
