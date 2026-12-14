///|
/// Formats `x` with exactly `digits` decimal places (rendering `NaN`, `Inf`,
/// and `-Inf` as text, and switching to `x.to_string()` for `|x| >= 1e15`).
///
/// ```mbt check
/// test {
///   inspect(@regdiag.fmt_fixed(3.14159, 2), content="3.14")
///   inspect(@regdiag.fmt_fixed(-0.5, 2), content="-0.50")
/// }
/// ```
pub fn fmt_fixed(x : Double, digits : Int32) -> String {
  if x.is_nan() {
    return "NaN"
  }
  if x.is_inf() {
    return if x > 0.0 { "Inf" } else { "-Inf" }
  }
  if x.abs() >= 1.0e15 {
    return x.to_string()
  }
  let mut scale = 1.0
  for _i in 0..<digits {
    scale = scale * 10.0
  }
  let r = (x.abs() * scale).round()
  let whole = (r / scale).floor()
  let frac = (r - whole * scale).to_int64()
  let neg = x < 0.0 && r > 0.0
  let int_text = whole.to_int64().to_string()
  if digits == 0 {
    return (if neg { "-" } else { "" }) + int_text
  }
  let mut frac_text = frac.to_string()
  while frac_text.length() < digits {
    frac_text = "0" + frac_text
  }
  (if neg { "-" } else { "" }) + int_text + "." + frac_text
}

///|
let percentage_digits : Int32 = 8

///|
fn percentage(fraction : Double) -> String {
  let pct = 100.0 * fraction
  let text = if pct < 1.0e-8 || pct > 99.99999999 {
    pct.to_string()
  } else {
    fmt_fixed(pct, percentage_digits)
    .trim_end(chars="0")
    .trim_end(chars=".")
    .to_owned()
  }
  text + "%"
}

///|
let degrees_of_freedom_digits : Int32 = 0

///|
let test_stat_digits : Int32 = 3

///|
let gq_name_prefix : String = "Goldfeld-Quandt (sorted by "

///|
fn format_f_statistic(
  fvalue : Double,
  df_num : Double,
  df_den : Double,
) -> String {
  let numerator = fmt_fixed(df_num, degrees_of_freedom_digits)
  let denominator = fmt_fixed(df_den, degrees_of_freedom_digits)
  "F(\{numerator}, \{denominator}) = \{fmt_fixed(fvalue, test_stat_digits)}"
}

///|
priv struct Coefficient {
  name : String
  estimate : Double
  se : Double
  stat : Double
  pvalue : Double
  lower : Double
  upper : Double
}

///|
fn coefficient_rows(
  names : Array[String],
  params : FixedArray[Double],
  se : FixedArray[Double],
  df_resid : Double,
  use_t : Bool,
  alpha : Double,
) -> Array[Coefficient] raise RegError {
  let (lo, hi) = coefficient_intervals(params, se, df_resid, use_t, alpha)
  Array::makei(params.length(), j => {
    let stat = params[j] / se[j]
    {
      name: names[j],
      estimate: params[j],
      se: se[j],
      stat,
      pvalue: coefficient_pvalue(stat, df_resid, use_t),
      lower: lo[j],
      upper: hi[j],
    }
  })
}

///|
fn Ols::coefficient_rows(
  self : Ols,
  cov : CovType,
  alpha : Double,
) -> Array[Coefficient] raise RegError {
  coefficient_rows(
    self.names,
    self.params,
    self.bse(cov),
    self.df_resid(),
    cov.uses_t(),
    alpha,
  )
}

///|
fn Wls::coefficient_rows(
  self : Wls,
  cov : CovType,
  alpha : Double,
) -> Array[Coefficient] raise RegError {
  self.weighted.coefficient_rows(cov, alpha)
}

///|
fn Iv2sls::coefficient_rows(
  self : Iv2sls,
  alpha : Double,
  cov : CovType,
) -> Array[Coefficient] raise RegError {
  coefficient_rows(
    self.names,
    self.params,
    self.bse(cov~),
    self.df_resid(),
    cov.uses_t(),
    alpha,
  )
}

///|
// Rule of thumb for first-stage F in the weak instrument warning.
let weak_instrument_f_cutoff : Int32 = 10

///|
fn FirstStage::is_weak(self : FirstStage) -> Bool {
  self.fvalue < weak_instrument_f_cutoff.to_double()
}
