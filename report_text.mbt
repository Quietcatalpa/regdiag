///|
fn rpad(s : String, w : Int32) -> String {
  if s.length() >= w {
    s
  } else {
    s + " ".repeat(w - s.length())
  }
}

///|
fn lpad(s : String, w : Int32) -> String {
  if s.length() >= w {
    s
  } else {
    " ".repeat(w - s.length()) + s
  }
}

///|
fn write_report_header(
  b : StringBuilder,
  y_name : String,
  method_name : String,
  nobs : Int32,
  missing_note : String,
  weight_name? : String,
) -> Unit {
  b.write_string("Dependent Variable: \{y_name}\n")
  b.write_string("Method: \{method_name}\n")
  if weight_name is Some(name) {
    b.write_string("Weight variable: \{name}\n")
  }
  b.write_string("Included observations: \{nobs}\n")
  if missing_note != "" {
    b.write_string("Missing values: \{missing_note}\n")
  }
}

///|
fn write_covariance(b : StringBuilder, cov : CovType) -> Unit {
  let suffix = match cov {
    HC0 | HC1 | HC2 | HC3 => " (heteroskedasticity-robust)"
    NonRobust | HAC(_) => ""
  }
  b.write_string("Coefficient covariance: \{cov.label()}\{suffix}\n")
}

///|
let pvalue_digits : Int32 = 4

///|
fn write_coefficient_table(
  b : StringBuilder,
  coefficients : Array[Coefficient],
  use_t : Bool,
  alpha : Double,
) -> Unit {
  let name_width = 16
  let value_width = 14
  let pvalue_width = 10
  let coefficient_digits = 6
  let stat_label = if use_t { "t-Statistic" } else { "z-Statistic" }
  b.write_string("Confidence level: \{percentage(1.0 - alpha)}\n\n")
  b.write_string(
    rpad("Variable", name_width) +
    lpad("Coefficient", value_width) +
    lpad("Std. Error", value_width) +
    lpad(stat_label, value_width) +
    lpad("Prob.", pvalue_width) +
    lpad("CI Lower", value_width) +
    lpad("CI Upper", value_width) +
    "\n",
  )
  for c in coefficients {
    b.write_string(
      rpad(c.name, name_width) +
      lpad(fmt_number(c.estimate, coefficient_digits), value_width) +
      lpad(fmt_number(c.se, coefficient_digits), value_width) +
      lpad(fmt_number(c.stat, coefficient_digits), value_width) +
      lpad(fmt_fixed(c.pvalue, pvalue_digits), pvalue_width) +
      lpad(fmt_number(c.lower, coefficient_digits), value_width) +
      lpad(fmt_number(c.upper, coefficient_digits), value_width) +
      "\n",
    )
  }
}

///|
let fit_left_label_width : Int32 = 22

///|
let fit_value_width : Int32 = 14

///|
let fit_digits : Int32 = 6

///|
let fit_short_digits : Int32 = 4

///|
fn Ols::write_fit_statistics(
  self : Ols,
  b : StringBuilder,
  cov : CovType,
) -> Unit {
  let mut ybar = 0.0
  for v in self.y {
    ybar = ybar + v
  }
  ybar = ybar / self.nobs.to_double()
  let sd = (self.centered_tss / (self.nobs - 1).to_double()).sqrt()
  let right_label_width = 24
  let row = (left : String, lv : String, right : String, rv : String) => {
    b.write_string(
      rpad(left, fit_left_label_width) +
      lpad(lv, fit_value_width) +
      "    " +
      rpad(right, right_label_width) +
      lpad(rv, fit_value_width) +
      "\n",
    )
  }
  let fixed = value => fmt_fixed(value, fit_digits)
  let short = value => fmt_fixed(value, fit_short_digits)
  // Statistics in units of the response can have any magnitude.
  let scaled = value => fmt_number(value, fit_digits)
  b.write_string("\n")
  row("R-squared", fixed(self.rsquared()), "Mean dependent var", scaled(ybar))
  row(
    "Adjusted R-squared",
    fixed(self.rsquared_adj()),
    "S.D. dependent var",
    scaled(sd),
  )
  row(
    "S.E. of regression",
    scaled(self.scale().sqrt()),
    "AIC",
    short(self.aic()),
  )
  row(
    "Sum squared resid",
    fmt_number(self.ssr, fit_short_digits),
    "BIC",
    short(self.bic()),
  )
  row(
    "Log likelihood",
    short(self.llf()),
    "Durbin-Watson stat",
    fixed(self.durbin_watson()),
  )
  if self.k > self.k_constant() {
    row(
      "F-statistic",
      short(self.fvalue(cov)),
      "Prob(F-statistic)",
      fixed(self.f_pvalue(cov)),
    )
  }
  let condition_number_digits = 2
  let condition = fmt_fixed(self.condition_number(), condition_number_digits)
  row("Condition number", condition, "", "")
}

///|
fn write_diagnostics(
  b : StringBuilder,
  findings : Array[Finding],
  alpha : Double,
) -> Unit {
  let diagnostic_name_width = 28
  b.write_string("\nDiagnostics\n")
  for f in findings {
    let ptext = if f.pvalue.is_nan() {
      ""
    } else {
      ", p = \{fmt_fixed(f.pvalue, pvalue_digits)}"
    }
    b.write_string(
      "  " +
      rpad(f.name, (f.name.length() + 1).max(diagnostic_name_width)) +
      f.statistic +
      ptext +
      "\n",
    )
  }
  b.write_string("\nConclusions\n")
  if !findings.any(f => f.flagged) {
    b.write_string(
      "  No diagnostic flags a problem at the \{percentage(alpha)} level.\n",
    )
  }
  for f in findings {
    let conclusion = f.conclusion()
    if conclusion == "" {
      continue
    }
    let ptext = if f.pvalue.is_nan() {
      ""
    } else {
      " (p = \{fmt_fixed(f.pvalue, pvalue_digits)})"
    }
    b.write_string("  - \{f.name}\{ptext}: \{conclusion}\n")
  }
}

///|
/// EViews-style text report for `cov` (default `NonRobust`), with the
/// diagnostic suite and conclusions below the fit statistics.
///
/// `y_name` labels the dependent variable (default `"y"`), `missing_note`
/// displays dropped-row information (such as `CompleteCases::summary()`), and
/// `rows` maps fitted observations to zero-based original data row indices.
/// Pass `CompleteCases::kept` so that displayed Cook's distance row numbers
/// refer to the original data records, numbered from one after the header.
/// With no mapping, the reported numbers refer to the fitted sample.
/// `gq_sort`, `bg_lags`, `chow_break`, `chow_sort`, and `alpha` are forwarded
/// to `Ols::diagnose`.
/// Raises `RegError::Shape` unless `0 < alpha < 1`, or `RegError` from a
/// requested Chow test.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,1\n2.1,2\n2.9,3\n4.2,4\n4.8,5\n6.3,6\n")
///   let (m, cc) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let report = m.summary(
///     cov=HC3,
///     y_name="y",
///     missing_note=cc.summary(),
///     rows=cc.kept,
///   )
///   assert_true(report.contains("Dependent Variable: y"))
/// }
/// ```
pub fn Ols::summary(
  self : Ols,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  missing_note~ : String = "",
  rows? : Array[Int32],
  gq_sort? : Int32,
  bg_lags? : Int32,
  chow_break? : Int32,
  chow_sort? : Int32,
  alpha~ : Double = default_alpha,
) -> String raise RegError {
  let findings = self.diagnose(
    cov~,
    rows?,
    gq_sort?,
    bg_lags?,
    chow_break?,
    chow_sort?,
    alpha~,
  )
  let b = StringBuilder()
  write_report_header(b, y_name, "Least Squares", self.nobs, missing_note)
  write_covariance(b, cov)
  let coefficients = self.coefficient_rows(cov, alpha)
  write_coefficient_table(b, coefficients, cov.uses_t(), alpha)
  self.write_fit_statistics(b, cov)
  write_diagnostics(b, findings, alpha)
  b.to_string()
}

///|
/// EViews-style weighted coefficient and fit summary for `cov` (default
/// `NonRobust`).
///
/// `y_name` labels the dependent variable (default `"y"`), `missing_note`
/// displays dropped-row information, and `alpha` sets the confidence level
/// `1 - alpha` (default `0.05`).
/// Raises `RegError::Shape` unless `0 < alpha < 1`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x,w\n2,1,1\n4,2,2\n6,3,1\n8,4,2\n")
///   let (m, _) = @regdiag.Wls::from_frame(df, "y", ["x"], "w")
///   assert_true(m.summary().contains("Method: Weighted Least Squares (WLS)"))
/// }
/// ```
pub fn Wls::summary(
  self : Wls,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  missing_note~ : String = "",
  alpha~ : Double = default_alpha,
) -> String raise RegError {
  let b = StringBuilder()
  write_report_header(
    b,
    y_name,
    "Weighted Least Squares (WLS)",
    self.nobs,
    missing_note,
    weight_name=self.weight_name,
  )
  write_covariance(b, cov)
  let coefficients = self.coefficient_rows(cov, alpha)
  write_coefficient_table(b, coefficients, cov.uses_t(), alpha)
  b.write_string("\n")
  let row = (label : String, value : Double, digits : Int32) => {
    b.write_string(
      rpad(label, fit_left_label_width) +
      lpad(fmt_fixed(value, digits), fit_value_width) +
      "\n",
    )
  }
  row("R-squared", self.rsquared(), fit_digits)
  row("Adjusted R-squared", self.rsquared_adj(), fit_digits)
  let fv = self.fvalue(cov)
  if !fv.is_nan() {
    row("F-statistic", fv, fit_short_digits)
    row("Prob(F-statistic)", self.f_pvalue(cov), fit_digits)
  }
  b.to_string()
}

///|
/// Two-stage least-squares coefficient table, structural R-squared, and
/// first-stage F diagnostics as an EViews-style text report.
///
/// `y_name` labels the dependent variable (default `"y"`), `missing_note`
/// displays dropped-row information, and `alpha` sets the confidence level
/// `1 - alpha` (default `0.05`).
/// Raises `RegError::Shape` unless `0 < alpha < 1`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv(
///     "y,w,x,z\n3.1,1,1.1,1.0\n4.9,0,2.0,2.1\n7.2,1,2.9,3.0\n8.8,0,4.1,4.0\n11.1,1,5.0,5.1\n",
///   )
///   let (m, _) = @regdiag.Iv2sls::from_frame(df, "y", exog=["w"], endog=["x"], instruments=[
///     "z",
///   ])
///   assert_true(m.summary().contains("Method: Two-Stage Least Squares"))
/// }
/// ```
pub fn Iv2sls::summary(
  self : Iv2sls,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  missing_note~ : String = "",
  alpha~ : Double = default_alpha,
) -> String raise RegError {
  let b = StringBuilder()
  let method_name = "Two-Stage Least Squares"
  write_report_header(b, y_name, method_name, self.nobs, missing_note)
  if cov != NonRobust {
    write_covariance(b, cov)
  }
  write_coefficient_table(
    b,
    self.coefficient_rows(alpha, cov),
    cov.uses_t(),
    alpha,
  )
  b.write_string(
    "\nR-squared (structural residuals)  \{fmt_fixed(self.rsquared(), fit_digits)}\n",
  )
  b.write_string("\nFirst stage\n")
  let first_stage_r_squared_digits = 4
  for fs in self.first_stage {
    b.write_string(
      "  \{fs.variable}: R-squared = \{fmt_fixed(fs.rsquared, first_stage_r_squared_digits)}, " +
      format_f_statistic(fs.fvalue, fs.df_num, fs.df_den) +
      ", p = \{fmt_fixed(fs.f_pvalue, pvalue_digits)}\n",
    )
    if fs.is_weak() {
      b.write_string(
        "  - weak instruments for \{fs.variable} (F < \{weak_instrument_f_cutoff}): 2SLS estimates may be biased towards OLS and its tests unreliable\n",
      )
    }
  }
  b.to_string()
}
