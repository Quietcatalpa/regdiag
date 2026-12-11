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
      lpad(fmt_fixed(c.estimate, coefficient_digits), value_width) +
      lpad(fmt_fixed(c.se, coefficient_digits), value_width) +
      lpad(fmt_fixed(c.stat, coefficient_digits), value_width) +
      lpad(fmt_fixed(c.pvalue, pvalue_digits), pvalue_width) +
      lpad(fmt_fixed(c.lower, coefficient_digits), value_width) +
      lpad(fmt_fixed(c.upper, coefficient_digits), value_width) +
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
  b.write_string("\n")
  row("R-squared", fixed(self.rsquared()), "Mean dependent var", fixed(ybar))
  row(
    "Adjusted R-squared",
    fixed(self.rsquared_adj()),
    "S.D. dependent var",
    fixed(sd),
  )
  row(
    "S.E. of regression",
    fixed(self.scale().sqrt()),
    "AIC",
    short(self.aic()),
  )
  row("Sum squared resid", short(self.ssr), "BIC", short(self.bic()))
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
    let line = "  " +
      rpad(f.name, (f.name.length() + 1).max(diagnostic_name_width)) +
      f.statistic +
      ptext
    if f.flagged && f.name.has_prefix(gq_name_prefix) {
      b.write_string("\u001b[31m\{line}\u001b[0m\n")
    } else {
      b.write_string(line + "\n")
    }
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
/// EViews-style text report for the given covariance type, with the
/// diagnostics below the table. `alpha` controls confidence and significance.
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
/// EViews-style weighted coefficient and fit summary.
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
/// Two-stage least-squares coefficient and first-stage report.
pub fn Iv2sls::summary(
  self : Iv2sls,
  y_name~ : String = "y",
  missing_note~ : String = "",
  alpha~ : Double = default_alpha,
) -> String raise RegError {
  let b = StringBuilder()
  let method_name = "Two-Stage Least Squares"
  write_report_header(b, y_name, method_name, self.nobs, missing_note)
  write_coefficient_table(b, self.coefficient_rows(alpha), true, alpha)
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
