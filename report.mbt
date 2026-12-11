// Reports: an EViews-style fixed-width text table and a JSON document with
// the same numbers, followed by the diagnostics and a one-line conclusion
// for Ramsey RESET and any test that crosses its usual threshold.

///|
/// `x` with exactly `digits` decimals (NaN and infinities as text).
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
fn percentage(fraction : Double) -> String {
  let pct = 100.0 * fraction
  let text = if pct < 1.0e-8 || pct > 99.99999999 {
    pct.to_string()
  } else {
    fmt_fixed(pct, 8).trim_end(chars="0").trim_end(chars=".").to_owned()
  }
  text + "%"
}

///|
/// One diagnostic with its verdict.
pub struct Finding {
  name : String
  statistic : String
  pvalue : Double
  /// True when the test flags a problem at the requested significance level
  /// or crosses a diagnostic-specific cutoff.
  flagged : Bool
  /// Guidance about a flagged result, or the Ramsey RESET verdict.
  advice : String
}

///|
let reset_name : String = "Ramsey RESET"

///|
let gq_name_prefix : String = "Goldfeld-Quandt (sorted by "

///|
fn Finding::conclusion(self : Finding) -> String {
  if self.flagged || self.name == reset_name {
    self.advice
  } else {
    ""
  }
}

///|
fn unavailable_finding(name : String, e : RegError) -> Finding {
  let reason = match e {
    Shape(msg) => msg
    Collinear(name) => "\{name} is collinear in the test regression"
    TooFewObservations(nobs~, k~) =>
      "only \{nobs} observations for \{k} coefficients"
  }
  {
    name,
    statistic: "unavailable (\{reason})",
    pvalue: @double.not_a_number,
    flagged: false,
    advice: "",
  }
}

///|
/// Runs the standard battery of diagnostics on a fitted model: Breusch-Pagan,
/// White, Durbin-Watson with exact bounds, Breusch-Godfrey, Ramsey RESET,
/// Jarque-Bera, VIF and Cook's distance. Tests that need an intercept are
/// skipped for models without one. RESET and default Breusch-Godfrey are
/// skipped if their auxiliary models cannot be estimated. White is reported
/// as unavailable if its auxiliary model cannot be estimated.
/// `gq_sort` runs an increasing Goldfeld-Quandt test on the given zero-based
/// design column (including any intercept). `bg_lags` overrides the default
/// of `min(10, n / 5)`. Requested tests that cannot be estimated are reported
/// as unavailable.
/// `alpha` sets the p-value thresholds and DW bounds. Raises `Shape` unless
/// `0 < alpha < 1`.
pub fn Ols::diagnose(
  self : Ols,
  cov~ : CovType = NonRobust,
  rows? : Array[Int32],
  gq_sort? : Int32,
  bg_lags? : Int32,
  alpha~ : Double = default_alpha,
) -> Array[Finding] raise RegError {
  self.report_findings(cov, alpha, rows?, gq_sort?, bg_lags?).0
}

///|
fn Ols::report_findings(
  self : Ols,
  cov : CovType,
  alpha : Double,
  rows? : Array[Int32],
  gq_sort? : Int32,
  bg_lags? : Int32,
) -> (Array[Finding], GqTest?) raise RegError {
  validate_alpha(alpha)
  let level = percentage(alpha)
  let robust_note = if cov.uses_t() {
    "use robust standard errors (--robust hc3)"
  } else {
    "robust \{cov.label()} standard errors are already in use"
  }
  let out : Array[Finding] = []
  let n = self.nobs
  if self.has_intercept && self.k > 1 {
    let bp = self.breusch_pagan()
    out.push({
      name: "Breusch-Pagan (Koenker)",
      statistic: "LM = \{fmt_fixed(bp.lm, 3)}, df = \{fmt_fixed(bp.lm_df, 0)}",
      pvalue: bp.lm_pvalue,
      flagged: bp.lm_pvalue < alpha,
      advice: "heteroskedasticity: " + robust_note,
    })
    try self.white() catch {
      e => out.push(unavailable_finding("White", e))
    } noraise {
      w =>
        out.push({
          name: "White",
          statistic: "LM = \{fmt_fixed(w.lm, 3)}, df = \{fmt_fixed(w.lm_df, 0)}",
          pvalue: w.lm_pvalue,
          flagged: w.lm_pvalue < alpha,
          advice: "heteroskedasticity (or misspecification): " + robust_note,
        })
    }
  }
  let mut gq_result = None
  if gq_sort is Some(column) {
    let variable = self.names.get(column).unwrap_or("column \{column}")
    let name = gq_name_prefix + variable + ")"
    try self.goldfeld_quandt(sort_by=column) catch {
      e => out.push(unavailable_finding(name, e))
    } noraise {
      gq => {
        gq_result = Some(gq)
        let recommendation = if cov.uses_t() {
          "Use robust standard errors (--robust hc3) or consider WLS."
        } else {
          "The model already uses robust \{cov.label()} standard errors. Consider WLS."
        }
        out.push({
          name,
          statistic: "F(\{fmt_fixed(gq.df1, 0)}, \{fmt_fixed(gq.df2, 0)}) = \{fmt_fixed(gq.fvalue, 3)}",
          pvalue: gq.pvalue,
          flagged: gq.pvalue < alpha,
          advice: "residual variance increases with \{variable}, indicating heteroskedasticity. " +
          recommendation,
        })
      }
    }
  }
  if self.has_intercept && self.k > 1 && n - self.k >= 3 {
    let dw = self.durbin_watson_test(alpha~)
    out.push({
      name: "Durbin-Watson",
      statistic: "d = \{fmt_fixed(dw.statistic, 4)}, \{level} bounds \{fmt_fixed(dw.lower, 3)} / \{fmt_fixed(dw.upper, 3)}",
      pvalue: @double.not_a_number,
      flagged: dw.decision == "positive autocorrelation",
      advice: "positive first-order autocorrelation (\{dw.decision}); standard errors are too small",
    })
  }
  if bg_lags is Some(_) || n / 5 >= 1 {
    try self.breusch_godfrey(nlags?=bg_lags) catch {
      e =>
        if bg_lags is Some(lags) {
          out.push(unavailable_finding("Breusch-Godfrey (\{lags} lags)", e))
        }
    } noraise {
      bg =>
        out.push({
          name: "Breusch-Godfrey (\{fmt_fixed(bg.lm_df, 0)} lags)",
          statistic: "LM = \{fmt_fixed(bg.lm, 3)}" +
          (if bg_lags is Some(lags) { ", lags = \{lags}" } else { "" }),
          pvalue: bg.lm_pvalue,
          flagged: bg.lm_pvalue < alpha,
          advice: "residual autocorrelation: consider lags or HAC standard errors",
        })
    }
  }
  try self.ramsey_reset() catch {
    _ => ()
  } noraise {
    reset => {
      let (df_num, df_den) = reset.f_df
      let flagged = reset.f_pvalue < alpha
      out.push({
        name: reset_name,
        statistic: "F(\{fmt_fixed(df_num, 0)}, \{fmt_fixed(df_den, 0)}) = \{fmt_fixed(reset.fvalue, 3)}",
        pvalue: reset.f_pvalue,
        flagged,
        advice: if flagged {
          "reject the specified functional form at the \{level} level; check for omitted nonlinear terms"
        } else {
          "fail to reject the specified functional form at the \{level} level"
        },
      })
    }
  }
  let jb = self.jarque_bera()
  out.push({
    name: "Jarque-Bera",
    statistic: "JB = \{fmt_fixed(jb.statistic, 3)}, skew = \{fmt_fixed(jb.skew, 3)}, kurtosis = \{fmt_fixed(jb.kurtosis, 3)}",
    pvalue: jb.pvalue,
    flagged: jb.pvalue < alpha,
    advice: "residuals are not normal: small-sample t/F p-values are approximate",
  })
  if self.k > 1 {
    let vif = self.vif()
    let mut worst = 0
    let mut found = false
    for j in 0..<self.k {
      if !is_constant_column(self.x, j) && (!found || vif[j] > vif[worst]) {
        worst = j
        found = true
      }
    }
    if found {
      out.push({
        name: "Largest VIF",
        statistic: "\{fmt_fixed(vif[worst], 2)} (\{self.names[worst]})",
        pvalue: @double.not_a_number,
        flagged: vif[worst] > 10.0,
        advice: "strong collinearity: coefficients of collinear regressors are imprecise",
      })
    }
  }
  let inf = self.influence()
  let cut = 4.0 / n.to_double()
  let big : Array[Int32] = []
  for i in 0..<n {
    if inf.cooks_d[i] > cut {
      big.push(i)
    }
  }
  let shown = big.length() > 8
  let listed = if shown { big[0:8].to_owned() } else { big }
  let row_text = listed
    .map(i => {
      match rows {
        Some(r) => (r[i] + 1).to_string()
        None => (i + 1).to_string()
      }
    })
    .join(", ")
  out.push({
    name: "Cook's distance > 4/n",
    statistic: "\{big.length()} observations" +
    (if big.length() > 0 {
      ": \{row_text}\{if shown { ", ..." } else { "" }}"
    } else {
      ""
    }),
    pvalue: @double.not_a_number,
    flagged: big.length() > 0,
    advice: "influential observations: check them and re-estimate without them",
  })
  (out, gq_result)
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
fn write_covariance(b : StringBuilder, cov : CovType) -> Unit {
  b.write_string(
    "Coefficient covariance: \{cov.label()}\{if cov.uses_t() { "" } else { " (heteroskedasticity-robust)" }}\n",
  )
}

///|
fn write_coefficient_table(
  b : StringBuilder,
  coefficients : Array[Coefficient],
  use_t : Bool,
  alpha : Double,
) -> Unit {
  let stat_label = if use_t { "t-Statistic" } else { "z-Statistic" }
  b.write_string("Confidence level: \{percentage(1.0 - alpha)}\n\n")
  b.write_string(
    rpad("Variable", 16) +
    lpad("Coefficient", 14) +
    lpad("Std. Error", 14) +
    lpad(stat_label, 14) +
    lpad("Prob.", 10) +
    lpad("CI Lower", 14) +
    lpad("CI Upper", 14) +
    "\n",
  )
  for c in coefficients {
    b.write_string(
      rpad(c.name, 16) +
      lpad(fmt_fixed(c.estimate, 6), 14) +
      lpad(fmt_fixed(c.se, 6), 14) +
      lpad(fmt_fixed(c.stat, 6), 14) +
      lpad(fmt_fixed(c.pvalue, 4), 10) +
      lpad(fmt_fixed(c.lower, 6), 14) +
      lpad(fmt_fixed(c.upper, 6), 14) +
      "\n",
    )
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
  alpha~ : Double = default_alpha,
) -> String raise RegError {
  let b = StringBuilder()
  b.write_string("Dependent Variable: \{y_name}\n")
  b.write_string("Method: Least Squares\n")
  b.write_string("Included observations: \{self.nobs}\n")
  if missing_note != "" {
    b.write_string("Missing values: \{missing_note}\n")
  }
  write_covariance(b, cov)
  write_coefficient_table(
    b,
    self.coefficient_rows(cov, alpha),
    cov.uses_t(),
    alpha,
  )
  let mut ybar = 0.0
  for v in self.y {
    ybar = ybar + v
  }
  ybar = ybar / self.nobs.to_double()
  let sd = (self.centered_tss / (self.nobs - 1).to_double()).sqrt()
  let row = (l1 : String, v1 : String, l2 : String, v2 : String) => {
    b.write_string(
      rpad(l1, 22) + lpad(v1, 14) + "    " + rpad(l2, 24) + lpad(v2, 14) + "\n",
    )
  }
  b.write_string("\n")
  row(
    "R-squared",
    fmt_fixed(self.rsquared(), 6),
    "Mean dependent var",
    fmt_fixed(ybar, 6),
  )
  row(
    "Adjusted R-squared",
    fmt_fixed(self.rsquared_adj(), 6),
    "S.D. dependent var",
    fmt_fixed(sd, 6),
  )
  row(
    "S.E. of regression",
    fmt_fixed(self.scale().sqrt(), 6),
    "AIC",
    fmt_fixed(self.aic(), 4),
  )
  row(
    "Sum squared resid",
    fmt_fixed(self.ssr, 4),
    "BIC",
    fmt_fixed(self.bic(), 4),
  )
  row(
    "Log likelihood",
    fmt_fixed(self.llf(), 4),
    "Durbin-Watson stat",
    fmt_fixed(self.durbin_watson(), 6),
  )
  if self.k > self.k_constant() {
    row(
      "F-statistic",
      fmt_fixed(self.fvalue(cov), 4),
      "Prob(F-statistic)",
      fmt_fixed(self.f_pvalue(cov), 6),
    )
  }
  row("Condition number", fmt_fixed(self.condition_number(), 2), "", "")
  b.write_string("\nDiagnostics\n")
  let findings = self.diagnose(cov~, rows?, gq_sort?, bg_lags?, alpha~)
  for f in findings {
    let ptext = if f.pvalue.is_nan() {
      ""
    } else {
      ", p = \{fmt_fixed(f.pvalue, 4)}"
    }
    let line = "  " +
      rpad(f.name, (f.name.length() + 1).max(28)) +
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
      " (p = \{fmt_fixed(f.pvalue, 4)})"
    }
    b.write_string("  - \{f.name}\{ptext}: \{conclusion}\n")
  }
  b.to_string()
}

///|
fn json_coefficients(coefficients : Array[Coefficient]) -> Json {
  Json::array(
    coefficients.map(c => {
      "name": Json::string(c.name),
      "coef": Json::number(c.estimate),
      "std_err": Json::number(c.se),
      "stat": Json::number(c.stat),
      "pvalue": Json::number(c.pvalue),
      "ci_low": Json::number(c.lower),
      "ci_high": Json::number(c.upper),
    }),
  )
}

///|
/// The same content as `summary` as a JSON value.
pub fn Ols::to_json(
  self : Ols,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  gq_sort? : Int32,
  bg_lags? : Int32,
  alpha~ : Double = default_alpha,
) -> Json raise RegError {
  let (findings, gq_result) = self.report_findings(
    cov,
    alpha,
    gq_sort?,
    bg_lags?,
  )
  let diags : Array[Json] = findings.map(f => {
    "test": Json::string(f.name),
    "statistic": Json::string(f.statistic),
    "pvalue": if f.pvalue.is_nan() {
      Json::null()
    } else {
      Json::number(f.pvalue)
    },
    "flagged": Json::boolean(f.flagged),
    "advice": Json::string(f.conclusion()),
  })
  let report : Map[String, Json] = {
    "dependent": Json::string(y_name),
    "nobs": Json::number(self.nobs.to_double()),
    "covariance": Json::string(cov.label()),
    "alpha": Json::number(alpha),
    "coefficients": json_coefficients(self.coefficient_rows(cov, alpha)),
    "rsquared": Json::number(self.rsquared()),
    "rsquared_adj": Json::number(self.rsquared_adj()),
    "fvalue": Json::number(self.fvalue(cov)),
    "f_pvalue": Json::number(self.f_pvalue(cov)),
    "llf": Json::number(self.llf()),
    "aic": Json::number(self.aic()),
    "bic": Json::number(self.bic()),
    "durbin_watson": Json::number(self.durbin_watson()),
    "condition_number": Json::number(self.condition_number()),
    "diagnostics": Json::array(diags),
  }
  if gq_sort is Some(column) {
    report["gq"] = match gq_result {
      Some(gq) =>
        {
          "sort_by": Json::string(self.names[column]),
          "fvalue": Json::number(gq.fvalue),
          "df1": Json::number(gq.df1),
          "df2": Json::number(gq.df2),
          "pvalue": Json::number(gq.pvalue),
        }
      None => Json::null()
    }
  }
  if bg_lags is Some(lags) {
    report["bg_lags"] = Json::number(lags.to_double())
  }
  Json::object(report)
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
  b.write_string("Dependent Variable: \{y_name}\n")
  b.write_string("Method: Weighted Least Squares (WLS)\n")
  b.write_string("Weight variable: \{self.weight_name}\n")
  b.write_string("Included observations: \{self.nobs}\n")
  if missing_note != "" {
    b.write_string("Missing values: \{missing_note}\n")
  }
  write_covariance(b, cov)
  write_coefficient_table(
    b,
    self.weighted.coefficient_rows(cov, alpha),
    cov.uses_t(),
    alpha,
  )
  b.write_string("\n")
  let row = (label : String, value : Double, digits : Int32) => {
    b.write_string(rpad(label, 22) + lpad(fmt_fixed(value, digits), 14) + "\n")
  }
  row("R-squared", self.rsquared(), 6)
  row("Adjusted R-squared", self.rsquared_adj(), 6)
  let fv = self.fvalue(cov)
  if !fv.is_nan() {
    row("F-statistic", fv, 4)
    row("Prob(F-statistic)", self.f_pvalue(cov), 6)
  }
  b.to_string()
}

///|
/// Weighted coefficient and fit summary as JSON.
pub fn Wls::to_json(
  self : Wls,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  alpha~ : Double = default_alpha,
) -> Json raise RegError {
  let statistic = (value : Double) => {
    if value.is_nan() || value.is_inf() {
      Json::null()
    } else {
      Json::number(value)
    }
  }
  {
    "dependent": Json::string(y_name),
    "method": Json::string("WLS"),
    "weight_variable": Json::string(self.weight_name),
    "nobs": Json::number(self.nobs.to_double()),
    "covariance": Json::string(cov.label()),
    "alpha": Json::number(alpha),
    "coefficients": json_coefficients(
      self.weighted.coefficient_rows(cov, alpha),
    ),
    "rsquared": statistic(self.rsquared()),
    "rsquared_adj": statistic(self.rsquared_adj()),
    "fvalue": statistic(self.fvalue(cov)),
    "f_pvalue": statistic(self.f_pvalue(cov)),
  }
}

///|
fn Iv2sls::coefficient_rows(
  self : Iv2sls,
  alpha : Double,
) -> Array[Coefficient] raise RegError {
  coefficient_rows(
    self.names,
    self.params,
    self.bse(),
    self.df_resid(),
    true,
    alpha,
  )
}

///|
fn FirstStage::is_weak(self : FirstStage) -> Bool {
  self.fvalue < 10.0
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
  b.write_string(
    "Dependent Variable: \{y_name}\nMethod: Two-Stage Least Squares\n",
  )
  b.write_string("Included observations: \{self.nobs}\n")
  if missing_note != "" {
    b.write_string("Missing values: \{missing_note}\n")
  }
  write_coefficient_table(b, self.coefficient_rows(alpha), true, alpha)
  b.write_string(
    "\nR-squared (structural residuals)  \{fmt_fixed(self.rsquared(), 6)}\n",
  )
  b.write_string("\nFirst stage\n")
  for fs in self.first_stage {
    b.write_string(
      "  \{fs.variable}: R-squared = \{fmt_fixed(fs.rsquared, 4)}, F(\{fmt_fixed(fs.df_num, 0)}, \{fmt_fixed(fs.df_den, 0)}) = \{fmt_fixed(fs.fvalue, 3)}, p = \{fmt_fixed(fs.f_pvalue, 4)}\n",
    )
    if fs.is_weak() {
      b.write_string(
        "  - weak instruments for \{fs.variable} (F < 10): 2SLS estimates may be biased towards OLS and its tests unreliable\n",
      )
    }
  }
  b.to_string()
}

///|
/// Two-stage least-squares coefficient and first-stage report as JSON.
pub fn Iv2sls::to_json(
  self : Iv2sls,
  y_name~ : String = "y",
  alpha~ : Double = default_alpha,
) -> Json raise RegError {
  let first_stage : Array[Json] = self.first_stage.map(fs => {
    "variable": Json::string(fs.variable),
    "rsquared": Json::number(fs.rsquared),
    "fvalue": Json::number(fs.fvalue),
    "f_pvalue": Json::number(fs.f_pvalue),
    "df_num": Json::number(fs.df_num),
    "df_den": Json::number(fs.df_den),
    "weak_instruments": Json::boolean(fs.is_weak()),
  })
  {
    "dependent": Json::string(y_name),
    "method": Json::string("2SLS"),
    "nobs": Json::number(self.nobs.to_double()),
    "covariance": Json::string("nonrobust"),
    "alpha": Json::number(alpha),
    "coefficients": json_coefficients(self.coefficient_rows(alpha)),
    "rsquared": Json::number(self.rsquared()),
    "first_stage": Json::array(first_stage),
  }
}
