///|
/// One diagnostic with its verdict.
pub struct Finding {
  name : String
  statistic : String
  pvalue : Double
  /// True when the test flags a problem at the requested significance level
  /// or crosses a diagnostic-specific cutoff.
  flagged : Bool
  /// Guidance about a flagged result, or the Ramsey RESET or Chow verdict.
  advice : String
}

///|
let reset_name : String = "Ramsey RESET"

///|
let chow_name : String = "Chow"

///|
fn Finding::conclusion(self : Finding) -> String {
  if self.flagged || self.name == reset_name || self.name == chow_name {
    self.advice
  } else {
    ""
  }
}

///|
fn unavailable_finding(name : String, e : RegError) -> Finding {
  let reason = match e {
    Collinear(name) => "\{name} is collinear in the test regression"
    e => "\{e}"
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
///
/// `cov` controls robust advice text; `rows` maps fitted indices to original
/// 0-based row numbers (such as `CompleteCases::kept`); `gq_sort` runs an
/// increasing Goldfeld-Quandt test on the given zero-based design column
/// (including any intercept); `bg_lags` overrides the default `min(10, n / 5)`
/// lags. Requested Goldfeld-Quandt or Breusch-Godfrey tests that cannot be
/// estimated are reported as unavailable. `chow_break` requests a Chow test
/// after that many fitted observations, and `chow_sort` optionally orders them
/// by a zero-based design column (requiring `chow_break`). Errors from the
/// requested Chow test are propagated. `alpha` sets the p-value thresholds and
/// DW bounds (default `0.05`). Raises `RegError::Shape` unless `0 < alpha < 1`,
/// or `RegError` from a requested Chow test.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv(
///     "y,x\n1,1\n2.1,2\n2.9,3\n4.2,4\n4.8,5\n6.3,6\n6.9,7\n8.1,8\n",
///   )
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let findings = m.diagnose()
///   assert_true(findings.any(f => f.name == "Jarque-Bera"))
/// }
/// ```
pub fn Ols::diagnose(
  self : Ols,
  cov~ : CovType = NonRobust,
  rows? : Array[Int32],
  gq_sort? : Int32,
  bg_lags? : Int32,
  chow_break? : Int32,
  chow_sort? : Int32,
  alpha~ : Double = default_alpha,
) -> Array[Finding] raise RegError {
  self.report_findings(
    cov,
    alpha,
    rows?,
    gq_sort?,
    bg_lags?,
    chow_break?,
    chow_sort?,
  ).0
}

///|
fn Ols::report_findings(
  self : Ols,
  cov : CovType,
  alpha : Double,
  rows? : Array[Int32],
  gq_sort? : Int32,
  bg_lags? : Int32,
  chow_break? : Int32,
  chow_sort? : Int32,
) -> (Array[Finding], GqTest?, ChowTest?) raise RegError {
  validate_alpha(alpha)
  let chow = match chow_break {
    Some(split) => Some(self.chow(split~, sort_by?=chow_sort))
    None => {
      if chow_sort is Some(_) {
        raise Shape("chow_sort requires chow_break")
      }
      None
    }
  }
  let level = percentage(alpha)
  let out : Array[Finding] = []
  self.append_bp_and_white(out, cov, alpha)
  let gq_result = self.append_gq_finding(out, cov, alpha, gq_sort)
  if chow is Some(result) {
    out.push(
      chow_finding(result, chow_sort.map(i => self.names[i]), alpha, level),
    )
  }
  self.append_serial_correlation(out, cov, alpha, level, bg_lags)
  self.append_reset_finding(out, alpha, level)
  out.push(self.jarque_bera_finding(alpha))
  self.append_vif_finding(out)
  out.push(self.cooks_finding(rows))
  (out, gq_result, chow)
}

///|
fn chow_finding(
  result : ChowTest,
  sort_name : String?,
  alpha : Double,
  level : String,
) -> Finding {
  let ordering = match sort_name {
    Some(name) => ", sorted by \{name}"
    None => ""
  }
  let flagged = result.pvalue < alpha
  {
    name: chow_name,
    statistic: format_f_statistic(result.fvalue, result.df1, result.df2) +
    ", break after \{result.split} observations" +
    ordering,
    pvalue: result.pvalue,
    flagged,
    advice: if flagged {
      "reject equality of the coefficients across the break at the \{level} level"
    } else {
      "fail to reject equality of the coefficients across the break at the \{level} level"
    },
  }
}

///|
fn Ols::append_bp_and_white(
  self : Ols,
  out : Array[Finding],
  cov : CovType,
  alpha : Double,
) -> Unit {
  let robust_note = if cov.uses_t() {
    "use robust standard errors (--robust hc3)"
  } else {
    "robust \{cov.label()} standard errors are already in use"
  }
  guard self.has_intercept && self.k > 1 else { return }
  let bp = self.breusch_pagan()
  out.push({
    name: "Breusch-Pagan (Koenker)",
    statistic: "LM = \{fmt_fixed(bp.lm, test_stat_digits)}, df = \{fmt_fixed(bp.lm_df, degrees_of_freedom_digits)}",
    pvalue: bp.lm_pvalue,
    flagged: bp.lm_pvalue < alpha,
    advice: "heteroskedasticity: " + robust_note,
  })
  let white = self.white() catch {
    e => {
      out.push(unavailable_finding("White", e))
      return
    }
  }
  out.push({
    name: "White",
    statistic: "LM = \{fmt_fixed(white.lm, test_stat_digits)}, df = \{fmt_fixed(white.lm_df, degrees_of_freedom_digits)}",
    pvalue: white.lm_pvalue,
    flagged: white.lm_pvalue < alpha,
    advice: "heteroskedasticity (or misspecification): " + robust_note,
  })
}

///|
fn Ols::append_gq_finding(
  self : Ols,
  out : Array[Finding],
  cov : CovType,
  alpha : Double,
  gq_sort : Int32?,
) -> GqTest? {
  guard gq_sort is Some(column) else { return None }
  let variable = self.names.get(column).unwrap_or("column \{column}")
  let name = gq_name_prefix + variable + ")"
  let gq = self.goldfeld_quandt(sort_by=column) catch {
    e => {
      out.push(unavailable_finding(name, e))
      return None
    }
  }
  let recommendation = if cov.uses_t() {
    "Use robust standard errors (--robust hc3) or consider WLS."
  } else {
    "The model already uses robust \{cov.label()} standard errors. Consider WLS."
  }
  out.push({
    name,
    statistic: format_f_statistic(gq.fvalue, gq.df1, gq.df2),
    pvalue: gq.pvalue,
    flagged: gq.pvalue < alpha,
    advice: "residual variance increases with \{variable}, indicating heteroskedasticity. " +
    recommendation,
  })
  Some(gq)
}

///|
fn Ols::append_serial_correlation(
  self : Ols,
  out : Array[Finding],
  cov : CovType,
  alpha : Double,
  level : String,
  bg_lags : Int32?,
) -> Unit raise RegError {
  let n = self.nobs
  let hac_note = match cov {
    HAC(maxlags~) if maxlags > 0 =>
      Some("\{cov.label()} standard errors are already in use")
    _ => None
  }
  let dw_min_residual_df = 3
  if self.has_intercept && self.k > 1 && n - self.k >= dw_min_residual_df {
    let dw = self.durbin_watson_test(alpha~)
    let dw_stat_digits = 4
    out.push({
      name: "Durbin-Watson",
      statistic: "d = \{fmt_fixed(dw.statistic, dw_stat_digits)}, \{level} bounds " +
      "\{fmt_fixed(dw.lower, test_stat_digits)} / \{fmt_fixed(dw.upper, test_stat_digits)}",
      pvalue: @double.not_a_number,
      flagged: dw.decision == "positive autocorrelation",
      advice: "positive first-order autocorrelation: " +
      hac_note.unwrap_or(
        "standard errors are likely too small, use HAC standard errors (--robust hac)",
      ),
    })
  }
  // Default BG uses min(10, n / 5). It needs at least one lag.
  let bg_min_default_observations = 5
  if bg_lags is Some(_) || n >= bg_min_default_observations {
    try self.breusch_godfrey(nlags?=bg_lags) catch {
      e =>
        if bg_lags is Some(lags) {
          out.push(unavailable_finding("Breusch-Godfrey (\{lags} lags)", e))
        }
    } noraise {
      bg =>
        out.push({
          name: "Breusch-Godfrey (\{fmt_fixed(bg.lm_df, degrees_of_freedom_digits)} lags)",
          statistic: "LM = \{fmt_fixed(bg.lm, test_stat_digits)}" +
          (if bg_lags is Some(lags) { ", lags = \{lags}" } else { "" }),
          pvalue: bg.lm_pvalue,
          flagged: bg.lm_pvalue < alpha,
          advice: "residual autocorrelation: " +
          hac_note.unwrap_or(
            "consider lagged variables or HAC standard errors (--robust hac)",
          ),
        })
    }
  }
}

///|
fn Ols::append_reset_finding(
  self : Ols,
  out : Array[Finding],
  alpha : Double,
  level : String,
) -> Unit {
  let reset = self.ramsey_reset() catch { _ => return }
  let (df_num, df_den) = reset.f_df
  let flagged = reset.f_pvalue < alpha
  out.push({
    name: reset_name,
    statistic: format_f_statistic(reset.fvalue, df_num, df_den),
    pvalue: reset.f_pvalue,
    flagged,
    advice: if flagged {
      "reject the specified functional form at the \{level} level; check for omitted nonlinear terms"
    } else {
      "fail to reject the specified functional form at the \{level} level"
    },
  })
}

///|
fn Ols::jarque_bera_finding(self : Ols, alpha : Double) -> Finding {
  let jb = self.jarque_bera()
  {
    name: "Jarque-Bera",
    statistic: "JB = \{fmt_fixed(jb.statistic, test_stat_digits)}, skew = \{fmt_fixed(jb.skew, test_stat_digits)}, kurtosis = \{fmt_fixed(jb.kurtosis, test_stat_digits)}",
    pvalue: jb.pvalue,
    flagged: jb.pvalue < alpha,
    advice: "residuals are not normal: small-sample t/F p-values are approximate",
  }
}

///|
fn Ols::append_vif_finding(self : Ols, out : Array[Finding]) -> Unit {
  let vif_cutoff = 10.0 // Rule of thumb for strong collinearity.
  let vif_digits = 2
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
        statistic: "\{fmt_fixed(vif[worst], vif_digits)} (\{self.names[worst]})",
        pvalue: @double.not_a_number,
        flagged: vif[worst] > vif_cutoff,
        advice: "strong collinearity: coefficients of collinear regressors are imprecise",
      })
    }
  }
}

///|
let cooks_cutoff_numerator : Int32 = 4

///|
fn Ols::cooks_screen(self : Ols) -> (Int32, Array[Int32]) {
  let n = self.nobs
  let residual_sd = self.scale().sqrt()
  let k = self.k.to_double()
  let cut = cooks_cutoff_numerator.to_double() / n.to_double()
  let cooks_display_limit = 8
  let mut count = 0
  let listed : Array[Int32] = []
  for i in 0..<n {
    let h = self.leverage[i]
    let t = internal_studentized_residual(self.resid[i], h, residual_sd)
    if cooks_distance_from_internal(t, h, k) > cut {
      count = count + 1
      if listed.length() < cooks_display_limit {
        listed.push(i)
      }
    }
  }
  (count, listed)
}

///|
fn Ols::cooks_finding(self : Ols, rows : Array[Int32]?) -> Finding {
  let (count, listed) = self.cooks_screen()
  let truncated = count > listed.length()
  let row_text = listed
    .map(i => {
      match rows {
        Some(r) => (r[i] + 1).to_string()
        None => (i + 1).to_string()
      }
    })
    .join(", ")
  {
    name: "Cook's distance > \{cooks_cutoff_numerator}/n",
    statistic: "\{count} observations" +
    (if count > 0 {
      ": \{row_text}\{if truncated { ", ..." } else { "" }}"
    } else {
      ""
    }),
    pvalue: @double.not_a_number,
    flagged: count > 0,
    advice: "influential observations: check them for errors and compare the estimates without them",
  }
}
