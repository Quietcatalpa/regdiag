///|
const JSON_INDENT = 2

///|
fn parse_covariance(raw_robust : String?) -> @regdiag.CovType raise CliError {
  match raw_robust.map(s => s.to_lower()) {
    None => NonRobust
    Some("hc0") => HC0
    Some("hc1") => HC1
    Some("hc2") => HC2
    Some("hc3") => HC3
    Some(other) =>
      raise Usage("unknown --robust \{other}; use hc0, hc1, hc2 or hc3")
  }
}

///|
fn run_ols(
  request : Request,
  frame : @data.DataFrame,
  raw_robust : String?,
  gq_sort : Int32?,
  bg_lags : Int32?,
) -> String raise {
  let { y, xs, intercept, alpha, format, .. } = request
  let cov = parse_covariance(raw_robust)
  let (m, cc) = @regdiag.Ols::from_frame(frame, y, xs, intercept~)
  if bg_lags is Some(lags) {
    let max_lags = m.nobs - m.k - (1 - m.k_constant()) - 1
    if lags > max_lags {
      raise Usage(
        "--bg-lags \{lags} is too large for this model (maximum \{max_lags})",
      )
    }
  }
  match format {
    Json =>
      m
      .to_json(cov~, y_name=y, gq_sort?, bg_lags?, alpha?)
      .stringify(indent=JSON_INDENT)
    Text =>
      m.summary(
        cov~,
        y_name=y,
        missing_note=cc.summary(),
        rows=cc.kept,
        gq_sort?,
        bg_lags?,
        alpha?,
      )
  }
}

///|
fn run_wls(
  request : Request,
  frame : @data.DataFrame,
  weight_name : String,
  raw_robust : String?,
) -> String raise {
  let { y, xs, intercept, alpha, format, .. } = request
  let cov = parse_covariance(raw_robust)
  let (m, cc) = @regdiag.Wls::from_frame(frame, y, xs, weight_name, intercept~) catch {
    @regdiag.InvalidWeight(row~) =>
      raise Usage(
        "--weights \{weight_name}: weight at data row \{row + 1} must be finite and strictly positive",
      )
    e => raise e
  }
  match format {
    Json => m.to_json(cov~, y_name=y, alpha?).stringify(indent=JSON_INDENT)
    Text => m.summary(cov~, y_name=y, missing_note=cc.summary(), alpha?)
  }
}

///|
fn run_iv(
  request : Request,
  frame : @data.DataFrame,
  endogenous_names : Array[String],
  raw_instruments : String?,
) -> String raise {
  let { y, xs, intercept, alpha, format, .. } = request
  let instruments = list(required_option(raw_instruments, "instruments"))
  let (m, cc) = @regdiag.Iv2sls::from_frame(
    frame,
    y,
    exog=xs,
    endog=endogenous_names,
    instruments~,
    intercept~,
  )
  match format {
    Json => m.to_json(y_name=y, alpha?).stringify(indent=JSON_INDENT)
    Text => m.summary(y_name=y, missing_note=cc.summary(), alpha?)
  }
}
