///|
const JSON_INDENT = 2

///|
priv enum CovarianceRequest {
  Fixed(@regdiag.CovType)
  Hac(UInt32?)
}

///|
fn parse_covariance(
  raw_robust : String?,
  hac_lags : UInt32?,
) -> CovarianceRequest raise CliError {
  match raw_robust.map(s => s.to_lower()) {
    None => Fixed(NonRobust)
    Some("hc0") => Fixed(HC0)
    Some("hc1") => Fixed(HC1)
    Some("hc2") => Fixed(HC2)
    Some("hc3") => Fixed(HC3)
    Some("hac") => Hac(hac_lags)
    Some(other) =>
      raise Usage("unknown --robust \{other}; use hc0, hc1, hc2, hc3 or hac")
  }
}

///|
fn CovarianceRequest::resolve(
  self : CovarianceRequest,
  nobs : Int32,
) -> @regdiag.CovType raise CliError {
  match self {
    Fixed(cov) => cov
    Hac(Some(lags)) => {
      if lags >= nobs.reinterpret_as_uint() {
        raise Usage(
          "--hac-lags \{lags} is too large for this model (maximum \{nobs - 1})",
        )
      }
      HAC(maxlags=lags)
    }
    Hac(None) => {
      // Same rule as statsmodels.stats.sandwich_covariance.cov_hac, clamped to < nobs.
      let raw_lags = (4.0 * @math.pow(nobs.to_double() / 100.0, 2.0 / 9.0))
        .floor()
        .to_int()
      let cap = if nobs > 1 { nobs - 1 } else { 0 }
      let lags = if raw_lags < cap { raw_lags } else { cap }
      HAC(maxlags=lags.reinterpret_as_uint())
    }
  }
}

///|
fn run_ols(
  request : Request,
  frame : @data.DataFrame,
  gq_sort : Int32?,
  bg_lags : Int32?,
  chow_break : Int32?,
  chow_sort : Int32?,
) -> String raise {
  let { y, xs, intercept, alpha, format, .. } = request
  let covariance = parse_covariance(request.raw_robust, request.hac_lags)
  let (m, cc) = @regdiag.Ols::from_frame(frame, y, xs, intercept~)
  let cov = covariance.resolve(m.nobs)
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
      .to_json(
        cov~,
        y_name=y,
        gq_sort?,
        bg_lags?,
        chow_break?,
        chow_sort?,
        alpha?,
      )
      .stringify(indent=JSON_INDENT)
    Text =>
      m.summary(
        cov~,
        y_name=y,
        missing_note=cc.summary(),
        rows=cc.kept,
        gq_sort?,
        bg_lags?,
        chow_break?,
        chow_sort?,
        alpha?,
      )
  }
}

///|
fn run_wls(
  request : Request,
  frame : @data.DataFrame,
  weight_name : String,
) -> String raise {
  let { y, xs, intercept, alpha, format, .. } = request
  let covariance = parse_covariance(request.raw_robust, request.hac_lags)
  let (m, cc) = @regdiag.Wls::from_frame(frame, y, xs, weight_name, intercept~) catch {
    @regdiag.InvalidWeight(row~) =>
      raise Usage(
        "--weights \{weight_name}: weight at data row \{row + 1} must be finite and strictly positive",
      )
    e => raise e
  }
  let cov = covariance.resolve(m.nobs)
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
  instrument_option : Array[String]?,
) -> String raise {
  let { y, xs, intercept, alpha, format, .. } = request
  let covariance = parse_covariance(request.raw_robust, request.hac_lags)
  let instruments = required_option(instrument_option, "instruments")
  let (m, cc) = @regdiag.Iv2sls::from_frame(
    frame,
    y,
    exog=xs,
    endog=endogenous_names,
    instruments~,
    intercept~,
  )
  let cov = covariance.resolve(m.nobs)
  match format {
    Json => m.to_json(cov~, y_name=y, alpha?).stringify(indent=JSON_INDENT)
    Text => m.summary(cov~, y_name=y, missing_note=cc.summary(), alpha?)
  }
}
