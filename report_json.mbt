///|
fn json_coefficients(coefficients : Array[Coefficient]) -> Json {
  Json::array(
    coefficients.map(c => {
      "name": Json::string(c.name),
      "coef": Json::number(c.estimate),
      "std_err": json_number_or_null(c.se),
      "stat": json_number_or_null(c.stat),
      "pvalue": json_number_or_null(c.pvalue),
      "ci_low": json_number_or_null(c.lower),
      "ci_high": json_number_or_null(c.upper),
    }),
  )
}

///|
fn json_number_or_null(value : Double) -> Json {
  if value.is_nan() || value.is_inf() {
    Json::null()
  } else {
    Json::number(value)
  }
}

///|
fn finding_to_json(f : Finding) -> Json {
  {
    "test": Json::string(f.name),
    "statistic": Json::string(f.statistic),
    "pvalue": json_number_or_null(f.pvalue),
    "flagged": Json::boolean(f.flagged),
    "advice": Json::string(f.conclusion()),
  }
}

///|
fn chow_to_json(result : ChowTest, sort_name : String?) -> Json {
  {
    "split": Json::number(result.split.to_double()),
    "sort_by": sort_name.map(Json::string).unwrap_or(Json::null()),
    "fvalue": Json::number(result.fvalue),
    "df1": Json::number(result.df1),
    "df2": Json::number(result.df2),
    "pvalue": Json::number(result.pvalue),
  }
}

///|
/// Returns the same OLS summary and diagnostics as a `Json` object.
///
/// Accepts `cov` (default `NonRobust`), `y_name` (default `"y"`), `gq_sort`,
/// `bg_lags`, `chow_break`, `chow_sort`, and `alpha` (default `0.05`).
/// Undefined fit statistics are encoded as JSON `null`.
/// Raises `RegError::Shape` unless `0 < alpha < 1`, or `RegError` from a
/// requested Chow test.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1,1\n2.1,2\n2.9,3\n4.2,4\n4.8,5\n6.3,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   assert_true(m.to_json().stringify().contains("\"dependent\""))
/// }
/// ```
pub fn Ols::to_json(
  self : Ols,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  gq_sort? : Int32,
  bg_lags? : Int32,
  chow_break? : Int32,
  chow_sort? : Int32,
  alpha~ : Double = default_alpha,
) -> Json raise RegError {
  let (findings, gq_result, chow) = self.report_findings(
    cov,
    alpha,
    gq_sort?,
    bg_lags?,
    chow_break?,
    chow_sort?,
  )
  let diags = findings.map(finding_to_json)
  let report : Map[String, Json] = {
    "dependent": Json::string(y_name),
    "nobs": Json::number(self.nobs.to_double()),
    "covariance": Json::string(cov.label()),
    "alpha": Json::number(alpha),
    "coefficients": json_coefficients(self.coefficient_rows(cov, alpha)),
    "rsquared": json_number_or_null(self.rsquared()),
    "rsquared_adj": json_number_or_null(self.rsquared_adj()),
    "fvalue": json_number_or_null(self.fvalue(cov)),
    "f_pvalue": json_number_or_null(self.f_pvalue(cov)),
    "llf": json_number_or_null(self.llf()),
    "aic": json_number_or_null(self.aic()),
    "bic": json_number_or_null(self.bic()),
    "durbin_watson": json_number_or_null(self.durbin_watson()),
    "condition_number": json_number_or_null(self.condition_number()),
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
  if chow is Some(result) {
    report["chow"] = chow_to_json(result, chow_sort.map(i => self.names[i]))
  }
  Json::object(report)
}

///|
/// Weighted coefficient and fit summary as a `Json` object.
///
/// Accepts `cov` (default `NonRobust`), `y_name` (default `"y"`), and `alpha`
/// (default `0.05`). Undefined fit statistics are encoded as JSON `null`.
/// Raises `RegError::Shape` unless `0 < alpha < 1`.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x,w\n2,1,1\n4,2,2\n6,3,1\n8,4,2\n")
///   let (m, _) = @regdiag.Wls::from_frame(df, "y", ["x"], "w")
///   assert_true(m.to_json().stringify().contains("\"WLS\""))
/// }
/// ```
pub fn Wls::to_json(
  self : Wls,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  alpha~ : Double = default_alpha,
) -> Json raise RegError {
  {
    "dependent": Json::string(y_name),
    "method": Json::string("WLS"),
    "weight_variable": Json::string(self.weight_name),
    "nobs": Json::number(self.nobs.to_double()),
    "covariance": Json::string(cov.label()),
    "alpha": Json::number(alpha),
    "coefficients": json_coefficients(self.coefficient_rows(cov, alpha)),
    "rsquared": json_number_or_null(self.rsquared()),
    "rsquared_adj": json_number_or_null(self.rsquared_adj()),
    "fvalue": json_number_or_null(self.fvalue(cov)),
    "f_pvalue": json_number_or_null(self.f_pvalue(cov)),
  }
}

///|
fn first_stage_to_json(fs : FirstStage) -> Json {
  {
    "variable": Json::string(fs.variable),
    "rsquared": Json::number(fs.rsquared),
    "fvalue": Json::number(fs.fvalue),
    "f_pvalue": Json::number(fs.f_pvalue),
    "df_num": Json::number(fs.df_num),
    "df_den": Json::number(fs.df_den),
    "weak_instruments": Json::boolean(fs.is_weak()),
  }
}

///|
/// Two-stage least-squares coefficient and first-stage report as a `Json`
/// object.
///
/// Accepts `y_name` (default `"y"`) and `alpha` (default `0.05`).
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
///   assert_true(m.to_json().stringify().contains("\"2SLS\""))
/// }
/// ```
pub fn Iv2sls::to_json(
  self : Iv2sls,
  cov~ : CovType = NonRobust,
  y_name~ : String = "y",
  alpha~ : Double = default_alpha,
) -> Json raise RegError {
  let first_stage = self.first_stage.map(first_stage_to_json)
  {
    "dependent": Json::string(y_name),
    "method": Json::string("2SLS"),
    "nobs": Json::number(self.nobs.to_double()),
    "covariance": Json::string(cov.label()),
    "alpha": Json::number(alpha),
    "coefficients": json_coefficients(self.coefficient_rows(alpha, cov)),
    "rsquared": Json::number(self.rsquared()),
    "first_stage": Json::array(first_stage),
  }
}
