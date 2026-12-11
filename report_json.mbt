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
fn finding_to_json(f : Finding) -> Json {
  {
    "test": Json::string(f.name),
    "statistic": Json::string(f.statistic),
    "pvalue": if f.pvalue.is_nan() {
      Json::null()
    } else {
      Json::number(f.pvalue)
    },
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
/// The same content as `summary` as a JSON value.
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
  if chow is Some(result) {
    report["chow"] = chow_to_json(result, chow_sort.map(i => self.names[i]))
  }
  Json::object(report)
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
    "coefficients": json_coefficients(self.coefficient_rows(cov, alpha)),
    "rsquared": statistic(self.rsquared()),
    "rsquared_adj": statistic(self.rsquared_adj()),
    "fvalue": statistic(self.fvalue(cov)),
    "f_pvalue": statistic(self.f_pvalue(cov)),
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
/// Two-stage least-squares coefficient and first-stage report as JSON.
pub fn Iv2sls::to_json(
  self : Iv2sls,
  y_name~ : String = "y",
  alpha~ : Double = default_alpha,
) -> Json raise RegError {
  let first_stage = self.first_stage.map(first_stage_to_json)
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
