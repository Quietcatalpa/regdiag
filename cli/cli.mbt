// Command-line front end. `run` takes the arguments and a file reader and
// returns the text to print, so it is tested without a file system.

///|
pub(all) suberror CliError {
  Usage(String)
}

///|
/// A readable message for errors raised while building or fitting a model.
fn model_error(e : Error) -> String {
  match e {
    @data.UnknownColumn(name) => "no column named \{name}"
    @regdiag.Collinear(name) =>
      "\{name} is an exact linear combination of the other regressors (perfect collinearity); drop it"
    @regdiag.TooFewObservations(nobs~, k~) =>
      "only \{nobs} complete observations for \{k} coefficients"
    @regdiag.Shape(msg) => msg
    @regdiag.WeightLength(expected~, actual~) =>
      "expected \{expected} weights, got \{actual}"
    _ => "the model could not be fitted"
  }
}

///|
/// Runs the command; `argv` excludes the program name.
pub fn run(
  argv : Array[String],
  read_file : (String) -> String raise,
) -> String raise CliError {
  guard scan_args(argv) is Options(opts, json~, no_intercept~) else {
    return usage
  }
  let request = prepare_request(opts, json~, no_intercept~)
  let frame = read_frame(request.path, read_file)
  try {
    match request.model {
      Ols(raw_robust~, gq_sort~, bg_lags~, chow_break~, chow_sort~) =>
        run_ols(
          request, frame, raw_robust, gq_sort, bg_lags, chow_break, chow_sort,
        )
      Wls(weight_name~, raw_robust~) =>
        run_wls(request, frame, weight_name, raw_robust)
      Iv(endogenous_names~, raw_instruments~) =>
        run_iv(request, frame, endogenous_names, raw_instruments)
    }
  } catch {
    Usage(msg) => raise Usage(msg)
    e => raise Usage(model_error(e))
  }
}
