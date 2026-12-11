// Command-line front end. `run` takes the arguments and a file reader and
// returns the text to print, so it is tested without a file system.

///|
/// Errors raised while parsing CLI arguments, reading data, or fitting a model.
pub(all) suberror CliError {
  /// Invalid command-line flags, missing data, or an unestimable model.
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
/// Runs the `regdiag` command-line interface and returns the formatted report.
///
/// `argv` contains the command-line arguments excluding the program name.
/// `read_file` loads the CSV text for the path passed to `--data`.
/// Returns `@cli.usage` when `--help` or `-h` is given.
/// Raises `CliError::Usage` when options are missing or invalid, the CSV cannot
/// be read or parsed, or the requested model fails to estimate.
///
/// ```mbt check
/// test {
///   let csv = "y,x\n2,1\n4,2\n6,3\n8,4\n"
///   let report = @cli.run(
///     ["--data", "in.csv", "--y", "y", "--x", "x", "--json"],
///     _ => csv,
///   )
///   assert_true(report.contains("\"dependent\": \"y\""))
/// }
/// ```
pub fn run(
  argv : Array[String],
  read_file : (String) -> String raise,
) -> String raise CliError {
  guard scan_args(argv) is Options(opts, json~, no_intercept~) else {
    return usage
  }
  let request = prepare_request(opts, json~, no_intercept~)
  let frame = read_frame(request, read_file)
  try {
    match request.model {
      Ols(raw_robust~, gq_sort~, bg_lags~, chow_break~, chow_sort~) =>
        run_ols(
          request, frame, raw_robust, gq_sort, bg_lags, chow_break, chow_sort,
        )
      Wls(weight_name~, raw_robust~) =>
        run_wls(request, frame, weight_name, raw_robust)
      Iv(endogenous_names~, instruments~) =>
        run_iv(request, frame, endogenous_names, instruments)
    }
  } catch {
    Usage(msg) => raise Usage(msg)
    e => raise Usage(model_error(e))
  }
}
