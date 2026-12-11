///|
pub let usage : String =
  #|usage: regdiag --data FILE.csv --y NAME --x NAME,NAME,...
  #|               [--robust hc0|hc1|hc2|hc3|hac] [--hac-lags N]
  #|               [--alpha A] [--no-intercept] [--json]
  #|               [--weights VAR]   (WLS)
  #|               [--gq-sort VAR] [--bg-lags N]   (OLS only)
  #|               [--endog NAME,... --instruments NAME,...]   (2SLS)
  #|
  #|Fits OLS, WLS or 2SLS and prints an EViews-style report.
  #|--alpha A sets the significance level and 1 - A confidence level (default 0.05).
  #|--robust selects HC or HAC (Newey-West) standard errors for OLS or WLS.
  #|--hac-lags N requires --robust hac and 0 <= N < complete observations.
  #|Without --hac-lags, HAC uses floor(4 * (n/100)^(2/9)).
  #|--weights VAR uses a column of finite, strictly positive WLS weights.
  #|--gq-sort VAR uses a variable from --x.
  #|--bg-lags N takes a positive integer.
  #|Cells that are empty or NA, N/A, NaN, ., NULL are missing; rows with a
  #|missing value in any model variable are dropped and reported.

///|
fn list(s : String) -> Array[String] {
  s
  .split(",")
  .map(v => v.trim().to_owned())
  .filter(v => v.length() > 0)
  .collect()
}

///|
fn parse_alpha(arg : String) -> Double raise CliError {
  let msg = "--alpha requires a number in (0, 1), got \"\{arg}\""
  let alpha = @string.parse_double(arg) catch { _ => raise Usage(msg) }
  if !(alpha > 0.0 && alpha < 1.0) {
    raise Usage(msg)
  }
  alpha
}

///|
priv enum ScannedArgs {
  Help
  Options(Map[String, String], json~ : Bool, no_intercept~ : Bool)
}

///|
priv enum OutputFormat {
  Text
  Json
}

///|
priv enum ModelRequest {
  Ols(raw_robust~ : String?, gq_sort~ : Int32?, bg_lags~ : Int32?)
  Wls(weight_name~ : String, raw_robust~ : String?)
  Iv(endogenous_names~ : Array[String], raw_instruments~ : String?)
}

///|
priv struct Request {
  path : String
  y : String
  xs : Array[String]
  intercept : Bool
  alpha : Double?
  hac_lags : UInt32?
  format : OutputFormat
  model : ModelRequest
}

///|
fn scan_args(argv : Array[String]) -> ScannedArgs raise CliError {
  let opts : Map[String, String] = Map([])
  let mut json = false
  let mut no_intercept = false
  let mut i = 0
  while i < argv.length() {
    let a = argv[i]
    match a {
      "--help" | "-h" => return Help
      "--json" => {
        json = true
        i = i + 1
      }
      "--no-intercept" => {
        no_intercept = true
        i = i + 1
      }
      _ => {
        if a == "--weights" &&
          (
            i + 1 >= argv.length() ||
            argv[i + 1].trim().length() == 0 ||
            argv[i + 1].has_prefix("--")
          ) {
          raise Usage("--weights requires a column name")
        }
        if a == "--alpha" &&
          (i + 1 >= argv.length() || argv[i + 1].has_prefix("--")) {
          raise Usage("--alpha requires a number in (0, 1)")
        }
        if a == "--hac-lags" &&
          (i + 1 >= argv.length() || argv[i + 1].has_prefix("--")) {
          raise Usage("--hac-lags requires a nonnegative integer")
        }
        if !a.has_prefix("--") || i + 1 >= argv.length() {
          raise Usage("unexpected argument \"\{a}\"\n" + usage)
        }
        opts[a.clamped_view(start=2).to_owned()] = argv[i + 1]
        i = i + 2
      }
    }
  }
  Options(opts, json~, no_intercept~)
}

///|
fn required_option(value : String?, name : String) -> String raise CliError {
  match value {
    Some(v) => v
    None => raise Usage("--\{name} is required\n" + usage)
  }
}

///|
fn prepare_request(
  opts : Map[String, String],
  json~ : Bool,
  no_intercept~ : Bool,
) -> Request raise CliError {
  let path = required_option(opts.get("data"), "data")
  let y = required_option(opts.get("y"), "y")
  let xs = list(required_option(opts.get("x"), "x"))
  let intercept = !no_intercept
  let alpha = match opts.get("alpha") {
    Some(arg) => Some(parse_alpha(arg))
    None => None
  }
  let model = prepare_model(opts, xs, intercept)
  let hac_lags = parse_hac_lags(opts.get("hac-lags"), opts.get("robust"))
  let format = if json { OutputFormat::Json } else { OutputFormat::Text }
  { path, y, xs, intercept, alpha, hac_lags, format, model, }
}

///|
fn parse_hac_lags(arg : String?, robust : String?) -> UInt32? raise CliError {
  guard arg is Some(value) else { return None }
  if robust.map(s => s.to_lower()) != Some("hac") {
    raise Usage("--hac-lags requires --robust hac")
  }
  let msg = "--hac-lags requires a nonnegative integer, got \"\{value}\""
  let lags = @string.parse_int(value[:], radix=10) catch {
    _ => raise Usage(msg)
  }
  if lags < 0 || value.contains("_") {
    raise Usage(msg)
  }
  Some(lags.reinterpret_as_uint())
}

///|
fn prepare_model(
  opts : Map[String, String],
  xs : Array[String],
  intercept : Bool,
) -> ModelRequest raise CliError {
  let weights = opts.get("weights")
  let endog = opts.get("endog")
  let raw_instruments = opts.get("instruments")
  let raw_robust = opts.get("robust")
  let sort_var = opts.get("gq-sort")
  let lag_arg = opts.get("bg-lags")
  if weights is Some(_) && (endog is Some(_) || raw_instruments is Some(_)) {
    raise Usage("--weights cannot be combined with --endog or --instruments")
  }
  if (weights is Some(_) || endog is Some(_)) &&
    (sort_var is Some(_) || lag_arg is Some(_)) {
    raise Usage("--gq-sort and --bg-lags are only supported for OLS")
  }
  if weights is Some(weight_name) {
    return Wls(weight_name~, raw_robust~)
  }
  if endog is Some(names) {
    if raw_robust is Some(_) {
      raise Usage("--robust is not supported for 2SLS")
    }
    return Iv(endogenous_names=list(names), raw_instruments~)
  }
  let gq_sort = match sort_var {
    Some(name) => {
      guard xs.search(name) is Some(j) else {
        raise Usage("--gq-sort variable \"\{name}\" must be listed in --x")
      }
      Some(j + (if intercept { 1 } else { 0 }))
    }
    None => None
  }
  let bg_lags = match lag_arg {
    Some(arg) => {
      let msg = "--bg-lags requires a positive integer, got \"\{arg}\""
      let lags = @string.parse_int(arg[:], radix=10) catch {
        _ => raise Usage(msg)
      }
      if lags < 1 || arg.contains("_") {
        raise Usage(msg)
      }
      Some(lags)
    }
    None => None
  }
  Ols(raw_robust~, gq_sort~, bg_lags~)
}
