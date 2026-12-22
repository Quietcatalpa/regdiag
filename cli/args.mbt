///|
/// Command-line usage and option summary printed by `--help` and error messages.
///
/// ```mbt check
/// test {
///   assert_true(@cli.usage.contains("usage: regdiag"))
/// }
/// ```
pub let usage : String =
  #|usage: regdiag --data FILE.csv --y NAME --x NAME,NAME,...
  #|               [--robust hc0|hc1|hc2|hc3|hac] [--hac-lags N]
  #|               [--alpha A] [--no-intercept] [--json] [--na TOKENS]
  #|               [--weights VAR]   (WLS)
  #|               [--gq-sort VAR] [--bg-lags N]   (OLS only)
  #|               [--chow-break N [--chow-sort VAR]]   (OLS only)
  #|               [--endog NAME,... --instruments NAME,...]   (2SLS)
  #|
  #|Fits OLS, WLS or 2SLS and prints an EViews-style report.
  #|--alpha A sets the significance level and 1 - A confidence level (default 0.05).
  #|--robust selects HC or HAC (Newey-West) standard errors for OLS, WLS or 2SLS.
  #|--hac-lags N requires --robust hac and 0 <= N < complete observations.
  #|Without --hac-lags, HAC uses floor(4 * (n/100)^(2/9)).
  #|--weights VAR uses a column of finite, strictly positive WLS weights.
  #|With --endog, --x lists the exogenous regressors and may be omitted.
  #|--gq-sort VAR uses a variable from --x.
  #|--bg-lags N takes a positive integer.
  #|--chow-break N tests for a break after N complete observations.
  #|Each segment must have more observations than coefficients.
  #|--chow-sort VAR orders those observations by a variable from --x.
  #|Cells that are empty or NA, N/A, NaN, ., NULL are missing; rows with a
  #|missing value in any model variable are dropped and reported.
  #|--na TOKENS replaces the default missing markers with a comma-separated list.

///|
fn list(s : String, keep_empty~ : Bool = false) -> Array[String] {
  s
  .split(",")
  .map(v => v.trim().to_owned())
  .filter(v => keep_empty || v.length() > 0)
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
  Ols(
    gq_sort~ : Int32?,
    bg_lags~ : Int32?,
    chow_break~ : Int32?,
    chow_sort~ : Int32?,
  )
  Wls(weight_name~ : String)
  Iv(endogenous_names~ : Array[String], instruments~ : Array[String]?)
}

///|
priv struct Request {
  path : String
  y : String
  xs : Array[String]
  na_values : Array[String]?
  intercept : Bool
  alpha : Double?
  raw_robust : String?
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
        let missing_value = i + 1 >= argv.length() ||
          argv[i + 1].has_prefix("--")
        if a == "--weights" &&
          (missing_value || argv[i + 1].trim().length() == 0) {
          raise Usage("--weights requires a column name")
        }
        if a == "--alpha" && missing_value {
          raise Usage("--alpha requires a number in (0, 1)")
        }
        if a == "--hac-lags" && missing_value {
          raise Usage("--hac-lags requires a nonnegative integer")
        }
        if a == "--chow-break" && missing_value {
          raise Usage("--chow-break requires a positive integer")
        }
        if a == "--chow-sort" && missing_value {
          raise Usage("--chow-sort requires a variable from --x")
        }
        if a == "--na" && (missing_value || argv[i + 1] == "-h") {
          raise Usage("--na requires a comma-separated list of missing markers")
        }
        if !a.has_prefix("--") || i + 1 >= argv.length() {
          raise Usage("unexpected argument \"\{a}\"\n" + usage)
        }
        let key = a.clamped_view(start=2).to_owned()
        guard [
          "data", "y", "x", "na", "alpha", "robust", "hac-lags", "weights", "endog",
          "instruments", "gq-sort", "bg-lags", "chow-break", "chow-sort",
        ].contains(key) else {
          raise Usage("unknown option \{a}")
        }
        if argv[i + 1].has_prefix("--") || argv[i + 1] == "-h" {
          raise Usage("\{a} requires a value")
        }
        opts[key] = argv[i + 1]
        i = i + 2
      }
    }
  }
  Options(opts, json~, no_intercept~)
}

///|
fn[T] required_option(value : T?, name : String) -> T raise CliError {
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
  // A 2SLS model may have endogenous regressors only.
  let xs = match opts.get("x") {
    None if opts.contains("endog") => []
    names => list(required_option(names, "x"))
  }
  let na_values = opts.get("na").map(arg => list(arg, keep_empty=true))
  let intercept = !no_intercept
  let alpha = match opts.get("alpha") {
    Some(arg) => Some(parse_alpha(arg))
    None => None
  }
  let model = prepare_model(opts, xs, intercept)
  let hac_lags = parse_hac_lags(opts.get("hac-lags"), opts.get("robust"))
  let raw_robust = opts.get("robust")
  let format = if json { OutputFormat::Json } else { OutputFormat::Text }
  {
    path,
    y,
    xs,
    na_values,
    intercept,
    alpha,
    raw_robust,
    hac_lags,
    format,
    model,
  }
}

///|
fn Request::csv_columns(self : Request) -> Array[String] {
  let columns = [self.y] + self.xs
  match self.model {
    Ols(..) => columns
    Wls(weight_name~) => columns + [weight_name]
    Iv(endogenous_names~, instruments~) =>
      columns + endogenous_names + instruments.unwrap_or([])
  }
}

///|
fn parse_bounded_int(
  arg : String,
  option~ : String,
  min~ : Int32,
  kind~ : String,
) -> Int32 raise CliError {
  let msg = "\{option} requires \{kind}, got \"\{arg}\""
  let parsed = @string.parse_int(arg[:], radix=10) catch {
    _ => raise Usage(msg)
  }
  if parsed < min || arg.contains("_") {
    raise Usage(msg)
  }
  parsed
}

///|
fn parse_hac_lags(arg : String?, robust : String?) -> UInt32? raise CliError {
  guard arg is Some(value) else { return None }
  if robust.map(s => s.to_lower()) != Some("hac") {
    raise Usage("--hac-lags requires --robust hac")
  }
  let lags = parse_bounded_int(
    value,
    option="--hac-lags",
    min=0,
    kind="a nonnegative integer",
  )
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
  let gq_var = opts.get("gq-sort")
  let lag_arg = opts.get("bg-lags")
  let break_arg = opts.get("chow-break")
  let chow_var = opts.get("chow-sort")
  let is_ols = weights is None && endog is None
  if weights is Some(_) && (endog is Some(_) || raw_instruments is Some(_)) {
    raise Usage("--weights cannot be combined with --endog or --instruments")
  }
  if raw_instruments is Some(_) && endog is None {
    raise Usage("--instruments requires --endog")
  }
  if !is_ols && (gq_var is Some(_) || lag_arg is Some(_)) {
    raise Usage("--gq-sort and --bg-lags are only supported for OLS")
  }
  if !is_ols && (break_arg is Some(_) || chow_var is Some(_)) {
    raise Usage("--chow-break and --chow-sort are only supported for OLS")
  }
  if weights is Some(weight_name) {
    return Wls(weight_name~)
  }
  if endog is Some(names) {
    return Iv(
      endogenous_names=list(names),
      instruments=raw_instruments.map(raw => list(raw)),
    )
  }
  if break_arg is None && chow_var is Some(_) {
    raise Usage("--chow-sort requires --chow-break")
  }
  let gq_sort = parse_sort_column(gq_var, "--gq-sort", xs, intercept)
  let bg_lags = parse_positive_integer(lag_arg, "--bg-lags")
  let chow_break = parse_positive_integer(break_arg, "--chow-break")
  let chow_sort = parse_sort_column(chow_var, "--chow-sort", xs, intercept)
  Ols(gq_sort~, bg_lags~, chow_break~, chow_sort~)
}

///|
fn parse_sort_column(
  value : String?,
  option : String,
  xs : Array[String],
  intercept : Bool,
) -> Int32? raise CliError {
  match value {
    Some(name) => {
      guard xs.search(name) is Some(j) else {
        raise Usage("\{option} variable \"\{name}\" must be listed in --x")
      }
      Some(j + (if intercept { 1 } else { 0 }))
    }
    None => None
  }
}

///|
fn parse_positive_integer(
  value : String?,
  option : String,
) -> Int32? raise CliError {
  guard value is Some(arg) else { return None }
  Some(parse_bounded_int(arg, option~, min=1, kind="a positive integer"))
}
