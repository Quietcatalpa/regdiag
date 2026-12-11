// Command-line front end. `run` takes the arguments and a file reader and
// returns the text to print, so it is tested without a file system.

///|
pub(all) suberror CliError {
  Usage(String)
}

///|
pub let usage : String =
  #|usage: regdiag --data FILE.csv --y NAME --x NAME,NAME,...
  #|               [--robust hc0|hc1|hc2|hc3] [--no-intercept] [--json]
  #|               [--weights VAR]   (WLS)
  #|               [--gq-sort VAR] [--bg-lags N]   (OLS only)
  #|               [--endog NAME,... --instruments NAME,...]   (2SLS)
  #|
  #|Fits OLS, WLS or 2SLS and prints an EViews-style report.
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
fn iv_summary(m : @regdiag.Iv2sls, y : String, note : String) -> String {
  let b = StringBuilder()
  b.write_string("Dependent Variable: \{y}\nMethod: Two-Stage Least Squares\n")
  b.write_string("Included observations: \{m.nobs}\n")
  if note != "" {
    b.write_string("Missing values: \{note}\n")
  }
  b.write_string(
    "\nVariable           Coefficient    Std. Error   t-Statistic     Prob.\n",
  )
  let se = m.bse()
  let t = m.tvalues()
  let p = m.pvalues()
  for j in 0..<m.k {
    let name = m.names[j]
    let pad = if name.length() < 16 {
      " ".repeat(16 - name.length())
    } else {
      ""
    }
    let col = (s : String, w : Int32) => {
      if s.length() < w {
        " ".repeat(w - s.length()) + s
      } else {
        s
      }
    }
    b.write_string(
      name +
      pad +
      col(@regdiag.fmt_fixed(m.params[j], 6), 14) +
      col(@regdiag.fmt_fixed(se[j], 6), 14) +
      col(@regdiag.fmt_fixed(t[j], 6), 14) +
      col(@regdiag.fmt_fixed(p[j], 4), 10) +
      "\n",
    )
  }
  b.write_string(
    "\nR-squared (structural residuals)  \{@regdiag.fmt_fixed(m.rsquared(), 6)}\n",
  )
  b.write_string("\nFirst stage\n")
  for fs in m.first_stage {
    b.write_string(
      "  \{fs.variable}: R-squared = \{@regdiag.fmt_fixed(fs.rsquared, 4)}, F(\{@regdiag.fmt_fixed(fs.df_num, 0)}, \{@regdiag.fmt_fixed(fs.df_den, 0)}) = \{@regdiag.fmt_fixed(fs.fvalue, 3)}, p = \{@regdiag.fmt_fixed(fs.f_pvalue, 4)}\n",
    )
    if fs.fvalue < 10.0 {
      b.write_string(
        "  - weak instruments for \{fs.variable} (F < 10): 2SLS estimates may be biased towards OLS and its tests unreliable\n",
      )
    }
  }
  b.to_string()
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
  let opts : Map[String, String] = Map([])
  let flags : Array[String] = []
  let mut i = 0
  while i < argv.length() {
    let a = argv[i]
    if a == "--help" || a == "-h" {
      return usage
    }
    if a == "--json" || a == "--no-intercept" {
      flags.push(a)
      i = i + 1
      continue
    }
    if a == "--weights" &&
      (
        i + 1 >= argv.length() ||
        argv[i + 1].trim().length() == 0 ||
        argv[i + 1].has_prefix("--")
      ) {
      raise Usage("--weights requires a column name")
    }
    if !a.has_prefix("--") || i + 1 >= argv.length() {
      raise Usage("unexpected argument \"\{a}\"\n" + usage)
    }
    opts[a.clamped_view(start=2).to_owned()] = argv[i + 1]
    i = i + 2
  }
  let need = (k : String) => {
    match opts.get(k) {
      Some(v) => v
      None => raise Usage("--\{k} is required\n" + usage)
    }
  }
  let path = need("data")
  let y = need("y")
  let xs = list(need("x"))
  let intercept = !flags.contains("--no-intercept")
  let endog = opts.get("endog")
  let weights = opts.get("weights")
  let sort_var = opts.get("gq-sort")
  let lag_arg = opts.get("bg-lags")
  if weights is Some(_) {
    if endog is Some(_) || opts.contains("instruments") {
      raise Usage("--weights cannot be combined with --endog or --instruments")
    }
    if sort_var is Some(_) || lag_arg is Some(_) {
      raise Usage("--gq-sort and --bg-lags are only supported for OLS")
    }
  }
  if endog is Some(_) && (sort_var is Some(_) || lag_arg is Some(_)) {
    raise Usage("--gq-sort and --bg-lags are only supported for OLS")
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
  let text = read_file(path) catch { _ => raise Usage("cannot read \{path}") }
  let df = @data.parse_csv(text) catch {
    @data.NotNumeric(line~, column~, text~) =>
      raise Usage(
        "line \{line}: \"\{text}\" in column \{column} is not a number",
      )
    @data.RaggedRow(line~, fields~, expected~) =>
      raise Usage("line \{line} has \{fields} fields, expected \{expected}")
    @data.EmptyInput => raise Usage("\{path} is empty")
    @data.DuplicateColumn(name) => raise Usage("column \{name} appears twice")
    @data.UnterminatedQuote(line~) =>
      raise Usage("unterminated quote starting on line \{line}")
    @data.UnknownColumn(name) => raise Usage("no column named \{name}")
  }
  if endog is Some(en) {
    let inst = list(need("instruments"))
    let (m, cc) = @regdiag.Iv2sls::from_frame(
      df,
      y,
      exog=xs,
      endog=list(en),
      instruments=inst,
      intercept~,
    ) catch {
      e => raise Usage(model_error(e))
    }
    return iv_summary(m, y, cc.summary())
  }
  let cov = match opts.get("robust").map(s => s.to_lower()) {
    None => @regdiag.CovType::NonRobust
    Some("hc0") => HC0
    Some("hc1") => HC1
    Some("hc2") => HC2
    Some("hc3") => HC3
    Some(other) =>
      raise Usage("unknown --robust \{other}; use hc0, hc1, hc2 or hc3")
  }
  if weights is Some(name) {
    let (m, cc) = @regdiag.Wls::from_frame(df, y, xs, name, intercept~) catch {
      @regdiag.InvalidWeight(row~) =>
        raise Usage(
          "--weights \{name}: weight at data row \{row + 1} must be finite and strictly positive",
        )
      e => raise Usage(model_error(e))
    }
    return if flags.contains("--json") {
      m.to_json(cov~, y_name=y).stringify(indent=2)
    } else {
      m.summary(cov~, y_name=y, missing_note=cc.summary())
    }
  }
  let (m, cc) = @regdiag.Ols::from_frame(df, y, xs, intercept~) catch {
    e => raise Usage(model_error(e))
  }
  if bg_lags is Some(lags) {
    let max_lags = m.nobs - m.k - (1 - m.k_constant()) - 1
    if lags > max_lags {
      raise Usage(
        "--bg-lags \{lags} is too large for this model (maximum \{max_lags})",
      )
    }
  }
  if flags.contains("--json") {
    m.to_json(cov~, y_name=y, gq_sort?, bg_lags?).stringify(indent=2)
  } else {
    m.summary(
      cov~,
      y_name=y,
      missing_note=cc.summary(),
      rows=cc.kept,
      gq_sort?,
      bg_lags?,
    )
  }
}
