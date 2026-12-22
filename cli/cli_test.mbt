///|
let csv : String =
  #|y,x1,x2,z
  #|3.2,1.0,0.5,1.1
  #|4.1,2.0,0.1,1.9
  #|NA,3.0,0.7,3.2
  #|6.3,4.0,0.2,4.1
  #|7.2,5.0,0.9,4.8
  #|8.8,6.0,0.3,6.2
  #|9.1,7.0,0.8,7.1
  #|11.2,8.0,0.4,7.8
  #|12.0,9.0,0.6,9.3
  #|13.1,10.0,0.2,9.9

///|
fn read(path : String) -> String raise {
  if path == "d.csv" {
    csv
  } else {
    fail("no such file")
  }
}

///|
fn run(args : Array[String]) -> String {
  @cli.run(args, read) catch {
    @cli.Usage(msg) => "error: " + msg
  }
}

///|
test "OLS report from the command line" {
  let out = run(["--data", "d.csv", "--y", "y", "--x", "x1,x2"])
  assert_true(out.contains("Included observations: 9"))
  assert_true(out.contains("1 of 10 rows dropped for missing values (y: 1)"))
  assert_true(out.contains("t-Statistic"))
  let robust = run([
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--robust", "HC1",
  ])
  assert_true(robust.contains("Coefficient covariance: HC1"))
  assert_true(robust.contains("-1.223636      0.060175"))
  let json = run(["--data", "d.csv", "--y", "y", "--x", "x1", "--json"])
  assert_true(json.has_prefix("{"))
  assert_true(json.contains("\"covariance\": \"nonrobust\""))
}

///|
test "HAC CLI reports explicit lags in text and JSON" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2", "--robust", "HAC"]
  let text = run(args + ["--hac-lags", "4"])
  assert_true(
    text.contains("Coefficient covariance: HAC (Newey-West, 4 lags)\n"),
  )
  assert_true(text.contains("z-Statistic"))
  let json = run(args + ["--hac-lags", "0", "--json"])
  assert_true(json.contains("\"covariance\": \"HAC (Newey-West, 0 lags)\""))
}

///|
test "HAC CLI defaults to the complete-case sample size" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x", "--robust", "hac"]
  let data = "x,y\n1,2\n2,3\n3,NA\n4,7\n5,8"
  let text = @cli.run(args, _ => data)
  assert_true(text.contains("Included observations: 4"))
  assert_true(text.contains("Coefficient covariance: HAC (Newey-West, 1 lags)"))
  assert_eq(text, @cli.run(args + ["--hac-lags", "1"], _ => data))
}

///|
test "Chow CLI opts in to text and JSON diagnostics after listwise deletion" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2"]
  assert_false(run(args).contains("Chow"))
  assert_false(run(args + ["--json"]).contains("\"chow\""))
  let requested = args + ["--chow-break", "4"]
  let report = run(requested)
  assert_true(report.contains("F(3, 3)"))
  assert_true(report.contains("break after 4 observations"))
  assert_false(report.contains("sorted by"))
  assert_true(
    report.contains(
      "equality of the coefficients across the break at the 5% level",
    ),
  )
  let json = run(requested + ["--json"])
  assert_true(json.contains("\"chow\": {"))
  assert_true(json.contains("\"sort_by\": null"))
  assert_true(json.contains("\"split\": 4"))
  assert_true(json.contains("\"test\": \"Chow\""))
}

///|
test "Chow CLI selects the sort column without an intercept" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x1", "--no-intercept", "--chow-break",
    "4", "--chow-sort", "x1",
  ]
  assert_true(run(args).contains("F(1, 7)"))
  assert_true(run(args).contains("sorted by x1"))
  assert_true(run(args + ["--json"]).contains("\"sort_by\": \"x1\""))
}

///|
test "Chow CLI validates breakpoint syntax and range" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2"]
  for value in ["0", "-1", "1.5", "abc", "1_0", "2147483648", ""] {
    assert_eq(
      run(args + ["--chow-break", value]),
      "error: --chow-break requires a positive integer, got \"\{value}\"",
    )
  }
  for tail in [[], ["--json"]] {
    assert_eq(
      run(args + ["--chow-break"] + tail),
      "error: --chow-break requires a positive integer",
    )
  }
  for split in ["3", "6", "2147483647"] {
    assert_eq(
      run(args + ["--chow-break", split]),
      "error: Chow split \{split} must be in 4..=5 so each segment has more than 3 observations",
    )
  }
}

///|
test "Chow CLI validates sort requests" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2"]
  assert_eq(
    run(args + ["--chow-sort", "x1"]),
    "error: --chow-sort requires --chow-break",
  )
  for tail in [[], ["--json"]] {
    assert_eq(
      run(args + ["--chow-break", "4", "--chow-sort"] + tail),
      "error: --chow-sort requires a variable from --x",
    )
  }
  assert_eq(
    run(args + ["--chow-break", "4", "--chow-sort", "z"]),
    "error: --chow-sort variable \"z\" must be listed in --x",
  )
}

///|
test "Chow CLI explicitly rejects WLS and 2SLS requests" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1"]
  for model in [["--weights", "z"], ["--endog", "x2", "--instruments", "z"]] {
    for option in [["--chow-break", "4"], ["--chow-sort", "x1"]] {
      assert_eq(
        run(args + model + option),
        "error: --chow-break and --chow-sort are only supported for OLS",
      )
    }
  }
}

///|
test "HAC CLI reports weighted inference" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--weights", "z", "--robust",
    "hac",
  ]
  let text = run(args)
  assert_true(text.contains("Weighted Least Squares (WLS)"))
  assert_true(text.contains("Coefficient covariance: HAC (Newey-West, 2 lags)"))
  assert_true(text.contains("z-Statistic"))
  let json = run(args + ["--hac-lags", "8", "--json"])
  assert_true(json.contains("\"covariance\": \"HAC (Newey-West, 8 lags)\""))
}

///|
test "HAC CLI validates lag arguments" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2"]
  let hac = args + ["--robust", "hac"]
  for value in ["-1", "1.5", "bogus", "1_0", "2147483648", ""] {
    assert_eq(
      run(hac + ["--hac-lags", value]),
      "error: --hac-lags requires a nonnegative integer, got \"\{value}\"",
    )
  }
  for tail in [[], ["--json"]] {
    assert_eq(
      run(hac + ["--hac-lags"] + tail),
      "error: --hac-lags requires a nonnegative integer",
    )
  }
  for model in [[], ["--weights", "z"]] {
    assert_eq(
      run(hac + model + ["--hac-lags", "9"]),
      "error: --hac-lags 9 is too large for this model (maximum 8)",
    )
  }
  for robust in [[], ["--robust", "hc3"]] {
    assert_eq(
      run(args + robust + ["--hac-lags", "2"]),
      "error: --hac-lags requires --robust hac",
    )
  }
}

///|
test "2SLS from the command line" {
  let out = run([
    "--data", "d.csv", "--y", "y", "--x", "x2", "--endog", "x1", "--instruments",
    "z",
  ])
  assert_true(out.contains("Two-Stage Least Squares"))
  assert_true(out.contains("t-Statistic"))
  assert_true(out.contains("First stage"))
}

///|
test "2SLS CLI robust inference in text and JSON, invalid options still fail" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x2", "--endog", "x1", "--instruments",
    "z",
  ]
  for cov in ["HC0", "HC1", "HC2", "HC3", "HAC"] {
    let req = args + ["--robust", cov]
    let out = run(req)
    assert_true(out.contains("Coefficient covariance: " + cov))
    assert_true(out.contains("z-Statistic"))
    assert_true(out.contains("First stage"))
    assert_true(run(req + ["--json"]).contains("\"covariance\": \"" + cov))
  }
  for output in [[], ["--json"]] {
    assert_true(
      run(args + ["--robust", "badvalue"] + output).contains("unknown --robust"),
    )
    assert_true(
      run(args + ["--robust", "hac", "--hac-lags", "9"] + output).contains(
        "maximum 8",
      ),
    )
  }
}

///|
test "OLS CLI reports requested GQ and BG diagnostics" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--gq-sort", "x2", "--bg-lags",
    "2",
  ]
  let text = run(args)
  assert_true(text.contains("Goldfeld-Quandt (sorted by x2) F(2, 1) ="))
  assert_true(text.contains("Breusch-Godfrey (2 lags)"))
  assert_true(text.contains("lags = 2"))
  let json_args = args.copy()
  json_args.push("--json")
  let json = run(json_args)
  assert_true(json.contains("\"gq\": {"))
  assert_true(json.contains("\"sort_by\": \"x2\""))
  assert_true(json.contains("\"bg_lags\": 2"))
  assert_true(json.contains("Breusch-Godfrey (2 lags)"))
  args.push("--no-intercept")
  assert_true(run(args).contains("Goldfeld-Quandt (sorted by x2) F(3, 2) ="))
}

///|
test "OLS CLI requires the GQ sort variable in x" {
  for name in ["z", "const", "nope"] {
    assert_eq(
      run(["--data", "d.csv", "--y", "y", "--x", "x1,x2", "--gq-sort", name]),
      "error: --gq-sort variable \"\{name}\" must be listed in --x",
    )
  }
}

///|
test "OLS CLI rejects invalid BG lag counts" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2", "--bg-lags", ""]
  for value in ["", "0", "-1", "2.5", "two", "0x2", "1_0", "2147483648"] {
    args[7] = value
    assert_eq(
      run(args),
      "error: --bg-lags requires a positive integer, got \"\{value}\"",
    )
  }
  args[7] = "2147483647"
  assert_eq(
    run(args),
    "error: --bg-lags 2147483647 is too large for this model (maximum 5)",
  )
}

///|
test "OLS CLI omits unestimable default BG and still rejects explicit lags" {
  let small_csv =
    #|y,x1,x2,x3
    #|1,1,0,0
    #|2,0,1,0
    #|4,0,0,1
    #|7,1,1,0
    #|3,1,0,1
  let args = [
    "--data", "small.csv", "--y", "y", "--x", "x1,x2,x3", "--no-intercept",
  ]
  for output in [[], ["--json"]] {
    let report = @cli.run(args + output, _ => small_csv)
    assert_true(report.contains("Jarque-Bera"))
    assert_false(report.contains("Breusch-Godfrey"))
    let error = @cli.run(args + ["--bg-lags", "1"] + output, _ => small_csv) catch {
      @cli.Usage(msg) => msg
    }
    assert_eq(error, "--bg-lags 1 is too large for this model (maximum 0)")
  }
}

///|
test "2SLS CLI rejects OLS diagnostic options" {
  for (option, value) in [("--gq-sort", "x2"), ("--bg-lags", "2")] {
    assert_eq(
      run([
        "--data", "d.csv", "--y", "y", "--x", "x2", "--endog", "x1", "--instruments",
        "z", option, value,
      ]),
      "error: --gq-sort and --bg-lags are only supported for OLS",
    )
  }
}

///|
test "errors are explained" {
  inspect(
    run(["--data", "missing.csv", "--y", "y", "--x", "x1"]),
    content=(
      #|error: cannot read missing.csv
    ),
  )
  inspect(
    run(["--data", "d.csv", "--y", "y", "--x", "nope"]),
    content=(
      #|error: no column named nope
    ),
  )
  inspect(
    run(["--data", "d.csv", "--y", "y", "--x", "x1", "--robust", "hc9"]),
    content=(
      #|error: unknown --robust hc9; use hc0, hc1, hc2, hc3 or hac
    ),
  )
  inspect(
    run(["--data", "d.csv", "--x", "x1"]),
    content=(
      #|error: --y is required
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
    ),
  )
}

///|
test "perfect collinearity names the regressor" {
  let collinear =
    #|y,a,b
    #|1,1,2
    #|2,2,4
    #|4,3,6
    #|3,4,8
  let out = @cli.run(["--data", "c.csv", "--y", "y", "--x", "a,b"], _ =>
    collinear) catch {
    @cli.Usage(msg) => "error: " + msg
  }
  inspect(
    out,
    content=(
      #|error: b is an exact linear combination of the other regressors (perfect collinearity); drop it
    ),
  )
}

///|
test "WLS CLI reports weighted results in text and JSON" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2", "--weights", "z"]
  let out = run(args + ["--robust", "HC3"])
  assert_true(
    out.contains("Method: Weighted Least Squares (WLS)\nWeight variable: z"),
  )
  assert_true(out.contains("Included observations: 9"))
  assert_true(out.contains("1 of 10 rows dropped for missing values (y: 1)"))
  assert_true(out.contains("Coefficient covariance: HC3"))
  assert_true(out.contains("z-Statistic"))
  assert_true(out.contains("0.992743"))
  assert_true(out.contains("288.1442"))
  let json = run(args + ["--no-intercept", "--json"])
  assert_true(json.has_prefix("{"))
  assert_true(json.contains("\"method\": \"WLS\""))
  assert_true(json.contains("\"weight_variable\": \"z\""))
  assert_true(json.contains("\"covariance\": \"nonrobust\""))
  assert_true(json.contains("\"rsquared\": 0.9967991819"))
  assert_false(json.contains("\"name\": \"const\""))
}

///|
test "WLS CLI requires a weight column name" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1", "--weights"]
  for suffix in [[], [""], ["--json"]] {
    assert_eq(run(args + suffix), "error: --weights requires a column name")
  }
  assert_eq(run(args + ["absent"]), "error: no column named absent")
}

///|
test "WLS CLI reports omitted weights and invalid weights at the original row" {
  let data =
    #|y,x,w
    #|2,1,1
    #|3,2,NA
    #|5,3,2
    #|6,4,3
  let args = ["--data", "d.csv", "--y", "y", "--x", "x", "--weights", "w"]
  let out = @cli.run(args, _ => data)
  assert_true(out.contains("Included observations: 3"))
  assert_true(out.contains("1 of 4 rows dropped for missing values (w: 1)"))
  for value in ["0", "-1"] {
    let invalid = data + "\n8,5," + value
    let error = @cli.run(args, _ => invalid) catch { @cli.Usage(msg) => msg }
    assert_eq(
      error, "--weights w: weight at data row 5 must be finite and strictly positive",
    )
  }
}

///|
test "WLS CLI rejects incompatible options" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1", "--weights", "z"]
  for (option, value) in [("--endog", "x2"), ("--instruments", "z")] {
    assert_eq(
      run(args + [option, value]),
      "error: --weights cannot be combined with --endog or --instruments",
    )
  }
  for (option, value) in [("--gq-sort", "x1"), ("--bg-lags", "1")] {
    assert_eq(
      run(args + [option, value]),
      "error: --gq-sort and --bg-lags are only supported for OLS",
    )
  }
}

///|
test "OLS CLI applies alpha to confidence intervals and diagnostic conclusions" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--gq-sort", "x2", "--bg-lags",
    "2",
  ]
  let default_report = run(args)
  assert_eq(default_report, run(args + ["--alpha", "0.05"]))
  assert_false(default_report.contains("- Goldfeld-Quandt"))
  assert_false(default_report.contains("- Breusch-Godfrey"))
  let text = run(args + ["--alpha", "0.1"])
  assert_true(text.contains("Confidence level: 90%"))
  assert_true(text.contains("Prob.      CI Lower      CI Upper"))
  assert_true(text.contains("-1.275335      0.111874"))
  assert_true(text.contains("10% bounds 0.775 / 1.882"))
  assert_true(
    text.contains(
      "fail to reject the specified functional form at the 10% level",
    ),
  )
  let levels = args + ["--alpha", "0.5"]
  let flagged = run(levels)
  // Reports are plain text, without terminal escape codes.
  assert_false(flagged.contains("\u{1b}"))
  assert_true(flagged.contains("- Goldfeld-Quandt"))
  assert_true(flagged.contains("- Breusch-Godfrey"))
  assert_true(
    flagged.contains(": reject the specified functional form at the 50% level"),
  )
  let json = run(levels + ["--json"])
  assert_true(json.contains("\"alpha\": 0.5"))
  assert_true(json.contains("\"ci_low\":"))
  assert_true(json.contains("\"ci_high\":"))
  assert_true(
    json.contains("reject the specified functional form at the 50% level"),
  )
}

///|
test "WLS CLI accepts scientific notation for alpha with robust covariance" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--weights", "z", "--robust",
    "hc3", "--alpha", "1e-2",
  ]
  let text = run(args)
  assert_true(text.contains("Confidence level: 99%"))
  assert_true(text.contains("-2.176419      0.768235"))
  let json = run(args + ["--json"])
  assert_true(json.contains("\"alpha\": 0.01"))
  assert_true(json.contains("\"ci_low\":"))
  assert_true(json.contains("\"ci_high\":"))
}

///|
test "2SLS CLI reports custom confidence intervals in text and JSON" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x2", "--endog", "x1", "--instruments",
    "z", "--alpha", "0.1",
  ]
  let text = run(args)
  assert_true(text.contains("Confidence level: 90%"))
  assert_true(text.contains("-1.275308      0.111941"))
  assert_true(text.contains("First stage"))
  let json = run(args + ["--json"])
  assert_true(json.has_prefix("{"))
  assert_true(json.contains("\"method\": \"2SLS\""))
  assert_true(json.contains("\"alpha\": 0.1"))
  assert_true(json.contains("\"ci_low\":"))
  assert_true(json.contains("\"ci_high\":"))
  assert_true(json.contains("\"first_stage\":"))
}

///|
test "CLI rejects missing and invalid alpha values" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1", "--alpha"]
  for suffix in [[], ["--json"]] {
    assert_eq(run(args + suffix), "error: --alpha requires a number in (0, 1)")
  }
  for
    value in [
      "", "word", "0.1junk", "0", "-0.1", "1", "2", "NaN", "inf", "1e999",
    ] {
    assert_eq(
      run(args + [value]),
      "error: --alpha requires a number in (0, 1), got \"\{value}\"",
    )
  }
}

///|
test "CLI reads CSV before validating covariance and required instruments" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1"]
  for
    (options, expected) in [
      (
        ["--robust", "BAD"],
        "unknown --robust bad; use hc0, hc1, hc2, hc3 or hac",
      ),
      (
        ["--weights", "z", "--robust", "BAD"],
        "unknown --robust bad; use hc0, hc1, hc2, hc3 or hac",
      ),
      (
        ["--endog", "x2", "--robust", "BAD"],
        "unknown --robust bad; use hc0, hc1, hc2, hc3 or hac",
      ),
      (["--endog", "x2"], "--instruments is required\n" + @cli.usage),
    ] {
    for
      (input, message) in [
        ("y,x1\nbad,1", "line 2: \"bad\" in column y is not a number"),
        (csv, expected),
      ] {
      let paths : Array[String] = []
      let result = @cli.run(args + options, path => {
        paths.push(path)
        input
      }) catch {
        @cli.Usage(msg) => msg
      }
      assert_eq(result, message)
      assert_eq(paths, ["d.csv"])
    }
  }
}

///|
test "CLI checks help and errors in argument order before reading" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1"]
  for
    (argv, expected) in [
      (["--help", "stray"], @cli.usage),
      (["--alpha", "bad", "-h"], @cli.usage),
      (["stray", "--help"], "unexpected argument \"stray\"\n" + @cli.usage),
      (args + ["--weights", "--help"], "--weights requires a column name"),
      (args + ["--alpha", "--help"], "--alpha requires a number in (0, 1)"),
      (
        args + ["--weights", "z", "--endog", "x2", "--bg-lags", "bad"],
        "--weights cannot be combined with --endog or --instruments",
      ),
      (
        args + ["--endog", "x2", "--robust", "BAD", "--bg-lags", "bad"],
        "--gq-sort and --bg-lags are only supported for OLS",
      ),
    ] {
    let mut reads = 0
    let result = @cli.run(argv, _ => {
      reads += 1
      csv
    }) catch {
      @cli.Usage(msg) => msg
    }
    assert_eq(result, expected)
    assert_eq(reads, 0)
  }
}

///|
test "CLI uses last option values" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1"]
  let expected = run(args + ["--robust", "HC3"])
  let paths : Array[String] = []
  let result = @cli.run(
    ["--data", "missing.csv", "--robust", "bad"] + args + ["--robust", "HC3"],
    path => {
      paths.push(path)
      csv
    },
  )
  assert_eq(result, expected)
  assert_eq(paths, ["d.csv"])
}

///|
test "CLI imports an Excel-style export with text outside the model columns" {
  let exported = csv
    .split("\n")
    .map(row => row.to_owned() + ",\"note, \"\"text\"\"\"")
    .collect()
    .join("\r\n")
  let input = "\u{FEFF}" + exported + "\r\n\r\n"
  for
    options in [[], ["--weights", "z"], ["--endog", "x2", "--instruments", "z"]] {
    let predictors = if options.length() == 4 { "x1" } else { "x1,x2" }
    let args = ["--data", "d.csv", "--y", "y", "--x", predictors] + options
    assert_eq(@cli.run(args, _ => input), @cli.run(args, read))
  }
}

///|
test "CLI --na accepts multiple trimmed markers including the empty field" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x", "--na", " .a, -999, "]
  let report = @cli.run(args, _ => {
    "y,x\n1,1\n\" .a \",2\n3,\n-999,4\n4,5\n7,6\n8,7"
  })
  assert_true(
    report.contains(
      "Missing values: 3 of 7 rows dropped for missing values (y: 2, x: 1)",
    ),
  )
  let result = @cli.run(args, _ => "y,x\nNA,1") catch { @cli.Usage(msg) => msg }
  assert_eq(result, "line 2: \"NA\" in column y is not a number")
}

///|
test "CLI --na requires an argument before reading the data" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x", "--na"]
  for suffix in [[], ["--json"], ["-h"]] {
    let mut reads = 0
    let result = @cli.run(args + suffix, _ => {
      reads += 1
      csv
    }) catch {
      @cli.Usage(msg) => msg
    }
    assert_eq(result, "--na requires a comma-separated list of missing markers")
    assert_eq(reads, 0)
  }
}

///|
test "CLI validates numeric data for weights, endogenous variables and instruments" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x"]
  for
    (options, input, column) in [
      (["--weights", "w"], "y,x,w\n1,2,bad", "w"),
      (["--endog", "e", "--instruments", "z"], "y,x,e,z\n1,2,bad,4", "e"),
      (["--endog", "e", "--instruments", "z"], "y,x,e,z\n1,2,3,bad", "z"),
    ] {
    let result = @cli.run(args + options, _ => input) catch {
      @cli.Usage(msg) => msg
    }
    assert_eq(result, "line 2: \"bad\" in column \{column} is not a number")
  }
}

///|
test "CLI reports a ragged record even when the missing field is unused" {
  let result = @cli.run(["--data", "d.csv", "--y", "y", "--x", "x"], _ => {
    "y,x,note\r\n1,2,\"first\r\nsecond\"\r\n3,4"
  }) catch {
    @cli.Usage(msg) => msg
  }
  assert_eq(result, "line 4 has 2 fields, expected 3")
}

///|
test "CLI reports missing required options and trailing flag errors" {
  assert_true(
    run(["--y", "y", "--x", "x1"]).has_prefix("error: --data is required\n"),
  )
  assert_true(
    run(["--data", "d.csv", "--y", "y"]).has_prefix("error: --x is required\n"),
  )
  assert_true(
    run(["--data", "d.csv", "--y", "y", "--x"]).has_prefix(
      "error: unexpected argument \"--x\"\n",
    ),
  )
  assert_eq(
    run(["--data", "d.csv", "--y", "y", "--x", "x1", "--weights", "   "]),
    "error: --weights requires a column name",
  )
}

///|
test "CLI translates EmptyInput, DuplicateColumn, UnterminatedQuote, and TooFewObservations" {
  let args = ["--data", "d.csv", "--y", "y", "--x", "x1,x2"]
  for
    (input, expected) in [
      ("", "d.csv is empty"),
      ("x,x\n1,2\n", "column x appears twice"),
      ("y,x1,x2\n1,\"2,3\n", "unterminated quote starting on line 2"),
      (
        "y,x1,x2\n1,2,3\n4,5,6\n", "only 2 complete observations for 3 coefficients",
      ),
    ] {
    let message = @cli.run(args, _ => input) catch { @cli.Usage(msg) => msg }
    assert_eq(message, expected)
  }
}

///|
test "CLI supports hc0, hc2, and 2SLS or GQ with --no-intercept" {
  let hc0 = run([
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--robust", "hc0",
  ])
  assert_true(
    hc0.contains("Coefficient covariance: HC0 (heteroskedasticity-robust)"),
  )
  let hc2 = run([
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--robust", "hc2",
  ])
  assert_true(
    hc2.contains("Coefficient covariance: HC2 (heteroskedasticity-robust)"),
  )
  let iv_no_const = run([
    "--data", "d.csv", "--y", "y", "--x", "x2", "--endog", "x1", "--instruments",
    "z", "--no-intercept",
  ])
  assert_true(iv_no_const.contains("Two-Stage Least Squares"))
  assert_false(iv_no_const.contains("\nconst "))
  let gq_no_const = run([
    "--data", "d.csv", "--y", "y", "--x", "x1", "--no-intercept", "--gq-sort", "x1",
  ])
  assert_true(gq_no_const.contains("Goldfeld-Quandt (sorted by x1)"))
}

///|
test "reject misspelled robust flag instead of reporting ordinary errors" {
  assert_eq(
    run(["--data", "d.csv", "--y", "y", "--x", "x1", "--robus", "hc3"]),
    "error: unknown option --robus",
  )
}

///|
test "do not consume an output flag as a missing option value" {
  assert_eq(
    run(["--data", "d.csv", "--y", "y", "--x", "--json"]),
    "error: --x requires a value",
  )
}

///|
test "instruments without an endogenous variable must not silently run OLS" {
  assert_eq(
    run(["--data", "d.csv", "--y", "y", "--x", "x1", "--instruments", "z"]),
    "error: --instruments requires --endog",
  )
}

///|
test "2SLS may have no exogenous regressors" {
  let iv_csv = "y,x,z\n3.1,1.2,1\n4.2,1.9,2\n6.8,3.3,3\n8.1,3.8,4\n9.7,5.1,5\n"
  let args = [
    "--data", "d.csv", "--y", "y", "--endog", "x", "--instruments", "z",
  ]
  let text = @cli.run(args, _ => iv_csv)
  assert_true(text.contains("Method: Two-Stage Least Squares"))
  assert_true(text.contains("x: R-squared ="))
  // The two spellings describe the same model.
  assert_eq(text, @cli.run(args + ["--x", " "], _ => iv_csv))
  // Every other method still needs --x.
  assert_true(
    run(["--data", "d.csv", "--y", "y"]).has_prefix("error: --x is required\n"),
  )
}

///|
test "undecodable files are reported as an encoding problem" {
  // File readers replace bytes that are not UTF-8 by U+FFFD. A GBK header
  // then looks like repeated or unknown columns.
  let garbled = "\u{FFFD}\u{FFFD},\u{FFFD}\u{FFFD}\n1,2\n2,3\n3,5\n"
  let utf16 = "y\u{0},\u{0}x\u{0}\n1,2\n"
  for text in [garbled, utf16] {
    let message = @cli.run(["--data", "d.csv", "--y", "y", "--x", "x"], _ =>
      text) catch {
      @cli.Usage(message) => message
    }
    inspect(
      message,
      content=(
        #|d.csv is not UTF-8 text; in Excel, save it as "CSV UTF-8 (Comma delimited)"
      ),
    )
  }
  // Undecodable text in a column the model does not use is harmless.
  let unused = "y,x,name\n1,2,\u{FFFD}\n2,3,b\n3,5,c\n4,6,\u{FFFD}\n"
  assert_true(
    @cli.run(["--data", "d.csv", "--y", "y", "--x", "x"], _ => unused).contains(
      "Included observations: 4",
    ),
  )
}
