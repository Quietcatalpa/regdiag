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
  let json = run(["--data", "d.csv", "--y", "y", "--x", "x1", "--json"])
  assert_true(json.has_prefix("{"))
  assert_true(json.contains("\"covariance\": \"nonrobust\""))
}

///|
test "2SLS from the command line" {
  let out = run([
    "--data", "d.csv", "--y", "y", "--x", "x2", "--endog", "x1", "--instruments",
    "z",
  ])
  assert_true(out.contains("Two-Stage Least Squares"))
  assert_true(out.contains("First stage"))
}

///|
test "OLS CLI reports requested GQ and BG diagnostics" {
  let args = [
    "--data", "d.csv", "--y", "y", "--x", "x1,x2", "--gq-sort", "x2", "--bg-lags",
    "2",
  ]
  let text = run(args)
  assert_true(text.contains("Goldfeld-Quandt (sorted by x2) F(1, 2) ="))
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
  assert_true(run(args).contains("Goldfeld-Quandt (sorted by x2) F(2, 3) ="))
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
      #|error: unknown --robust hc9; use hc0, hc1, hc2 or hc3
    ),
  )
  inspect(
    run(["--data", "d.csv", "--x", "x1"]),
    content=(
      #|error: --y is required
      #|usage: regdiag --data FILE.csv --y NAME --x NAME,NAME,...
      #|               [--robust hc0|hc1|hc2|hc3] [--no-intercept] [--json]
      #|               [--gq-sort VAR] [--bg-lags N]   (OLS only)
      #|               [--endog NAME,... --instruments NAME,...]   (2SLS)
      #|
      #|Fits OLS (or 2SLS when --endog and --instruments are given) and prints an
      #|EViews-style table, the regression diagnostics and their conclusions.
      #|--gq-sort VAR uses a variable from --x.
      #|--bg-lags N takes a positive integer.
      #|Cells that are empty or NA, N/A, NaN, ., NULL are missing; rows with a
      #|missing value in any model variable are dropped and reported.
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
