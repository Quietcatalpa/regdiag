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
      #|               [--endog NAME,... --instruments NAME,...]   (2SLS)
      #|
      #|Fits OLS (or 2SLS when --endog and --instruments are given) and prints an
      #|EViews-style table, the regression diagnostics and their conclusions.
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
