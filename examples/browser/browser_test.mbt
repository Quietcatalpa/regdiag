///|
test "fit a caller-supplied CSV with a space in its virtual filename" {
  let out = @browser.run_demo(
    "--data\nwage sample.csv\n--y\ny\n--x\nx\n--json", "y,x\n1,0\n2,1\n3,2\n5,3\n6,4\n6,5\n7,6\n9,7\n",
  )
  assert_true(out.contains("\"nobs\": 8"))
}

///|
test "help and invalid arguments use the same interface as the command line" {
  assert_true(@browser.run_demo("--help", "").has_prefix("usage:"))
  assert_true(@browser.run_demo("--bad-input", "").has_prefix("error:"))
}
