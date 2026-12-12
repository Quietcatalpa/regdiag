///|
// Use the common diagnostics only: statsmodels has no exact DW bounds.
fn battery(
  y : FixedArray[Double],
  x : @linalg.Mat,
  names : Array[String],
) -> Array[Double] raise {
  let m = @regdiag.Ols::fit(y, x, names)
  let vif = m.vif()
  let inf = m.influence()
  return [
    m.params[1],
    m.breusch_pagan().lm,
    m.white().lm,
    m.durbin_watson(),
    m.breusch_godfrey(nlags=10).lm,
    m.ramsey_reset().fvalue,
    m.jarque_bera().statistic,
    vif[1],
    inf.cooks_d[0],
    inf.dfbetas[0][1],
  ]
}

///|
fn measure(n : Int32, k : Int32) -> Unit raise {
  let mut state : Int64 = 20261212
  let x = @linalg.Mat::zeros(n, k)
  for i in 0..<n {
    x.set(i, 0, 1.0)
    for j in 1..<k {
      state = state * 48271 % 2147483647
      x.set(i, j, state.to_double() / 2147483647.0 - 0.5)
    }
  }
  let y = FixedArray::makei(n, i => {
    1.0 +
    0.75 * x.at(i, 1) -
    0.5 * x.at(i, 2) +
    (i * 17 % 23 - 11).to_double() / 9.0
  })
  let names = Array::makei(k, j => "x\{j}")
  let check = battery(y, x, names)
  let sink = @timing.Bench()
  for _ in 0..<3 {
    let start = @timing.monotonic_clock_start()
    sink.keep(battery(y, x, names))
    let ms = @timing.monotonic_clock_end(start) / 1000.0
    println("\{n},\{k},\{ms}," + check.map(v => v.to_string()).join(","))
  }
}

///|
fn main {
  try {
    for n in [1000, 10000, 100000] {
      for k in [5, 10] {
        measure(n, k)
      }
    }
  } catch {
    e => abort(e.to_string())
  }
}
