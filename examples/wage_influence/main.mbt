///|
fn main {
  let csv = @fs.read_file_to_string("examples/wage.csv")
  let df = @data.parse_csv(csv)
  let (m, cc) = @regdiag.Ols::from_frame(df, "wage", [
    "educ", "exper", "expersq",
  ])
  let influence = m.influence()
  let mut largest = 0
  for i in 1..<m.nobs {
    if influence.cooks_d[i] > influence.cooks_d[largest] {
      largest = i
    }
  }
  let n = m.nobs.to_double()
  let cook = @regdiag.fmt_fixed(influence.cooks_d[largest], 6)
  let cook_cutoff = @regdiag.fmt_fixed(4.0 / n, 6)
  let dfbetas_cutoff = @regdiag.fmt_fixed(2.0 / n.sqrt(), 6)
  println(
    "Largest Cook's D: data row \{cc.kept[largest] + 1}, D = \{cook} (4/n = \{cook_cutoff})",
  )
  println("DFBETAS at that row (2/sqrt(n) = \{dfbetas_cutoff})")
  for j in 0..<m.names.length() {
    let dfbetas = @regdiag.fmt_fixed(influence.dfbetas[largest][j], 6)
    println("  \{m.names[j]}: \{dfbetas}")
  }
}
