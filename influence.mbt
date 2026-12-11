// Influence and outlier diagnostics for each observation, following
// statsmodels 0.15.0 `OLSInfluence`. statsmodels refits the model once per
// left-out observation; the closed forms used here give the same numbers:
//
//   b - b_(i)   = (X'X)^-1 x_i e_i / (1 - h_i)
//   s_(i)^2     = (SSR - e_i^2 / (1 - h_i)) / (n - k - 1)

///|
/// Per-observation influence measures.
pub struct Influence {
  /// Leverage `h_i` (diagonal of the hat matrix); rule of thumb `> 2k/n`.
  leverage : FixedArray[Double]
  /// Internally studentised residuals `e_i / (s sqrt(1 - h_i))`.
  student_internal : FixedArray[Double]
  /// Externally studentised residuals `e_i / (s_(i) sqrt(1 - h_i))`.
  student_external : FixedArray[Double]
  /// Cook's distance; rule of thumb `> 4/n`.
  cooks_d : FixedArray[Double]
  /// `P(F(k, n - k) > D_i)`, as statsmodels reports with Cook's distance.
  cooks_pvalue : FixedArray[Double]
  /// DFFITS `t_i sqrt(h_i / (1 - h_i))`; rule of thumb `> 2 sqrt(k/n)`.
  dffits : FixedArray[Double]
  /// `dfbetas[i][j]`: change in coefficient `j` when observation `i` is
  /// left out, in units of its leave-one-out standard error; rule of thumb
  /// `> 2 / sqrt(n)`.
  dfbetas : Array[FixedArray[Double]]
}

///|
fn internal_studentized_residual(
  resid : Double,
  leverage : Double,
  residual_sd : Double,
) -> Double {
  resid / (residual_sd * (1.0 - leverage).sqrt())
}

///|
fn cooks_distance_from_internal(
  t : Double,
  leverage : Double,
  k : Double,
) -> Double {
  t * t / k * leverage / (1.0 - leverage)
}

///|
/// Closed-form leave-one-out influence measures for every observation
/// (leverage, internal/external studentised residuals, Cook's distance and
/// p-values, DFFITS, and per-coefficient DFBETAS).
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1.0,1\n2.9,2\n2.1,3\n5.3,4\n3.9,5\n8.8,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let inf = m.influence()
///   inspect(inf.cooks_d.length(), content="6")
/// }
/// ```
pub fn Ols::influence(self : Ols) -> Influence {
  let n = self.nobs
  let k = self.k
  let k_float = k.to_double()
  let s2 = self.scale()
  let s = s2.sqrt()
  let df_loo = (n - k - 1).to_double()
  let h = self.leverage
  let e = self.resid
  let s2_loo = FixedArray::makei(n, i => {
    (self.ssr - e[i] * e[i] / (1.0 - h[i])) / df_loo
  })
  let internal = FixedArray::makei(n, i => {
    internal_studentized_residual(e[i], h[i], s)
  })
  let external = FixedArray::makei(n, i => {
    e[i] / (s2_loo[i].sqrt() * (1.0 - h[i]).sqrt())
  })
  let cooks = FixedArray::makei(n, i => {
    cooks_distance_from_internal(internal[i], h[i], k_float)
  })
  let diag = FixedArray::makei(k, j => self.xtx_inv.at(j, j).sqrt())
  let dfbetas = Array::makei(n, i => {
    let scale = e[i] / (1.0 - h[i])
    FixedArray::makei(k, j => {
      let mut d = 0.0
      for c in 0..<k {
        d = d + self.xtx_inv.at(j, c) * self.x.at(i, c)
      }
      d * scale / s2_loo[i].sqrt() / diag[j]
    })
  })
  {
    leverage: h,
    student_internal: internal,
    student_external: external,
    cooks_d: cooks,
    cooks_pvalue: FixedArray::makei(n, i => {
      @dist.f_sf(cooks[i], k_float, self.df_resid())
    }),
    dffits: FixedArray::makei(n, i => external[i] * (h[i] / (1.0 - h[i])).sqrt()),
    dfbetas,
  }
}
