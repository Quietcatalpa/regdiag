// Heteroskedasticity tests on a fitted OLS model: Breusch-Pagan (Koenker's
// studentised form by default), White, and Goldfeld-Quandt. Statistics and
// degrees of freedom follow statsmodels 0.15.0 `het_breuschpagan`,
// `het_white` and `het_goldfeldquandt`.

///|
/// A Lagrange-multiplier test reported in both its chi-square and F forms.
pub struct LmTest {
  /// The LM statistic.
  lm : Double
  /// Its chi-square p-value.
  lm_pvalue : Double
  /// Degrees of freedom of the chi-square.
  lm_df : Double
  /// The F form of the same auxiliary regression.
  fvalue : Double
  f_pvalue : Double
  /// `(numerator, denominator)` degrees of freedom of the F form.
  f_df : (Double, Double)
}

///|
/// Fits an auxiliary regression, dropping any column that is an exact linear
/// combination of earlier ones (as a rank-deficient least-squares fit would).
fn fit_auxiliary_checked(
  y : FixedArray[Double],
  cols : Array[FixedArray[Double]],
) -> Ols raise RegError {
  let keep = cols.copy()
  let names = Array::makei(keep.length(), j => "c\{j}")
  for ;; {
    let x = @linalg.Mat::from_columns(keep) catch {
      @linalg.BadShape(msg) => raise Shape(msg)
      @linalg.RankDeficient(j) =>
        raise Shape(
          "unexpected rank deficiency at auxiliary design column \{j}",
        )
    }
    try Ols::fit(y, x, names) catch {
      Collinear(name) => {
        guard names.search(name) is Some(j) else {
          raise Shape("unknown collinear auxiliary regressor \{name}")
        }
        keep.remove(j) |> ignore
        names.remove(j) |> ignore
      }
      e => raise e
    } noraise {
      fitted => return fitted
    }
  }
}

///|
fn aux_fit(y : FixedArray[Double], cols : Array[FixedArray[Double]]) -> Ols {
  fit_auxiliary_checked(y, cols) catch {
    _ => panic()
  }
}

///|
fn columns_of(x : @linalg.Mat) -> Array[FixedArray[Double]] {
  Array::makei(x.cols, j => x.column(j))
}

///|
/// Breusch-Pagan test of `Var(e | X)` depending on the regressors.
///
/// With `robust=true` (the default, Koenker 1981) the statistic is `n R^2`
/// of the regression of squared residuals on `X`; with `robust=false` it is
/// the original `ESS / 2` of the regression of `e^2 / mean(e^2)`. The
/// chi-square has `k - 1` degrees of freedom. The model must have an
/// intercept.
pub fn Ols::breusch_pagan(self : Ols, robust~ : Bool = true) -> LmTest {
  let n = self.nobs
  let mut mean_e2 = 0.0
  for e in self.resid {
    mean_e2 = mean_e2 + e * e
  }
  mean_e2 = mean_e2 / n.to_double()
  let y = FixedArray::makei(n, i => {
    let e2 = self.resid[i] * self.resid[i]
    if robust {
      e2
    } else {
      e2 / mean_e2
    }
  })
  let aux = aux_fit(y, columns_of(self.x))
  let lm = if robust { n.to_double() * aux.rsquared() } else { aux.ess() / 2.0 }
  let df = (self.k - 1).to_double()
  {
    lm,
    lm_pvalue: @dist.chi2_sf(lm, df),
    lm_df: df,
    fvalue: aux.fvalue(NonRobust),
    f_pvalue: aux.f_pvalue(NonRobust),
    f_df: (aux.df_model(), aux.df_resid()),
  }
}

///|
/// White's general test: squared residuals regressed on the regressors,
/// their squares and cross products (columns that duplicate others are
/// dropped; the degrees of freedom count the remaining ones). The model must
/// have an intercept.
/// Raises `TooFewObservations` when the full product design has no residual
/// degrees of freedom, before dropping duplicate columns. Raises `Shape` if
/// the product column count exceeds the Int32 range or the design is invalid.
pub fn Ols::white(self : Ols) -> LmTest raise RegError {
  let n = self.nobs
  let k = self.k
  let wide_k = k.to_int64()
  let product_count = wide_k * (wide_k + 1) / 2
  if product_count > @int.MAX_VALUE.to_int64() {
    raise Shape("White auxiliary design has too many columns")
  }
  if n.to_int64() <= product_count {
    raise TooFewObservations(nobs=n, k=product_count.to_int())
  }
  let cols : Array[FixedArray[Double]] = []
  for a in 0..<k {
    for b in a..<k {
      cols.push(FixedArray::makei(n, i => self.x.at(i, a) * self.x.at(i, b)))
    }
  }
  let y = FixedArray::makei(n, i => self.resid[i] * self.resid[i])
  let aux = fit_auxiliary_checked(y, cols)
  let lm = n.to_double() * aux.rsquared()
  let df = aux.df_model()
  {
    lm,
    lm_pvalue: @dist.chi2_sf(lm, df),
    lm_df: df,
    fvalue: aux.fvalue(NonRobust),
    f_pvalue: aux.f_pvalue(NonRobust),
    f_df: (aux.df_model(), aux.df_resid()),
  }
}

///|
/// Which direction of variance change the Goldfeld-Quandt test looks for.
#derive(Debug, Eq)
pub(all) enum Alternative {
  /// Variance increases along the ordering (the usual one-sided test).
  Increasing
  /// Variance decreases along the ordering.
  Decreasing
  /// Either direction.
  TwoSided
}

///|
/// Result of a Goldfeld-Quandt test.
pub struct GqTest {
  /// `s2^2 / s1^2`, residual variance of the second subsample over the first.
  fvalue : Double
  pvalue : Double
  /// Residual degrees of freedom of the first and second subsamples.
  df1 : Double
  df2 : Double
  /// Number of observations in the first subsample.
  split : Int32
  alternative : Alternative
}

///|
/// Goldfeld-Quandt test: fit the model separately on the first `split`
/// observations and on the observations from `split + drop` on, and compare
/// residual variances.
///
/// `sort_by` (a column of `x`) orders the observations first (stable sort;
/// without it the data order is used). `split` defaults to `n / 2` and
/// `drop` to 0. The p-value follows statsmodels: for `Increasing` it is
/// `P(F(df1, df2) > fvalue)`.
pub fn Ols::goldfeld_quandt(
  self : Ols,
  sort_by? : Int32,
  split? : Int32,
  drop~ : Int32 = 0,
  alternative~ : Alternative = Increasing,
) -> GqTest raise RegError {
  let n = self.nobs
  let order = Array::makei(n, i => i)
  if sort_by is Some(c) {
    if c < 0 || c >= self.k {
      raise Shape("sort_by column \{c} is not in 0..<\{self.k}")
    }
    // ties keep their original order
    order.sort_by((a, b) => {
      let o = self.x.at(a, c).compare(self.x.at(b, c))
      if o != 0 {
        o
      } else {
        a.compare(b)
      }
    })
  }
  let cut = match split {
    Some(s) => s
    None => n / 2
  }
  let start2 = cut + drop
  if cut <= self.k || n - start2 <= self.k {
    raise TooFewObservations(
      nobs=if cut < n - start2 { cut } else { n - start2 },
      k=self.k,
    )
  }
  fn sub(lo : Int32, hi : Int32) -> Ols raise RegError {
    let rows = order[lo:hi]
    let ys = FixedArray::makei(rows.length(), r => self.y[rows[r]])
    let xs = @linalg.Mat::zeros(rows.length(), self.k)
    for r in 0..<rows.length() {
      for j in 0..<self.k {
        xs.set(r, j, self.x.at(rows[r], j))
      }
    }
    Ols::fit(ys, xs, self.names)
  }
  let m1 = sub(0, cut)
  let m2 = sub(start2, n)
  let fval = m2.scale() / m1.scale()
  let df1 = m1.df_resid()
  let df2 = m2.df_resid()
  let pvalue = match alternative {
    Increasing => @dist.f_sf(fval, df1, df2)
    Decreasing => @dist.f_sf(1.0 / fval, df2, df1)
    TwoSided => {
      let upper = @dist.f_sf(fval, df2, df1)
      let lower = @dist.f_cdf(fval, df2, df1)
      2.0 * (if lower < upper { lower } else { upper })
    }
  }
  { fvalue: fval, pvalue, df1, df2, split: cut, alternative, }
}
