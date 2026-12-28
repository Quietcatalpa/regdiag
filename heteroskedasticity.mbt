// Heteroskedasticity tests on a fitted OLS model: Breusch-Pagan (Koenker's
// studentised form by default), White, and Goldfeld-Quandt. Statistics and
// degrees of freedom follow statsmodels 0.15.0 `het_breuschpagan`,
// `het_white` and `het_goldfeldquandt`, except for the one-sided
// Goldfeld-Quandt p-values: statsmodels swaps the two degrees of freedom there
// (its `df_fval` and two-sided p-value have them in the right order).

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
    try fit_ols(y, x, names, leverages=false) catch {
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
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1.0,1\n2.9,2\n2.1,3\n5.3,4\n3.9,5\n8.8,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   inspect(m.breusch_pagan().lm_df, content="1")
/// }
/// ```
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
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv("y,x\n1.0,1\n2.9,2\n2.1,3\n5.3,4\n3.9,5\n8.8,6\n")
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   inspect(m.white().lm_df, content="2")
/// }
/// ```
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
  /// Numerator degrees of freedom of `F(df1, df2)`: the residual degrees of
  /// freedom of the second subsample.
  df1 : Double
  /// Denominator degrees of freedom: those of the first subsample.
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
/// `sort_by` (a zero-based column of `x`) orders the observations first (stable
/// sort; without it the data order is used). `split` defaults to `n / 2` and
/// `drop` to `0`. `alternative` selects `Increasing` (default, `P(F(df1, df2) >
/// fvalue)`), `Decreasing`, or `TwoSided`.
/// Raises `RegError::Shape` if `sort_by` is out of range or `drop` is negative,
/// `RegError::TooFewObservations` if either subsample has `<= k` rows, and
/// `RegError::Collinear` if either subsample is rank-deficient.
///
/// ```mbt check
/// test {
///   let df = @data.parse_csv(
///     "y,x\n1,1\n2.1,2\n2.9,3\n4.2,4\n4.8,5\n6.3,6\n6.9,7\n8.1,8\n",
///   )
///   let (m, _) = @regdiag.Ols::from_frame(df, "y", ["x"])
///   let gq = m.goldfeld_quandt(sort_by=1)
///   inspect(gq.split, content="4")
/// }
/// ```
pub fn Ols::goldfeld_quandt(
  self : Ols,
  sort_by? : Int32,
  split? : Int32,
  drop~ : Int32 = 0,
  alternative~ : Alternative = Increasing,
) -> GqTest raise RegError {
  let n = self.nobs
  if drop < 0 {
    raise Shape("drop must be non-negative")
  }
  let order = self.row_order(sort_by)
  let cut = match split {
    Some(s) => s
    None => n / 2
  }
  if cut <= self.k || drop >= n - self.k - cut {
    let nobs2 = if cut >= n { 0 } else { n - cut - drop }
    raise TooFewObservations(
      nobs=if cut < nobs2 { cut } else { nobs2 },
      k=self.k,
    )
  }
  let start2 = cut + drop
  let (y1, x1) = self.subsample(order, 0, cut)
  let m1 = fit_ols(y1, x1, self.names, leverages=false)
  let (y2, x2) = self.subsample(order, start2, n)
  let m2 = fit_ols(y2, x2, self.names, leverages=false)
  let fval = m2.scale() / m1.scale()
  let df1 = m2.df_resid()
  let df2 = m1.df_resid()
  let upper = @dist.f_sf(fval, df1, df2)
  let lower = @dist.f_cdf(fval, df1, df2)
  let pvalue = match alternative {
    Increasing => upper
    Decreasing => lower
    TwoSided => 2.0 * (if lower < upper { lower } else { upper })
  }
  { fvalue: fval, pvalue, df1, df2, split: cut, alternative, }
}
