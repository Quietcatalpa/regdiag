# regdiag

[中文说明：README_zh.md](README_zh.md)

Regression diagnostics for MoonBit: fit OLS, WLS, or 2SLS and get heteroskedasticity, autocorrelation, functional form, collinearity, influence, normality, and structural break tests—each with plain conclusions and statsmodels-verified numbers.

## Quick start for reviewers / 评审快速上手

1. Install [MoonBit](https://www.moonbitlang.com/download) and run `moon version --all`.
   Tested with `moonc v1.0.0-rc2` and `v1.0.0-rc3`.
   安装 MoonBit 后核对编译器版本，参赛要求为 `moonc v1.0.0-rc1` 或更高。
2. Clone the repository and fetch the package index / 克隆仓库，获取包索引:

   ```sh
   git clone https://github.com/Quietcatalpa/regdiag.git
   cd regdiag
   moon update
   ```

3. Run `sh examples/quickstart/run.sh` or, in Windows PowerShell, `.\examples\quickstart\run.ps1`.
   Both scripts normalize CRLF to LF before comparing the CLI output with `examples/quickstart/expected_output.txt`.
   两份脚本统一换行后比较报告，看到 `OK: output matches expected_output.txt` 即为跑通。
   [Request and expected results / 需求与预期结果](examples/quickstart/REQUEST.md)

### Check a changed input

Switch HC3 to ordinary standard errors and verify that the fitted coefficients stay fixed. Fill the single missing wage and check that the sample grows to 30.

With MoonBit, Python 3.9+ and Node.js 22+ on PATH, run
`python scripts/review.py` from the repository root. No pip or npm dependencies
are needed. The [review script](scripts/review.py) checks formatting, warnings,
the exact fixture output and process exit codes. It builds the [in-memory
example](examples/browser/browser.mbt) for JS and runs [the additional
checks](scripts/review.mjs) against that build. Three PASS lines indicate success.
The regular MoonBit test suite is separate.

The CLI prints `error:` and exits with code 2 on invalid requests. Help and
successful requests exit with code 0.

## Install

From your MoonBit project's root (the directory with `moon.mod`), add the module from Mooncakes:

```bash
moon add Quietcatalpa/regdiag
```

Add the two package imports to the `moon.pkg` alongside your source file. For the examples below, use this `cmd/main/moon.pkg` in a project created with `moon new regdiag-demo`:

```moonbit
import {
  "Quietcatalpa/regdiag" @regdiag,
  "Quietcatalpa/regdiag/data" @data,
}

pkgtype(kind: "executable")
```

Use `@regdiag` for models and `@data` for CSV parsing in `.mbt` files.

The numerical packages (`regdiag`, `data`, `dist`, `linalg`) have no external dependencies: Householder QR, Cholesky/Jacobi linear algebra, and the normal, t, chi-square, and F distributions are implemented directly in this module. The CLI executable (`cmd/main`) and runnable example (`examples/wage_influence`) use `moonbitlang/x@0.5.10` for file and argument I/O.

### Use a local checkout offline

Declare the dependency in your `moon.mod` (merge this entry into any existing `import` block):

```moonbit
import {
  "Quietcatalpa/regdiag@0.4.1",
}
```

From your project root, create a `moon.work` containing your project and the regdiag checkout. For an offline checkout with `moonbitlang/x` already available in its `.mooncakes` directory, add that dependency as a local workspace member too:

```bash
moon work init . "/path/to/regdiag"
moon work use "/path/to/regdiag/.mooncakes/moonbitlang/x"
```

Use the same `moon.pkg` imports as above. The workspace resolves the declared modules from those local paths, so the examples can run with `--frozen`.

## Quick start

Replace `cmd/main/main.mbt` with the following program. It fits OLS with HC3 standard errors, skips the unused string column `label`, and drops rows with a missing response or predictor.

```moonbit
///|
fn main {
  let csv =
    #|y,x,label
    #|2,0,a
    #|4,1,b
    #|NA,2,c
    #|8,3,d
    #|9,4,e
    #|12,5,f
    #|14,6,g
    #|21,7,h
  let df = @data.parse_csv(csv, columns=["y", "x"])
  let (model, cases) = @regdiag.Ols::from_frame(df, "y", ["x"])
  println(
    model.summary(
      cov=@regdiag.CovType::HC3,
      y_name="y",
      missing_note=cases.summary(),
      rows=cases.kept,
    ),
  )
}
```

Run it from your project root with `moon run cmd/main`. The report starts with:

```text
Dependent Variable: y
Method: Least Squares
Included observations: 7
Missing values: 1 of 8 rows dropped for missing values (y: 1)
Coefficient covariance: HC3 (heteroskedasticity-robust)
Confidence level: 95%
```

Pass `rows=cases.kept` to report influential observations by their original CSV data row (one-based, excluding the header). This example flags data row 8. Pass `missing_note=cases.summary()` to show dropped-row counts. See [Error handling](#error-handling) for an example that displays a CSV error with its line and column.

## Contents

- [Quick start for reviewers / 评审快速上手](#quick-start-for-reviewers--评审快速上手)
- [Install](#install)
- [Quick start](#quick-start)
- [API at a glance](#api-at-a-glance)
- [Command line & OLS diagnostics](#command-line--ols-diagnostics)
- [Chow test for a specified break](#chow-test-for-a-specified-break)
- [Newey–West (HAC) standard errors](#neweywest-hac-standard-errors)
- [Weighted least squares](#weighted-least-squares)
- [Two-stage least squares (2SLS)](#two-stage-least-squares-2sls)
- [Data format (CSV)](#data-format-csv)
- [Error handling](#error-handling)
- [Exact Durbin-Watson bounds](#exact-durbin-watson-bounds)
- [Numerical accuracy](#numerical-accuracy)
- [How it is verified](#how-it-is-verified)
- [Cook's distance screening benchmark](#cooks-distance-screening-benchmark)
- [Scope and differences from statsmodels](#scope-and-differences-from-statsmodels)
- [Development notes, references, and license](#development-notes-references-and-license)
  - [Third-party projects](#third-party-projects)

## API at a glance

| Call | What it gives |
|---|---|
| `@data.parse_csv(text, na_values=..., columns=...)` | Numeric table; missing cells explicit, bad cells raise line/column errors |
| `df.complete_cases(vars)` | Listwise deletion with kept / dropped rows and per-variable missing counts |
| `Ols::from_frame(df, y, xs, intercept=true)` / `Ols::fit(y, X, names)` | Fitted OLS model; perfect collinearity raises `Collinear(name)` |
| `Wls::from_frame(df, y, xs, weight_name, intercept=true)` / `Wls::fit(y, X, weights, names)` | Weighted fit; wrong weight count raises `WeightLength`, invalid weights raise `InvalidWeight` |
| `Iv2sls::from_frame(df, y, exog=, endog=, instruments=)` / `Iv2sls::fit(...)` | 2SLS with structural residuals and first-stage F per endogenous regressor |
| `m.params`, `m.resid`, `m.fitted`, `m.leverage` | Parameter estimates and per-observation values |
| `m.bse(cov)`, `m.tvalues(cov)`, `m.pvalues(cov)` | Inference for `NonRobust`, `HC0`, `HC1`, `HC2`, `HC3`, `HAC(maxlags=...)` |
| `m.conf_int(cov, alpha=0.05)`, `iv.conf_int(cov=, alpha=0.05)` | Confidence bounds using Student's t (`NonRobust`) or normal (`HC0`–`HC3`, `HAC`) |
| `m.rsquared()`, `rsquared_adj()`, `fvalue(cov)`, `f_pvalue(cov)`, `llf()`, `aic()`, `bic()` | Summary fit statistics |
| `m.breusch_pagan(robust=true)` | Breusch-Pagan heteroskedasticity LM test (chi-square and F forms) |
| `m.white()` | White heteroskedasticity LM test (raises `RegError` if unestimable) |
| `m.goldfeld_quandt(sort_by=, split=, drop=, alternative=)` | Goldfeld-Quandt F test |
| `m.chow(split=, sort_by=)` | Chow F test for coefficient equality across a specified break |
| `m.durbin_watson()`, `m.durbin_watson_test(alpha=0.05)` | Durbin-Watson statistic, exact bounds `d_L` / `d_U`, and decision |
| `m.breusch_godfrey(nlags=)` | Autocorrelation LM and F test |
| `m.ramsey_reset(power=3)` | Fitted-value RESET with nonrobust F and Wald chi-square forms (`power` in `2..=10`) |
| `m.vif()`, `m.condition_number()` | Per-column variance inflation factors and design matrix condition number |
| `m.jarque_bera()` | Residual normality test |
| `m.influence()` | Leverage, studentised residuals, Cook's D, p-values, DFFITS, and DFBETAS |
| `m.wald_f(idx, cov)` | Joint Wald F test that chosen coefficients are zero |
| `dw_critical_bounds(n, k', alpha=0.05)` | Exact Durbin-Watson critical bounds for any `n` and `k'`, in milliseconds |
| `m.summary(cov=, alpha=, ...)`, `m.to_json(cov=, alpha=)`, `m.diagnose(cov=, alpha=)` | OLS text report, JSON report, and diagnostic findings |
| `w.summary(cov=, alpha=, ...)`, `w.to_json(cov=, alpha=)` | WLS text and JSON reports |
| `iv.summary(cov=, alpha=, ...)`, `iv.to_json(cov=, alpha=)` | 2SLS text and JSON reports |

Details on key behaviors:

- `Wls` exposes the same `bse`, `tvalues`, `pvalues`, `conf_int`, `rsquared`, `rsquared_adj`, `fvalue`, and `f_pvalue` methods as `Ols`, plus `w.cov_params(cov)`.
- `HAC(maxlags=...)` takes a `UInt32`; lags beyond the available pairs contribute zero while still entering the Bartlett weight denominator.
- Methods accepting `alpha` require `0 < alpha < 1` and raise `RegError::Shape("alpha must be in (0, 1)")` otherwise (including `NaN`).
- `Ols::{diagnose, summary, to_json}` accept `gq_sort=`, `bg_lags=`, `chow_break=`, and `chow_sort=` (zero-based design column indices; when an intercept is added it occupies index `0`; `chow_sort` requires `chow_break`).
- OLS reports propagate Durbin-Watson errors when the test applies and any errors from an explicitly requested Chow test, report an unestimable White test as unavailable, and omit an unestimable default Breusch-Godfrey test when `bg_lags` is omitted.
- Conclusions flag tests with `p < alpha` and use exact Durbin-Watson bounds at `alpha`; VIF (`> 10`), Cook's D (`> 4/n`), and first-stage F (`< 10`) use their own cutoffs.

## Command line & OLS diagnostics

Unknown option names and flags supplied in place of values are rejected. Use `--instruments` only with `--endog`.

The bundled `examples/wage.csv` dataset contains 526 synthetic wage records with three missing cells.

```bash
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --gq-sort exper --bg-lags 2
```

```text
Dependent Variable: wage
Method: Least Squares
Included observations: 523
Missing values: 3 of 526 rows dropped for missing values (wage: 2, educ: 1)
Coefficient covariance: nonrobust
Confidence level: 95%

Variable           Coefficient    Std. Error   t-Statistic     Prob.      CI Lower      CI Upper
const                -2.620958      0.928654     -2.822320    0.0050     -4.445340     -0.796575
educ                  0.614569      0.060693     10.125861    0.0000      0.495335      0.733803
exper                 0.178991      0.061310      2.919456    0.0037      0.058545      0.299437
expersq              -0.003451      0.001473     -2.342617    0.0195     -0.006346     -0.000557

R-squared                   0.184812    Mean dependent var            6.936711
Adjusted R-squared          0.180100    S.D. dependent var            4.887903
S.E. of regression          4.425915    AIC                          3044.0954
Sum squared resid         10166.5486    BIC                          3061.1337
Log likelihood            -1518.0477    Durbin-Watson stat            1.992695
F-statistic                  39.2209    Prob(F-statistic)             0.000000
Condition number             3521.73

Diagnostics
  Breusch-Pagan (Koenker)     LM = 47.335, df = 3, p = 0.0000
  White                       LM = 54.949, df = 8, p = 0.0000
  Goldfeld-Quandt (sorted by exper) F(258, 257) = 1.227, p = 0.0505
  Durbin-Watson               d = 1.9927, 5% bounds 1.845 / 1.868
  Breusch-Godfrey (2 lags)    LM = 0.120, lags = 2, p = 0.9419
  Ramsey RESET                F(2, 517) = 2.610, p = 0.0745
  Jarque-Bera                 JB = 542.939, skew = 1.549, kurtosis = 6.913, p = 0.0000
  Largest VIF                 14.57 (expersq)
  Cook's distance > 4/n       24 observations: 31, 40, 47, 68, 70, 85, 98, 142, ...

Conclusions
  - Breusch-Pagan (Koenker) (p = 0.0000): heteroskedasticity: use robust standard errors (--robust hc3)
  - White (p = 0.0000): heteroskedasticity (or misspecification): use robust standard errors (--robust hc3)
  - Ramsey RESET (p = 0.0745): fail to reject the specified functional form at the 5% level
  - Jarque-Bera (p = 0.0000): residuals are not normal: small-sample t/F p-values are approximate
  - Largest VIF: strong collinearity: coefficients of collinear regressors are imprecise
  - Cook's distance > 4/n: influential observations: check them for errors and compare the estimates without them
```

### Switching to HC3 robust standard errors

Because Breusch-Pagan and White both reject homoskedasticity (`p = 0.0000`), re-run with `--robust hc3` to switch coefficient inference to HC3 standard errors and the standard normal distribution (the heteroskedasticity conclusions then note that robust HC3 standard errors are already in use):

```powershell
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --bg-lags 2 --robust hc3 | Select-String '^(Coefficient covariance|Variable |educ |exper )'
```

```text
Coefficient covariance: HC3 (heteroskedasticity-robust)
Variable           Coefficient    Std. Error   z-Statistic     Prob.      CI Lower      CI Upper
educ                  0.614569      0.065634      9.363518    0.0000      0.485928      0.743210
exper                 0.178991      0.054210      3.301816    0.0010      0.072742      0.285241
```

### Inspecting influential rows (`Ols::influence()`)

The text report lists up to eight rows with Cook's distance above `4/n` (mapped back to 1-based original CSV data rows via `cc.kept[i] + 1`). To inspect DFBETAS for the most influential observation, run the bundled `examples/wage_influence` program:

```bash
moon run examples/wage_influence
```

```text
Largest Cook's D: data row 394, D = 0.050913 (4/n = 0.007648)
DFBETAS at that row (2/sqrt(n) = 0.087454)
  const: -0.326133
  educ: 0.345709
  exper: 0.096390
  expersq: -0.050350
```

### CLI options

- `--alpha A` sets the confidence level to `1 - A` and the OLS diagnostic significance level to `A` (`0 < A < 1`, default `0.05`).
- `--gq-sort VAR` runs the one-sided Goldfeld-Quandt test for increasing variance after sorting by `VAR` (must appear in `--x`).
- `--bg-lags N` uses `N` lags for Breusch-Godfrey (`N >= 1` leaving residual degrees of freedom in the auxiliary regression; default `min(10, n / 5)`).
- `--json` outputs JSON with `alpha`, per-coefficient `ci_low`/`ci_high`, and (for OLS when requested) `gq`, `bg_lags`, and `chow`.
- `--no-intercept` fits without a constant column.
- Reports always use the nonrobust Ramsey RESET F test with fitted values squared and cubed, omitting RESET if the augmented fit is undefined.

## Chow test for a specified break

Use `--chow-break N` to test whether all OLS coefficients are equal before and after `N` complete observations (in fitted row order, or sorted in stable ascending order by `--chow-sort VAR` from `--x`). Each segment must have more observations than coefficients and full column rank. The test uses classical pooled-variance F even when the coefficient table uses robust covariance, and raises a usage error with WLS or 2SLS.

```bash
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --chow-break 260 --chow-sort educ
```

```text
Included observations: 523
  Chow                        F(4, 515) = 1.289, break after 260 observations, sorted by educ, p = 0.2731
  - Chow (p = 0.2731): fail to reject equality of the coefficients across the break at the 5% level
```

With `--json`, the top-level `chow` object provides `split`, `sort_by` (variable name or `null`), `fvalue`, `df1`, `df2`, and `pvalue`, and the `diagnostics` entry carries the verdict in `advice`.

## Newey–West (HAC) standard errors

Use `--robust hac` with OLS, WLS or 2SLS. Observations are ordered as in the complete-case sample (missing rows are skipped). `--hac-lags N` accepts `0 <= N < n` (`0` equals HC0); when omitted, the lag count defaults to `floor(4 * (n / 100)^(2 / 9))` as in statsmodels' `cov_hac`. Inference uses Bartlett weights, `use_correction=False`, `use_t=False`, and the standard normal distribution.

```bash
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --robust hac --hac-lags 4
```

```text
Coefficient covariance: HAC (Newey-West, 4 lags)
Confidence level: 95%

Variable           Coefficient    Std. Error   z-Statistic     Prob.      CI Lower      CI Upper
const                -2.620958      0.939963     -2.788363    0.0053     -4.463251     -0.778664
educ                  0.614569      0.067417      9.115970    0.0000      0.482434      0.746703
exper                 0.178991      0.057749      3.099484    0.0019      0.065806      0.292176
expersq              -0.003451      0.001407     -2.452720    0.0142     -0.006209     -0.000693
```

## Weighted least squares

Use `--weights VAR` to fit WLS with finite, strictly positive precision weights. Rows missing the response, a predictor, or the weight are dropped and counted in the text report. With `HC0`–`HC3` or `HAC`, coefficient tests use the standard normal distribution and the overall F is a Wald F (omitted in text and `null` in JSON when undefined, e.g., intercept-only or implicit-intercept robust models).

```bash
moon run cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --weights educ --robust hc3 --alpha 0.10
```

```text
Dependent Variable: wage
Method: Weighted Least Squares (WLS)
Weight variable: educ
Included observations: 523
Missing values: 3 of 526 rows dropped for missing values (wage: 2, educ: 1)
Coefficient covariance: HC3 (heteroskedasticity-robust)
Confidence level: 90%

Variable           Coefficient    Std. Error   z-Statistic     Prob.      CI Lower      CI Upper
const                -3.067803      1.089321     -2.816252    0.0049     -4.859577     -1.276029
educ                  0.640239      0.075693      8.458351    0.0000      0.515735      0.764743
exper                 0.198253      0.065268      3.037538    0.0024      0.090897      0.305608
expersq              -0.003979      0.001568     -2.536647    0.0112     -0.006559     -0.001399

R-squared                   0.164541
Adjusted R-squared          0.159711
F-statistic                  25.6037
Prob(F-statistic)           0.000000
```

For the library version, use the same package imports and replace `cmd/main/main.mbt` with this program. The fourth argument to `Wls::from_frame` is the name of the precision-weight column. Use `alpha=0.10` for 90% confidence intervals.

```moonbit
///|
fn main {
  let csv =
    #|y,x,weight
    #|2,0,1
    #|4,1,2
    #|5,2,NA
    #|8,3,3
    #|9,4,2
    #|12,5,4
    #|14,6,1
    #|15,7,2
  let df = @data.parse_csv(csv)
  let (model, cases) = @regdiag.Wls::from_frame(df, "y", ["x"], "weight")
  println(
    model.summary(
      cov=@regdiag.CovType::HC3,
      y_name="y",
      missing_note=cases.summary(),
      alpha=0.10,
    ),
  )
}
```

Run `moon run cmd/main`. The report starts with:

```text
Dependent Variable: y
Method: Weighted Least Squares (WLS)
Weight variable: weight
Included observations: 7
Missing values: 1 of 8 rows dropped for missing values (weight: 1)
Coefficient covariance: HC3 (heteroskedasticity-robust)
Confidence level: 90%
```

## Two-stage least squares (2SLS)

By default, 2SLS uses classical structural standard errors and Student t tests.
Add `--robust hc0`, `hc1`, `hc2`, `hc3` or `hac` for asymptotic normal inference.
The point estimates, first-stage R² and conventional excluded-instrument F tests
stay fixed. The first-stage warning at F < 10 is a heuristic.

```sh
moon run cmd/main -- --data examples/iv.csv --y y --x w --endog x --instruments z1,z2 --robust hc3 --json
```

On this synthetic sample, the coefficient of x is 1.998377 and its HC3 standard
error is 0.032741. A model without exogenous regressors leaves out `--x`. The API accepts `iv.bse(cov=HC3)`, `iv.pvalues(cov=HC3)`
and `iv.cov_params(HC3)`. These options are in the repository version.

For projected regressors H = Pz X, use A = (HᵀH)⁻¹Hᵀ and structural residuals
u = y − Xb. HC0 computes A diag(u²) Aᵀ. HC1 multiplies this by n/(n−k).
HC2 and HC3 divide u² by (1−h) and (1−h)² using h = diag(H A), the
second-stage projected-design leverage. At unit leverage these corrections
are undefined (NaN in the API, null in JSON). HAC applies the Bartlett
kernel to the same structural scores in complete-case row order.
[Tests](iv_test.mbt) compare the full covariance matrices with independent
SVD calculations and check the X = Z special case against OLS.

In the library API, `exog` lists exogenous regressors, `endog` lists endogenous regressors, and `instruments` lists excluded instruments. Exogenous regressors are included in both stages automatically. Replace `cmd/main/main.mbt` with this program and run `moon run cmd/main`:

```moonbit
///|
fn main {
  let csv =
    #|y,w,x,z1,z2
    #|3.1,1,1.1,1,0
    #|4.9,0,2,2,1
    #|7.2,1,2.9,3,0
    #|8.8,0,4.1,4,2
    #|11.1,1,5,5,1
    #|13.2,0,6.3,6,0
    #|14.7,1,6.9,7,2
    #|17.4,0,8.2,8,1
  let df = @data.parse_csv(csv)
  let (model, cases) = @regdiag.Iv2sls::from_frame(
    df,
    "y",
    exog=["w"],
    endog=["x"],
    instruments=["z1", "z2"],
  )
  println(model.summary(y_name="y", missing_note=cases.summary()))
}
```

The report ends with the first-stage test for the excluded instruments:

```text
First stage
  x: R-squared = 0.9990, F(2, 4) = 1872.801, p = 0.0000
```

## Data format (CSV)

`regdiag` reads UTF-8 CSV tables with `@data.parse_csv` and `--data FILE.csv`. Excel saves plain "CSV" in the system code page (GBK on Chinese Windows). When that garbles a name or number the model needs, the CLI says so and asks for "CSV UTF-8 (Comma delimited)".

### Supported

* **Header and whitespace.** The first non-blank record is the header. Leading and trailing whitespace is trimmed from header names (quoted and unquoted) before duplicate checks (`DuplicateColumn`) and lookup, and from data cells before missing-marker matching and numeric parsing.
* **UTF-8 BOM.** A leading UTF-8 BOM (`\u{FEFF}`) at the start of the input is stripped; BOM characters later in the file are kept as cell text.
* **RFC 4180 quoting.** Fields enclosed in `"` may contain commas, doubled quotes (`""` representing a literal `"`), and embedded `LF`, `CR`, or `CRLF` line breaks; leading spaces before an opening `"` are preserved inside the field (differing slightly from Python `csv` defaults, though trimmed before header matching and numeric parsing).
* **Line endings and blank lines.** `LF` (`\n`), `CRLF` (`\r\n`), and `CR` (`\r`) record endings are supported, with or without a trailing newline. Unquoted blank or whitespace-only lines anywhere in the file are skipped; quoted empty fields (`""`) are preserved as empty cells.
* **Missing-value markers.** After trimming, cells matching `""`, `"NA"`, `"N/A"`, `"NaN"`, `"nan"`, `"."`, `"NULL"`, or `"null"` (`@data.default_na_values`) are recorded as missing rather than `0.0`.
  * Library: `@data.parse_csv(text, na_values=..., columns=...)` replaces the default marker list with `na_values` and, when `columns` is given, converts only those columns (in header order) while still checking every record's field count.
  * CLI: `--na TOKENS` replaces the default markers with a comma-separated, trimmed list (for example `--na "NA,.,-999,"`). The CLI converts only the columns required by the requested model, ignoring unused text/label columns unless a row has the wrong number of fields.
* **Line- and column-aware errors.** Empty or headerless input raises `EmptyInput`; duplicate trimmed headers raise `DuplicateColumn`; missing requested columns raise `UnknownColumn`; unclosed quotes raise `UnterminatedQuote(line~)` at the opening physical line; rows whose field count differs from the header raise `RaggedRow(line~, fields~, expected~)`; and non-numeric cells in converted columns raise `NotNumeric(line~, column~, text~)`.

### Not supported

* **Headerless CSVs.** The first non-blank record is always treated as column names.
* **Other delimiters, comments, or encodings.** Tabs (`TSV`), semicolons, `#` comment lines, and non-UTF-8 encodings (such as UTF-16 or GBK) are not supported.
* **Non-finite or formatted numbers.** `inf` and `-inf` raise `NotNumeric`, and `NaN` is accepted only as a missing marker. Thousands separators (`1,234.56`), currency symbols, and percent signs are not stripped.
* **Text columns in `DataFrame`.** `DataFrame` stores `Double` values and missing flags only; non-numeric label columns can be skipped via `columns=` or the CLI.
* **Streaming.** `parse_csv` takes the complete CSV `String` in memory rather than streaming line by line.

## Error handling

| Error type | Package | Raised when |
|---|---|---|
| `DataError` | `data` | Empty CSV, unterminated quote, ragged row, duplicate/unknown column, or non-numeric cell |
| `LinalgError` | `linalg` | Incompatible matrix/vector shapes (`BadShape`) or rank-deficient QR/Cholesky pivot (`RankDeficient`) |
| `RegError` | `regdiag` | Collinear regressor (`Collinear`), too few observations (`TooFewObservations`), or invalid `alpha`/split/lag/index (`Shape`) |
| `WeightError` | `regdiag` | WLS weight vector length mismatch (`WeightLength`) or nonpositive/nonfinite weight (`InvalidWeight`) |
| `CliError` | `cli` | Invalid flags, unreadable file, CSV error, or unestimable model (`Usage(msg)`) |

Catch errors in your entry point to display their details. For this CSV-only example, replace the `@regdiag` import in `cmd/main/moon.pkg` with `"moonbitlang/core/debug",` and keep the `@data` import. Run this `cmd/main/main.mbt` with `moon run cmd/main`:

```moonbit
///|
fn main {
  let _ = @data.parse_csv("y,x\n1,oops\n") catch {
    @data.NotNumeric(line~, column~, text~) => {
      println(
        "CSV line \{line}, column \{column}: expected a number, got \{text}",
      )
      return
    }
    err => {
      println("CSV error: \{@debug.to_string(err)}")
      return
    }
  }
}
```

```text
CSV line 2, column x: expected a number, got oops
```

CSV errors use one-based physical line numbers, which include the header and blank lines. For `Wls::from_frame`, `@regdiag.InvalidWeight(row~)` gives a zero-based index into the original data records. Display `row + 1` to use the same numbering as the OLS report.

## Exact Durbin-Watson bounds

Textbooks print Durbin-Watson critical values in tables for a few `(n, k')` pairs. `regdiag` computes them for any `n` and `k'`: each bound is a ratio of quadratic forms in normal variables whose weights are the eigenvalues `2(1 - cos(pi * j / n))` of the Durbin-Watson matrix; its distribution is evaluated with Imhof's (1961) inversion integral (adaptive Gauss-Kronrod quadrature) and the critical value is found by Illinois regula falsi. Results agree with an independent SciPy computation to `1e-10` and reproduce the published Savin-White (1977) table:

| n | k' | d_L | d_U |
|---|---|---|---|
| 20 | 1 | 1.201 | 1.411 |
| 30 | 2 | 1.284 | 1.567 |
| 50 | 2 | 1.462 | 1.628 |
| 100 | 1 | 1.654 | 1.694 |

The integrand needs `sum atan(l_j u)` and `sum ln(1 + l_j^2 u^2)` over all `n - k` eigenvalues. Over the whole spectrum, `prod (1 - i u l_j)` is the determinant of a tridiagonal Toeplitz matrix with a closed form, so `regdiag` evaluates both sums in `O(k)` and the bounds stay exact at any sample size. Both bounds for `k' = 3`, release mode on the author's Windows laptop:

| n | Every eigenvalue (0.3.0) | Closed form, wasm-gc | Closed form, JS |
|---:|---:|---:|---:|
| 1,000 | 449 ms | 4.8 ms | 6.9 ms |
| 5,000 | 8,047 ms | 5.0 ms | 9.6 ms |
| 100,000 | – | 5.1 ms | 8.3 ms |

## Numerical accuracy

`regdiag` solves least squares by Householder QR and never forms `X'X` to get coefficients or standard errors. The [NIST Statistical Reference Datasets](https://www.itl.nist.gov/div898/strd/lls/lls.shtml) are the standard test of this: eleven linear regressions with certified values, several of them built to break regression software. The table shows the smallest number of correct significant digits over all coefficients and all standard errors (15 is the maximum; statsmodels 0.15.0 with its default pseudo-inverse solver):

| Problem | Coefficients: regdiag | statsmodels | Standard errors: regdiag | statsmodels |
|---|---:|---:|---:|---:|
| Norris | 13.3 | 13.0 | 13.9 | 13.8 |
| Pontius | 12.2 | 6.2 | 12.7 | 9.2 |
| NoInt1 | 14.7 | 14.7 | 15.0 | 15.0 |
| NoInt2 | 15.0 | 15.0 | 15.0 | 14.8 |
| Filip | 7.5 | 0.0 | 7.4 | 0.0 |
| Longley | 13.0 | 10.9 | 12.3 | 12.6 |
| Wampler1 | 9.5 | 9.4 | – | – |
| Wampler2 | 12.6 | 10.2 | – | – |
| Wampler3 | 9.5 | 9.4 | 13.6 | 10.2 |
| Wampler4 | 7.8 | 8.0 | 13.6 | 10.2 |
| Wampler5 | 5.8 | 6.0 | 13.6 | 10.2 |

Wampler1 and Wampler2 are exact fits, so their standard errors are zero. Filip is a tenth-degree polynomial. Reproduce the table with `python tools/nist_strd.py`, which downloads the data from NIST (they are not redistributed here).

The regular test suite holds this accuracy in place with eight ill-conditioned designs whose reference values come from exact rational arithmetic instead of another program: Longley, Wampler1–5, a quadratic in calendar years and regressors that differ by twelve orders of magnitude (`tools/gen_exact_golden.py`).

## How it is verified

The library test suite passes on all four MoonBit backends: `wasm-gc`, `js` (Node.js), `wasm` and `native`. CI runs it on each of them on Ubuntu. The quick start and the tests also run on Windows and on ARM Linux (`native` included). CLI tests use an injected file reader. Running the `cmd/main` executable and the `examples/wage_influence` example requires a host that provides file access through `moonbitlang/x/fs`.

`tools/gen_golden.py` (pinned versions in `tools/requirements.txt`) writes reference values to `testdata/golden/` and `*_golden_gen_test.mbt`, and `tools/gen_csv_golden.py` generates `testdata/golden/csv/records.json` and `data/csv_golden_gen_test.mbt` from Python's `csv` module. All checks below run on each tested backend:

* **CSV parser** — 8 record-splitting fixtures in `data/csv_golden_gen_test.mbt` (quoted commas, escaped quotes, UTF-8 BOM, CRLF, trailing blank lines, embedded CR/LF/CRLF in quotes, quoted empty records, and combined Excel-style inputs) checked against Python's `csv.reader`, plus 18 unit tests in `data/data_test.mbt` and CLI tests for `--na` and unused text columns.
* **Reviewer quick start** — one OLS/HC3 case checks coefficient inference, R², and both heteroskedasticity p-values against statsmodels 0.15.0 and SciPy 1.15.3 within a relative `1e-9`, plus key lines from [expected_output.txt](examples/quickstart/expected_output.txt).
* **Distributions** — 294 values of log-gamma, incomplete gamma/beta, normal, t, chi-square, and F tails from SciPy 1.15.3 agree to a relative `1e-11`, including far tails such as `P(chi2_1 > 300) ~= 1e-67`.
* **OLS** — 6 synthetic data sets × 5 covariance types against statsmodels 0.15.0: coefficients, standard errors, t/z, p-values, confidence intervals, F, R², AIC, BIC, log-likelihood, and condition number within a relative `1e-9`, plus Wald F checks on `small20`.
* **WLS** — 4 data sets × 5 covariance types against statsmodels 0.15.0 (including `examples/wage.csv` with `educ` weights, missing weights, no-intercept, and implicit-intercept designs) within a relative `1e-9`, verified in both API and JSON outputs.
* **HAC** — OLS on `small20`, `ar1_100`, and `examples/wage.csv`, and WLS on `examples/wage.csv` with `educ` weights across explicit lags (0–24) and statsmodels default `maxlags=None` (checked via full `cov_params` matrices and CLI default lag resolution) against statsmodels 0.15.0 within a relative `1e-9`.
* **Diagnostics** — Breusch-Pagan, White (including duplicate product columns), Goldfeld-Quandt, Durbin-Watson, Breusch-Godfrey (1–10 lags), VIF, Jarque-Bera, and full leave-one-out influence tables against statsmodels within `1e-9`.
* **Ramsey RESET** — F and Wald chi-square results against statsmodels 0.15.0 `linear_reset` (`test_type="fitted"`, nonrobust, powers 2, 3, 4) across four data sets within a relative `1e-9`.
* **Chow** — 12 cases across four data sets within a relative `1e-9` against pooled/separate statsmodels 0.15.0 fits and `scipy.stats.f.sf`.
* **2SLS** — over-identified, just-identified, and weak-instrument designs against statsmodels `IV2SLS`, plus first-stage F against `OLS.f_test`.
* **Coefficient confidence intervals** — 159 fit, covariance, and alpha combinations (`0.01`, `0.05`, `0.10`) across OLS, WLS, and 2SLS within a relative `1e-9`.
* **Ill-conditioned designs** — coefficients, classical and HC3 standard errors of eight designs against exact rational arithmetic, each number within a relative tolerance between `1e-11` (Longley) and `1e-4` (Wampler5, whose coefficients are 1 under noise of order `1e7`).
* **Durbin-Watson bounds** — against SciPy (`quad` + `brentq`, one eigenvalue at a time) for `n` from 15 to 50,000, the published Savin-White table, and the direct eigenvalue sum.
* **Random differential tests** — 216 generated cases from NumPy's PCG64 generator with seed `20261212` run as part of `moon test`. The suite covers 84 OLS, 72 WLS, and 60 2SLS designs with 18–64 observations, 1–6 coefficients, with and without intercepts, and varied collinearity, heteroskedasticity, and serial correlation.
  * Every OLS and WLS design checks NonRobust, HC0–HC3, and Bartlett HAC with a sampled lag from 0–8, including full covariance matrices, coefficient inference, and overall F tests. The 2SLS cases check classical structural inference and first-stage statistics with one or two endogenous regressors and just- or over-identified designs. Confidence levels are sampled at 90%, 95%, and 99%.
  * OLS cases check Wald F, Breusch-Godfrey, Goldfeld-Quandt in all three directions (one-sided p-values from SciPy, see [below](#where-the-numbers-differ-from-statsmodels)), Chow, Ramsey RESET, Jarque-Bera, VIF, and per-observation influence. Designs with intercepts also check both Breusch-Pagan variants, White, and the exact Durbin-Watson bounds via SciPy. The Durbin-Watson statistic is checked in every OLS case.
  * The suite uses the existing `1e-9` relative tolerance and near-zero vector floor, and `1e-8` for exact Durbin-Watson bounds. Degrees of freedom, counts, and decisions are checked exactly. For one-predictor designs without an intercept, regdiag returns VIF 1, the value for an empty auxiliary model, which statsmodels does not evaluate. The random DFBETAS fixtures use the statsmodels SVD pseudoinverse to compute the coefficient changes directly and statsmodels leave-one-out estimates for the residual variances. This avoids cancellation when statsmodels subtracts nearly equal coefficients in its DFBETAS property.

```bash
python -m pip install -r tools/requirements.txt   # only to regenerate golden data
python tools/gen_golden.py
moon fmt
moon test --target wasm-gc
moon test --target js
moon test --target wasm
```

### Coverage

Measure line coverage across the core library packages with:

```bash
moon test --enable-coverage
moon coverage analyze
moon coverage report
```

## Performance against statsmodels

Run `python tools/compare.py` with [the pinned dependencies](tools/requirements.txt)
and MoonBit dependencies cached. [Recorded output](tools/compare/results.csv).
Measured on the author's Windows laptop, Moon 0.1.20261207, Node 24.15.0,
release mode, NumPy 2.2.6 and SciPy 1.15.3. Both sides use the same synthetic
inputs (multiplicative generator, seed 20261212, multiplier 48271, modulus
2147483647). Times exclude input generation, startup and compilation. We use
one warmup and the median of three measurements, with single-threaded BLAS.

Each run fits OLS with k columns including the intercept, then evaluates
Breusch–Pagan, White, Durbin–Watson, Breusch–Godfrey (10 lags), RESET (power 3),
Jarque–Bera, VIF and influence diagnostics. Both implementations use closed-form
case deletion for DFBETAS and DFFITS (NumPy on the statsmodels 0.15.0 side).
We exclude exact DW bounds, which have no matching statsmodels call, and report
formatting. Ten numerical checks per case must agree within 1e-8 absolute/relative
tolerance before the script prints a row.

| n | k | statsmodels (ms) | wasm-gc (ms) | JS (ms) |
|---:|---:|---:|---:|---:|
| 1000 | 5 | 8.3317 | 3.4682 | 8.6010 |
| 1000 | 10 | 17.7038 | 6.5933 | 28.8916 |
| 10000 | 5 | 37.7865 | 30.1598 | 68.7739 |
| 10000 | 10 | 129.0427 | 98.8865 | 242.0142 |
| 100000 | 5 | 403.9591 | 287.9513 | 713.5767 |
| 100000 | 10 | 1498.5149 | 1491.4285 | 2600.9986 |

In this run wasm-gc was no slower than statsmodels at any size. On the larger
designs the two are close enough that the order can change from run to run.
JS took up to about twice as long as Python. This is a comparison of the whole
battery, not just fitting.

## Cook's distance screening benchmark

The report scans the fitted rows once, counts distances greater than `4/n`, and keeps the first eight matching rows for display (`O(n)` time, `O(1)` extra space). `Ols::influence()` provides the complete per-observation diagnostics.

Run `python tools/bench_cooks.py` with Moon and Node on `PATH` (it runs `moon run --release --target js --deny-warn cmd/auditbench` in a temporary copy). On Windows x64 with Moon 0.1.20261207 and Node 24.15.0, all 11,000 Cook's distance bit patterns matched between the former full-`influence()` path and the single-pass screen (median ms/call over nine alternating groups after warm-up):

| n | k | Hits | Former median (ms/call) | Current median (ms/call) |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 8 | 13 | 0.49740000 | 0.00396600 |
| 10,000 | 24 | 62 | 16.97291250 | 0.03710200 |

## Scope and differences from statsmodels

### Not in scope

* GLM, logit / probit, and other non-linear models
* Panel data (fixed / random effects), clustered standard errors
* Time-series models (ARIMA, VAR, GARCH)
* Plotting

### Where the numbers differ from statsmodels

* **One-sided Goldfeld-Quandt p-values.** The statistic is `s2^2 / s1^2`, so its null distribution is `F(df of the second subsample, df of the first)`. statsmodels 0.15.0 swaps the two in both one-sided p-values, although its own `df_fval` and two-sided p-value use this order. The results agree when the subsamples have equal size. With 10 and 16 observations, three coefficients and `F = 2.5`, the p-value is 0.114 and statsmodels returns 0.073.
* **Ill-conditioned designs.** See [Numerical accuracy](#numerical-accuracy).
* **Collinearity threshold.** A column is treated as collinear when its QR pivot falls below `1e-10` of its norm. Nearly collinear (but not exact) designs are fitted and reported with a large VIF and condition number rather than rejected. statsmodels uses a pseudo-inverse instead and silently returns minimum-norm coefficients for exactly collinear designs.
* **Goldfeld-Quandt ordering.** Ties in the sorting column keep their original order (stable sort); statsmodels uses an unstable `argsort`, so results can differ when the sorting column has ties.

### Related packages

[`moonbitstack/moonstat`](https://mooncakes.io/docs/moonbitstack/moonstat) covers general statistics on mooncakes.io: distributions, hypothesis tests, generalized linear models and OLS/WLS fits with classical or HC covariance. `regdiag` is about the regression report: whether the assumptions behind a fit hold (heteroskedasticity, autocorrelation, functional form, structural breaks, collinearity, influence), standard errors that survive when they do not, including HAC, and instrumental variables with first-stage diagnostics.

## Development notes, references, and license

### Development notes

AI tools were used to help write code, tests, and documentation. The choice of tests, the decision to follow statsmodels' definitions, the closed-form influence measures, the exact Durbin-Watson bounds, and the verification method are the author's, and every result is checked by the tests above.

### Third-party projects

This is an independent implementation. No source code is copied from the projects below.

| Project | License | Used for |
|---|---|---|
| [statsmodels 0.15.0](https://github.com/statsmodels/statsmodels/tree/v0.15.0) | [BSD-3-Clause](https://github.com/statsmodels/statsmodels/blob/v0.15.0/LICENSE.txt) | Definitions and defaults to match (`OLS`, `WLS` and its HC covariance, `cov_hac`, `conf_int`, the diagnostic tests), the reference results in `testdata/golden/`, and the public-domain `longley` data |
| [SciPy 1.15.3](https://github.com/scipy/scipy/tree/v1.15.3) | [BSD-3-Clause](https://github.com/scipy/scipy/blob/v1.15.3/LICENSE.txt) | Reference values and quantiles of the distributions |
| [NumPy 2.2.6](https://github.com/numpy/numpy/tree/v2.2.6) | [BSD-3-Clause](https://github.com/numpy/numpy/blob/v2.2.6/LICENSE.txt) | Seeded synthetic data (`Generator` with `PCG64`) in `testdata/golden/random/` |
| [Python `csv`](https://docs.python.org/3/library/csv.html) | [PSF-2.0](https://docs.python.org/3/license.html) | Record splitting to compare with, in `tools/gen_csv_golden.py` |
| [QUADPACK `qk15`](https://www.netlib.org/quadpack/) | public domain | Nodes and weights of the Gauss–Kronrod rule in `dw_bounds.mbt` |
| [MoonBit core](https://github.com/moonbitlang/core), [`moonbitlang/x` 0.5.10](https://mooncakes.io/docs/moonbitlang/x) | [Apache-2.0](https://github.com/moonbitlang/core/blob/main/LICENSE) | Run-time dependencies |

`examples/wage.csv`, `examples/quickstart/wage.csv`, the inline CSV examples and the synthetic fixtures were made for this project and share its MIT license.

### References

* J. M. Wooldridge, *Introductory Econometrics: A Modern Approach* — OLS, robust inference, 2SLS.
* J. G. MacKinnon, H. White (1985), "Some heteroskedasticity-consistent covariance matrix estimators with improved finite sample properties", *Journal of Econometrics* 29 — HC1–HC3.
* T. S. Breusch, A. R. Pagan (1979); R. Koenker (1981) — Breusch-Pagan test and its studentised form.
* H. White (1980), "A heteroskedasticity-consistent covariance matrix estimator and a direct test for heteroskedasticity", *Econometrica* 48.
* W. K. Newey, K. D. West (1987), "A Simple, Positive Semi-definite, Heteroskedasticity and Autocorrelation Consistent Covariance Matrix," *Econometrica* 55(3), 703–708 (© The Econometric Society; [DOI](https://doi.org/10.2307/1913610)).
* S. M. Goldfeld, R. E. Quandt (1965), "Some tests for homoscedasticity", *JASA* 60.
* G. C. Chow (1960), "Tests of Equality Between Sets of Coefficients in Two Linear Regressions," *Econometrica* 28(3), 591–605 (© The Econometric Society; [DOI](https://doi.org/10.2307/1910133)).
* J. Durbin, G. S. Watson (1950, 1951), *Biometrika*; N. E. Savin, K. J. White (1977), *Econometrica* 45 — tables; J. P. Imhof (1961), *Biometrika* 48.
* T. S. Breusch (1978); L. G. Godfrey (1978) — LM test for autocorrelation.
* J. B. Ramsey (1969), "Tests for Specification Errors in Classical Linear Least-Squares Regression Analysis," *JRSS-B* 31(2), 350–371 ([DOI](https://doi.org/10.1111/j.2517-6161.1969.tb00796.x)).
* C. M. Jarque, A. K. Bera (1980), *Economics Letters* 6.
* R. D. Cook (1977), *Technometrics* 19; D. A. Belsley, E. Kuh, R. E. Welsch (1980), *Regression Diagnostics* — influence measures and Cook screening synthetic fixtures (MIT).
* C. Lanczos (1964) — log-gamma approximation; continued fractions for the incomplete gamma and beta functions as in *Numerical Recipes* (re-implemented, not copied).
* J. W. Longley (1967), "An Appraisal of Least Squares Programs for the Electronic Computer from the Point of View of the User", *JASA* 62, 819–841 — employment data in `testdata/golden/exact/` and `exact_golden_gen_test.mbt`, public domain, taken from the `longley` data set of statsmodels.
* R. H. Wampler (1970), "A Report on the Accuracy of Some Widely Used Least Squares Computer Programs", *JASA* 65, 549–565 — the polynomial test problems and their noise vector, generated in `tools/gen_exact_golden.py`. The other ill-conditioned designs there are synthetic and MIT licensed.
* NIST Statistical Reference Datasets — certified values, read from [nist.gov](https://www.itl.nist.gov/div898/strd/) by `tools/nist_strd.py` and not included in the repository.
* R. Piessens, E. de Doncker-Kapenga, C. W. Überhuber, D. K. Kahaner (1983), *QUADPACK* — the Gauss–Kronrod rule.
* IETF [RFC 4180](https://www.rfc-editor.org/rfc/rfc4180) — the CSV format.

### License

MIT — see [LICENSE](LICENSE).
