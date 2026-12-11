# regdiag

Regression diagnostics for MoonBit: fit OLS, WLS or 2SLS and get the tests an econometrics course (or a
referee) asks for — robust standard errors, heteroskedasticity, autocorrelation, functional form,
collinearity, influential observations, normality and structural breaks — each with a plain conclusion, and every
number checked against statsmodels.

## Quick start for reviewers / 评审快速上手

1. Install MoonBit / 安装 MoonBit。Run `moon version`. Verified with `moon 0.1.20261207`.
   [MoonBit download / 下载 MoonBit](https://www.moonbitlang.com/download)
2. Clone the repository / 克隆仓库。

   ```sh
   git clone https://github.com/Quietcatalpa/regdiag.git
   cd regdiag
   ```

3. Run `sh examples/quickstart/run.sh` or, in Windows PowerShell, `.\examples\quickstart\run.ps1`.
   Both scripts normalize CRLF to LF before comparing the expected report with the CLI output.
   两份脚本统一换行后比较报告，看到 `OK: output matches expected_output.txt` 即为跑通。
   [Request and expected results / 需求与预期结果](examples/quickstart/REQUEST.md)

## About regdiag

MoonBit can already fit a linear regression (`moonbitstack/moonstat` has OLS and GLM), but none of
the 4 375 packages on mooncakes.io (checked 2026-12-10) offers the checks that come after the fit:
Breusch-Pagan, White, Goldfeld-Quandt, Durbin-Watson, Breusch-Godfrey, HC0–HC3, HAC, VIF, Cook's
distance, DFBETAS, Jarque-Bera or 2SLS. This library fills that gap with no dependencies: the
matrix code (Householder QR) and the t / F / χ² distributions are written here, so every step
behind a reported number can be read.

> Status: all features below are implemented and tested (MoonBit Hackathon 2026, December round).

## Install

```bash
moon add Quietcatalpa/regdiag
```

## Quick start

```moonbit
let df = @data.parse_csv(csv_text)                       // NA cells stay missing, never zero
let (m, cc) = @regdiag.Ols::from_frame(df, "wage", ["educ", "exper", "expersq"])
println(m.summary(cov=HC3, y_name="wage", missing_note=cc.summary(), rows=cc.kept))
```

### Command line

The bundled example contains 526 synthetic wage records with three missing cells.

```bash
moon run --frozen cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --gq-sort exper --bg-lags 2
```

The command prints the following report.

```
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
  Goldfeld-Quandt (sorted by exper) F(257, 258) = 1.227, p = 0.0505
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
  - Cook's distance > 4/n: influential observations: check them and re-estimate without them
```

* `--alpha A` sets the confidence level to `1 - A` and the OLS diagnostic significance level to `A`.
  It accepts `0 < A < 1` and defaults to `0.05` (95% confidence intervals).
* `--gq-sort VAR` runs the one-sided Goldfeld-Quandt test for increasing variance after sorting
  by `VAR`, which must be listed in `--x`. The report shows F, both degrees of freedom, and the
  p-value. The conclusions include a recommendation when `p < alpha`.
* `--bg-lags N` uses `N` lags for Breusch-Godfrey. `N` must be a positive integer and leave residual
  degrees of freedom in the auxiliary regression. The default is `min(10, n / 5)` using integer division.

With `--json`, the report includes `alpha` and each coefficient includes `ci_low` and `ci_high`.
For OLS, the JSON report also includes `gq` and `bg_lags` when their
respective options are supplied. `gq` contains the sort variable, F statistic, degrees of freedom,
and p-value, or is `null` if the test cannot be estimated.

Re-running with `--robust hc3` switches the table to HC3 standard errors and uses the standard
normal distribution for z tests and confidence intervals. The heteroskedasticity conclusions
say "robust HC3 standard errors are already in use".
`--endog x --instruments z1,z2` fits 2SLS with classical standard errors and reports the first-stage
F, with a warning below 10. Its JSON report includes `first_stage`. Passing `--robust` with 2SLS
raises a usage error.

Reports use the nonrobust Ramsey RESET F test with fitted values squared and cubed, even when
the coefficient table uses robust standard errors. They omit RESET when the augmented fit is undefined.

### Chow test for a specified break

Use `--chow-break N` to test whether all OLS coefficients are equal before and after a specified
break. The first segment contains the first `N` complete observations in the fitted row order.
With `--chow-sort VAR`, the rows are first sorted in ascending order by a variable from `--x`,
keeping the original order for ties. Each segment needs more observations than coefficients,
counting the intercept when present, and a full-rank design. The classical F test uses common
error variance across the two segments, even when the coefficient table uses robust covariance.

```bash
moon run --frozen cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --chow-break 260 --chow-sort educ
```

The CLI prints these lines in the report.

```text
Included observations: 523
  Chow                        F(4, 515) = 1.289, break after 260 observations, sorted by educ, p = 0.2731
  - Chow (p = 0.2731): fail to reject equality of the coefficients across the break at the 5% level
```

The conclusion uses `--alpha`. With `--json`, the top-level `chow` object contains
`split`, `sort_by` (the variable name or `null` for row order), `fvalue`, `df1`, `df2` and `pvalue`.
The Chow entry in `diagnostics` contains the conclusion in `advice`.
The CLI raises a usage error for either Chow option with WLS or 2SLS.

### Newey–West (HAC) standard errors

Use `--robust hac` with OLS or WLS. For time-series data, put observations in time order before
fitting. Lags count consecutive rows in the complete-case sample, so missing rows are skipped.
With `--hac-lags N`, choose an integer from zero through `n - 1`, where `n` is the number of
complete observations. Zero gives HC0. When omitted, the lag count is
`floor(4 * (n / 100)^(2 / 9))`, the default bandwidth rule in statsmodels' `cov_hac`.

Inference matches statsmodels 0.15.0 `fit(cov_type='HAC', cov_kwds={'maxlags': N})` with Bartlett
weights, `use_correction=False`, and `use_t=False`. Coefficient tests and confidence intervals
use the standard normal distribution. Text and JSON both report the lag count.

```bash
moon run --frozen cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --robust hac --hac-lags 4
```

The coefficient section of the report reads as follows.

```text
Coefficient covariance: HAC (Newey-West, 4 lags)
Confidence level: 95%

Variable           Coefficient    Std. Error   z-Statistic     Prob.      CI Lower      CI Upper
const                -2.620958      0.939963     -2.788363    0.0053     -4.463251     -0.778664
educ                  0.614569      0.067417      9.115970    0.0000      0.482434      0.746703
exper                 0.178991      0.057749      3.099484    0.0019      0.065806      0.292176
expersq              -0.003451      0.001407     -2.452720    0.0142     -0.006209     -0.000693
```

## Tutorial: diagnosing a regression step by step / 教程：一步步做完一次回归诊断

Run these commands in the same PowerShell session from the repository root. The model explains
`wage` using `educ`, `exper` and `expersq` (experience squared), with an intercept and the default
5% significance level.

### 1. Fit OLS

```powershell
$env:Path = "$env:USERPROFILE\.moon\bin;$env:Path"
$ols = moon run --frozen cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --bg-lags 2
$ols | Select-String '^(Dependent Variable|Method|Included observations|Missing values|Coefficient covariance|Variable |const |educ |exper |expersq |R-squared)'
```

```text
Dependent Variable: wage
Method: Least Squares
Included observations: 523
Missing values: 3 of 526 rows dropped for missing values (wage: 2, educ: 1)
Coefficient covariance: nonrobust
Variable           Coefficient    Std. Error   t-Statistic     Prob.      CI Lower      CI Upper
const                -2.620958      0.928654     -2.822320    0.0050     -4.445340     -0.796575
educ                  0.614569      0.060693     10.125861    0.0000      0.495335      0.733803
exper                 0.178991      0.061310      2.919456    0.0037      0.058545      0.299437
expersq              -0.003451      0.001473     -2.342617    0.0195     -0.006346     -0.000557
R-squared                   0.184812    Mean dependent var            6.936711
```

OLS uses the 523 complete records and explains about 18.5% of the in-sample variation in `wage`.
At the same `exper`, a one-unit increase in `educ` is associated with a fitted wage increase of 0.614569.

### 2. Check for heteroskedasticity with White and Breusch–Pagan

```powershell
$ols | Select-String '^  (Breusch-Pagan|White)'
```

```text
  Breusch-Pagan (Koenker)     LM = 47.335, df = 3, p = 0.0000
  White                       LM = 54.949, df = 8, p = 0.0000
```

Both p-values round to `0.0000`, so both tests reject constant error variance at 5%. The White test
can also respond to misspecification of the regression model.

### 3. Compare HC3 and classical standard errors

```powershell
moon run --frozen cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --bg-lags 2 --robust hc3 | Select-String '^(Coefficient covariance|Variable |educ |exper )'
```

```text
Coefficient covariance: HC3 (heteroskedasticity-robust)
Variable           Coefficient    Std. Error   z-Statistic     Prob.      CI Lower      CI Upper
educ                  0.614569      0.065634      9.363518    0.0000      0.485928      0.743210
exper                 0.178991      0.054210      3.301816    0.0010      0.072742      0.285241
```

The coefficient estimates are identical and the report now uses z statistics. Compared with step 1,
the standard error rises from 0.060693 to 0.065634 for `educ` and falls from 0.061310 to 0.054210 for `exper`.

### 4. Check residual autocorrelation with Durbin–Watson and Breusch–Godfrey

```powershell
$ols | Select-String '^  (Durbin-Watson|Breusch-Godfrey)'
```

```text
  Durbin-Watson               d = 1.9927, 5% bounds 1.845 / 1.868
  Breusch-Godfrey (2 lags)    LM = 0.120, lags = 2, p = 0.9419
```

DW falls between `d_U` and `4 - d_U`, and the two-lag BG p-value is 0.9419, so neither test flags
autocorrelation at 5% in this row order. The synthetic wage records illustrate the output, while
serial-correlation tests in practice rely on a meaningful order for the observations.

### 5. Inspect VIF and the condition number

```powershell
$ols | Select-String '^(Condition number|  Largest VIF)'
```

```text
Condition number             3521.73
  Largest VIF                 14.57 (expersq)
```

The `expersq` VIF exceeds the rule-of-thumb threshold of 10, indicating that the other predictors
explain much of its variation. The condition number describes the whole design matrix and is
sensitive to both near collinearity and the scale of its columns.

### 6. Find influential observations with Cook's distance and DFBETAS

The report shows the Cook's distance screen. The runnable example uses `Ols::influence()` to find
the largest Cook's distance and print the DFBETAS for that observation.

```powershell
$ols | Select-String "^  Cook's distance"
moon run --frozen examples/wage_influence
```

```text
  Cook's distance > 4/n       24 observations: 31, 40, 47, 68, 70, 85, 98, 142, ...
Largest Cook's D: data row 394, D = 0.050913 (4/n = 0.007648)
DFBETAS at that row (2/sqrt(n) = 0.087454)
  const: -0.326133
  educ: 0.345709
  exper: 0.096390
  expersq: -0.050350
```

Cook's distance flags 24 observations above `4/n`, with the largest at original data row 394
(counting from 1 and excluding the CSV header). Its absolute DFBETAS exceed `2/sqrt(n)` for
`const`, `educ` and `exper`, so inspect that record and compare a fit with it left out.

### 7. Check functional form with Ramsey RESET

```powershell
$ols | Select-String '^(  Ramsey RESET|  - Ramsey RESET)'
```

```text
  Ramsey RESET                F(2, 517) = 2.610, p = 0.0745
  - Ramsey RESET (p = 0.0745): fail to reject the specified functional form at the 5% level
```

RESET tests whether squared and cubed fitted values add explanatory power to the original regression.
The reported nonrobust F test gives `p = 0.0745`, so it fails to reject the specified form at 5%.

## Weighted least squares

Use `--weights VAR` to fit WLS with a numeric CSV column as precision weights. Every weight in the
complete-case sample must be finite and strictly positive. A row with a missing weight, response,
or predictor is dropped and counted in the text report. The weight column may also be a predictor.
Use `--no-intercept` to skip adding a constant column. The options `--gq-sort` and `--bg-lags` are
specific to OLS, and `--endog` and `--instruments` select 2SLS.

```bash
moon run --frozen cmd/main -- --data examples/wage.csv --y wage --x educ,exper,expersq --weights educ --robust hc3 --alpha 0.10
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

Append `--json` to get `"method": "WLS"`, `"weight_variable": "educ"`, the coefficient table with
confidence intervals, and the fit statistics at full precision. The example's JSON F p-value is
`1.84547203535377e-15`. Omit `--robust` for classical standard errors and Student's t inference.
With HC0–HC3 or HAC, coefficient tests and intervals use the normal distribution and the overall F is a
Wald F. When the overall F is undefined, the text report omits both F lines and JSON represents
both fields as `null`. R² uses weighted sums of squares, centered at the weighted mean when the
design spans a constant and uncentered otherwise.

```moonbit
let (m, cc) = @regdiag.Wls::from_frame(df, "wage", ["educ", "exper", "expersq"], "educ")
println(m.summary(cov=HC3, y_name="wage", missing_note=cc.summary()))
```

## Data format (CSV)

`regdiag` reads UTF-8 CSV tables with `@data.parse_csv` and `--data FILE.csv`.

### Supported

* **Header and whitespace.** The first non-blank record is the header. Leading and trailing whitespace is trimmed from header names (both quoted and unquoted) before duplicate-column checks (`DuplicateColumn`) and column lookup, and from data cells before missing-marker matching and numeric parsing.
* **UTF-8 BOM.** A leading UTF-8 BOM (`\u{FEFF}`) at the start of the input is stripped; BOM characters later in the file are kept as cell text.
* **RFC 4180 quoting.** Fields enclosed in `"` may contain commas, doubled quotes (`""` representing a literal `"`), and embedded `LF`, `CR`, or `CRLF` line breaks.
* **Line endings and blank lines.** `LF` (`\n`), `CRLF` (`\r\n`), and `CR` (`\r`) record endings are supported, with or without a trailing newline. Unquoted blank or whitespace-only lines (anywhere in the file, including at the end of the file) are skipped; quoted empty fields (`""`) are preserved as empty cells.
* **Missing-value markers.** After trimming, cells matching `""`, `"NA"`, `"N/A"`, `"NaN"`, `"nan"`, `"."`, `"NULL"`, or `"null"` (`@data.default_na_values`) are recorded as missing rather than `0.0`.
  * Library: `@data.parse_csv(text, na_values=..., columns=...)` replaces the default marker list with `na_values` and, when `columns` is given, converts only those columns (in header order) while still checking every record's field count.
  * CLI: `--na TOKENS` replaces the default markers with a comma-separated, trimmed list (for example `--na "NA,.,-999,"`). The CLI converts only the columns required by the requested model, so unused text/label columns are ignored unless a row has the wrong number of fields.
* **Line- and column-aware errors.** Empty or headerless input raises `EmptyInput`; duplicate trimmed headers raise `DuplicateColumn`; missing requested columns raise `UnknownColumn`; unclosed quotes raise `UnterminatedQuote(line~)` at the opening physical line; rows whose field count differs from the header raise `RaggedRow(line~, fields~, expected~)`; and non-numeric cells in converted columns raise `NotNumeric(line~, column~, text~)`.

### Not supported

* **Headerless CSVs.** The first non-blank record is always treated as column names.
* **Other delimiters, comments, or encodings.** Tabs (`TSV`), semicolons, `#` comment lines, and non-UTF-8 encodings (such as UTF-16 or GBK) are not supported.
* **Non-finite or formatted numbers.** `inf` and `-inf` raise `NotNumeric`, and `NaN` is accepted only as a missing marker (not a numeric value). Thousands separators (`1,234.56`), currency symbols, and percent signs are not stripped.
* **Text columns in `DataFrame`.** `DataFrame` stores `Double` values and missing flags only; non-numeric label columns cannot be stored, though they can be skipped via `columns=` or the CLI.
* **Streaming.** `parse_csv` takes the complete CSV `String` in memory rather than streaming line by line.

## API at a glance

| Call | What it gives |
|---|---|
| `@data.parse_csv(text, na_values=..., columns=...)` | numeric table; missing cells explicit, bad cells are errors with line and column |
| `df.complete_cases(vars)` | listwise deletion with kept / dropped rows and a per-variable count |
| `Ols::from_frame(df, y, xs, intercept=true)` / `Ols::fit(y, X, names)` | the fitted model; perfect collinearity raises `Collinear(name)` |
| `Wls::from_frame(df, y, xs, weight_name, intercept=true)` / `Wls::fit(y, X, weights, names)` | the weighted fit; wrong weight count raises `WeightLength` and nonpositive or nonfinite weights raise `InvalidWeight` |
| `m.params`, `m.resid`, `m.fitted`, `m.leverage` | estimates and per-observation values |
| `m.bse(cov)`, `m.tvalues(cov)`, `m.pvalues(cov)` | inference for `NonRobust`, `HC0`, `HC1`, `HC2`, `HC3`, `HAC(maxlags=4)` |
| `m.conf_int(cov, alpha=0.05)`, `iv.conf_int(alpha=0.05)` | lower and upper coefficient bounds using Student's t for classical covariance and the standard normal for HC0–HC3 and HAC |
| `m.rsquared()`, `rsquared_adj()`, `fvalue(cov)`, `f_pvalue(cov)`, `llf()`, `aic()`, `bic()` | summary statistics |
| `m.breusch_pagan(robust=true)` | Breusch-Pagan heteroskedasticity LM test (χ² and F forms) |
| `m.white()` | White heteroskedasticity LM test (χ² and F forms). Raises `RegError` if the auxiliary regression cannot be estimated, including when the full product design leaves no residual degrees of freedom |
| `m.goldfeld_quandt(sort_by=, split=, drop=, alternative=)` | Goldfeld-Quandt F test |
| `m.chow(split=, sort_by=)` | Chow F test for equality of all coefficients across a specified break |
| `m.durbin_watson()`, `m.durbin_watson_test(alpha=0.05)` | DW statistic, exact bounds d_L / d_U and the decision |
| `m.breusch_godfrey(nlags=)` | autocorrelation LM test |
| `m.ramsey_reset(power=3)` | fitted-value RESET with nonrobust F and Wald χ² forms (`power` from 2 to 10) |
| `m.vif()`, `m.condition_number()` | per-column variance inflation factors and the condition number of the design matrix |
| `m.jarque_bera()` | residual normality test |
| `m.influence()` | leverage, studentised residuals, Cook's D (`cooks_d[i]`), its p-value, DFFITS and per-coefficient DFBETAS (`dfbetas[i][j]`). Use `cc.kept[i] + 1` for the original one-based data row |
| `m.wald_f(idx, cov)` | joint test that chosen coefficients are zero |
| `Iv2sls::from_frame(df, y, exog=, endog=, instruments=)` | 2SLS with first-stage F per endogenous regressor |
| `dw_critical_bounds(n, k', alpha=0.05)` | Durbin-Watson critical values for any n and k' |
| `m.summary(cov=, alpha=, ...)`, `m.to_json(cov=, alpha=)`, `m.diagnose(cov=, alpha=)` | OLS text report, JSON, and findings with conclusions |
| `w.summary(cov=, alpha=, ...)`, `w.to_json(cov=, alpha=)` | WLS text and JSON reports with the weight variable, coefficient inference and weighted fit statistics |
| `iv.summary(alpha=, ...)`, `iv.to_json(alpha=)` | 2SLS text and JSON reports with coefficient inference and first-stage statistics |

`Wls` uses the same `bse`, `tvalues`, `pvalues`, `conf_int`, `rsquared`, `rsquared_adj`,
`fvalue` and `f_pvalue` method names as `Ols`. Use `w.cov_params(cov)` for the covariance matrix.
`HAC(maxlags=...)` takes a `UInt32`. A lag beyond the available pairs contributes zero and still
enters the Bartlett weight denominator for the shorter lags.
Coefficient intervals and p-values use the same distribution, matching statsmodels
`conf_int(alpha)` with the fit's default `use_t` setting. Methods taking `alpha` require
`0 < alpha < 1` and raise `RegError::Shape("alpha must be in (0, 1)")` for invalid levels,
including `NaN`.

All three OLS report methods accept `gq_sort=`, `bg_lags=`, `chow_break=` and `chow_sort=`.
`chow_break` takes the same fitted-row count as `m.chow(split=...)`. Both `m.chow(sort_by=...)`
and the report sort options take zero-based design-matrix column indices. When `Ols::from_frame`
adds an intercept, it occupies index 0. `chow_sort` requires `chow_break`. Report methods
propagate errors from the requested Chow test.
The OLS report methods propagate Durbin-Watson errors when the test applies.
They report an unestimable White test as unavailable and omit an unestimable
Breusch-Godfrey test when `bg_lags` is omitted.

Conclusions flag tests with `p < alpha` and use the exact Durbin-Watson bounds at `alpha`.
VIF > 10, Cook's D > 4/n and first-stage F < 10 use their own cutoffs.

## Exact Durbin-Watson bounds

Textbooks print Durbin-Watson critical values in tables for a few (n, k') pairs. regdiag computes
them for any n and k': each bound is a ratio of quadratic forms in normal variables whose weights
are the eigenvalues 2(1 − cos(πj/n)) of the Durbin-Watson matrix; its distribution is evaluated with
Imhof's (1961) inversion integral (adaptive Gauss-Kronrod quadrature) and the critical value is
found by regula falsi. The results agree
with an independent SciPy computation to 1e-8 and reproduce the published Savin-White (1977) table:

| n | k' | d_L | d_U |
|---|---|---|---|
| 20 | 1 | 1.201 | 1.411 |
| 30 | 2 | 1.284 | 1.567 |
| 50 | 2 | 1.462 | 1.628 |
| 100 | 1 | 1.654 | 1.694 |

## How it is verified

`tools/gen_golden.py` (pinned versions in `tools/requirements.txt`) writes reference values to
`testdata/golden/` and to `*_golden_gen_test.mbt`, and `tools/gen_csv_golden.py` generates
`testdata/golden/csv/records.json` and `data/csv_golden_gen_test.mbt` from Python's `csv` module.
All checks below run under `moon test --frozen`.
The tutorial commands were also run against the bundled `examples/wage.csv`.

* **CSV parser** — 8 record-splitting fixtures in `data/csv_golden_gen_test.mbt` (quoted commas,
  escaped quotes, UTF-8 BOM, CRLF, trailing blank lines, embedded CR/LF/CRLF in quotes, quoted
  empty records, and combined Excel-style inputs) checked against Python's standard `csv.reader`,
  plus 14 unit tests in `data/data_test.mbt` and CLI tests for `--na` and unused text columns.

* **Reviewer quick start** — one OLS/HC3 case checks coefficient inference, R² and the two
  heteroskedasticity p-values against statsmodels 0.15.0 and SciPy 1.15.3 within a relative 1e-9.
  The test also checks key lines from the CLI's [expected report](examples/quickstart/expected_output.txt).
* **Distributions** — 294 values of log-gamma, the incomplete gamma and beta functions, normal, t,
  χ² and F tails from SciPy 1.15.3 agree to a relative 1e-11, including far tails such as
  P(χ²₁ > 300) ≈ 1e-67.
* **OLS** — 6 synthetic data sets (n = 20, a heteroskedastic n = 1 000 wage equation, no intercept,
  a single regressor, a CSV with NA cells, AR(1) errors) × 5 covariance types against statsmodels
  0.15.0: coefficients, standard errors, t/z, p-values, confidence intervals, F, R², AIC, BIC,
  log-likelihood, condition number — all within a relative 1e-9. A separate HC3 test checks
  the exact Wald F and p-value for both orders of a two-coefficient restriction on small20.
* **WLS** — 4 data sets × 5 covariance types against statsmodels 0.15.0, including
  `examples/wage.csv` with `educ` weights, a missing weight, a design without an intercept, and
  a design with an implicit intercept. Coefficients, covariance matrices, standard errors, t/z,
  p-values, confidence intervals, R², adjusted R² and defined F statistics and p-values agree
  within a relative 1e-9. The JSON report is checked against the same references.
* **HAC** — OLS on `small20`, `ar1_100` and `examples/wage.csv`, and WLS on `examples/wage.csv`
  with `educ` weights. At 1, 2 and 4 lags, standard errors, z statistics, p-values and confidence
  intervals agree with statsmodels 0.15.0 within a relative 1e-9. CLI tests cover the default on
  complete cases, explicit lags, invalid input, and text and JSON output.
* **Diagnostics** — Breusch-Pagan (both forms), White (including a design where one product column
  duplicates a regressor), Goldfeld-Quandt (six variants), Durbin-Watson, Breusch-Godfrey (1–10 lags,
  with and without intercept), VIF, Jarque-Bera and the full influence tables (leverage, studentised
  residuals, Cook's D, DFFITS, DFBETAS) against statsmodels, within 1e-9. statsmodels computes the
  leave-one-out quantities by refitting n times; regdiag uses closed forms and gets the same numbers.
  The report tests check two Goldfeld-Quandt sort columns per data set and Breusch-Godfrey with
  1, 2 and 4 lags on `examples/wage.csv` and `small20`. The wage Goldfeld-Quandt reference uses
  stable sorting in statsmodels to match how regdiag assigns tied values to subsamples.
* **Ramsey RESET** — F and Wald χ² results against statsmodels 0.15.0 `linear_reset` with
  `test_type="fitted"`, nonrobust covariance, and powers 2, 3 and 4 on four data sets, including
  `examples/wage.csv` and a design without an intercept. Statistics and p-values agree within a
  relative 1e-9.
* **Chow** — 12 cases across four data sets, including a synthetic coefficient break, a design
  without an intercept and the bundled wage data with tied sort values. The F statistic and
  p-value agree within a relative 1e-9 with pooled and separate statsmodels 0.15.0 fits and
  SciPy 1.15.3 `scipy.stats.f.sf`.
* **2SLS** — over-identified, just-identified and weak-instrument designs against statsmodels
  `IV2SLS`, plus the first-stage F against `OLS.f_test`.
* **Coefficient confidence intervals** — 159 fit, covariance and alpha combinations at `0.01`,
  `0.05` and `0.10` across OLS, WLS and 2SLS. The API and JSON bounds agree with statsmodels
  0.15.0 `conf_int(alpha)` and the corresponding SciPy 1.15.3 `t.isf` or `norm.isf` within a
  relative 1e-9.
* **Durbin-Watson bounds** — against SciPy (quad + brentq) and the published table, as above.

```bash
python -m pip install -r tools/requirements.txt   # only to regenerate golden data
python tools/gen_golden.py
moon test --frozen
```

## Cook's distance screening benchmark

The report scans the fitted rows once, counts distances greater than `4/n`, and keeps the first
eight matching rows for display. The scan takes O(n) time and O(1) extra space.
`Ols::influence()` provides the complete per-observation diagnostics.

Run `python tools/bench_cooks.py` with Moon and Node on `PATH` after fetching the project
dependencies. The script stages the source in a temporary module and runs
`moon run --frozen --release --target js --deny-warn cmd/auditbench`. The same process
times the former report screen (full `influence()`, collect all matches, then take the first eight)
and the private screen used by the report. Both cases use a synthetic design without an intercept,
starting from seed `20261211`. Fitting, correctness checks, other report diagnostics, formatting,
serialization and I/O are outside the timed loops.

On Windows x64 with Moon 0.1.20261207 and Node 24.15.0, all 11,000 Cook's distance bit patterns
matched, along with the hit counts and first eight fitted row indices. The benchmark uses
`performance.now()`, warms up the former and current screens 10 and 200 times, respectively,
then measures nine groups of 8 and 200 calls, alternating which screen runs first.

| n | k | Hits | Former median (ms/call) | Current median (ms/call) |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 8 | 13 | 0.49740000 | 0.00396600 |
| 10,000 | 24 | 62 | 16.97291250 | 0.03710200 |

Per-group times in execution order (ms/call, rounded to eight decimal places).

| Group | 1,000 former | 1,000 current | 10,000 former | 10,000 current |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.54500000 | 0.00390700 | 17.29897500 | 0.03685400 |
| 2 | 0.49895000 | 0.00396600 | 16.97291250 | 0.03566900 |
| 3 | 0.47185000 | 0.00369300 | 16.65088750 | 0.03619550 |
| 4 | 0.44990000 | 0.00368950 | 16.53651250 | 0.03553700 |
| 5 | 0.49740000 | 0.00398550 | 16.56612500 | 0.03752850 |
| 6 | 0.50415000 | 0.00408150 | 16.91608750 | 0.03762800 |
| 7 | 0.50601250 | 0.00393450 | 17.64696250 | 0.04036800 |
| 8 | 0.42660000 | 0.00408600 | 18.36387500 | 0.03726450 |
| 9 | 0.41995000 | 0.00411600 | 21.10252500 | 0.03710200 |

## Not in scope

* GLM, logit / probit and other non-linear models
* Panel data (fixed / random effects), clustered standard errors
* Time-series models (ARIMA, VAR, GARCH)
* Plotting

## Known limitations

* **Collinearity threshold.** A column is treated as collinear when its QR pivot falls below
  1e-10 of its norm. Nearly collinear (but not exact) designs are fitted and reported with a large
  VIF and condition number rather than rejected. statsmodels uses a pseudo-inverse instead and
  silently returns minimum-norm coefficients for exactly collinear designs.
* **Goldfeld-Quandt ordering.** Ties in the sorting column keep their original order (stable
  sort); statsmodels uses an unstable `argsort`, so results can differ when the column has ties.
* **Durbin-Watson bounds cost.** Each bound needs a few thousand evaluations of a product over
  n − k terms; n = 1 000 takes about a second.

## Development notes

AI tools were used to help write code, tests and documentation. The choice of tests, the decision
to follow statsmodels' definitions, the closed-form influence measures, the exact Durbin-Watson
bounds and the verification method are the author's, and every result is checked by the tests above.

## References

* statsmodels 0.15.0 — reference implementation for the golden tests (BSD-3-Clause); SciPy 1.15.3
  for the distributions (BSD-3-Clause). No code is copied.
* statsmodels 0.15.0 `statsmodels.regression.linear_model.WLS` and `RegressionResults` — references
  for square-root weighting, HC covariance on the weighted design and R² (BSD-3-Clause).
  `examples/wage.csv` and the synthetic WLS fixtures are bundled under this project's MIT license.
* `examples/quickstart/wage.csv` contains the header and the first 30 synthetic records from
  `examples/wage.csv` (MIT).
* The hand-written White and Breusch-Godfrey error-path tests use the synthetic CSV
  supplied with the diagnostic error regression cases (MIT).
* statsmodels 0.15.0 `LikelihoodModelResults.conf_int` with the fitted model's default `use_t`
  and SciPy 1.15.3 `scipy.stats.t.isf` and `scipy.stats.norm.isf` are the references for coefficient
  confidence bounds (both BSD-3-Clause).
* J. M. Wooldridge, *Introductory Econometrics: A Modern Approach* — OLS, robust inference, 2SLS.
* J. G. MacKinnon, H. White (1985), "Some heteroskedasticity-consistent covariance matrix estimators
  with improved finite sample properties", *Journal of Econometrics* 29 — HC1–HC3.
* T. S. Breusch, A. R. Pagan (1979); R. Koenker (1981) — Breusch-Pagan test and its studentised form.
* H. White (1980), "A heteroskedasticity-consistent covariance matrix estimator and a direct test
  for heteroskedasticity", *Econometrica* 48.
* W. K. Newey and K. D. West (1987), “A Simple, Positive Semi-definite, Heteroskedasticity and
  Autocorrelation Consistent Covariance Matrix,” *Econometrica* 55(3), 703–708. The article is
  © The Econometric Society. The HAC implementation and synthetic fixtures are MIT-licensed.
  [Journal article](https://doi.org/10.2307/1913610)
* statsmodels 0.15.0 (BSD-3-Clause) documents the automatic bandwidth in `cov_hac` and defines
  the regression HAC defaults in `RegressionResults.get_robustcov_results`.
  [Bandwidth rule](https://www.statsmodels.org/stable/generated/statsmodels.stats.sandwich_covariance.cov_hac.html)
  [Regression defaults](https://www.statsmodels.org/stable/_modules/statsmodels/regression/linear_model.html#RegressionResults.get_robustcov_results)
* S. M. Goldfeld, R. E. Quandt (1965), "Some tests for homoscedasticity", *JASA* 60.
* G. C. Chow (1960), “Tests of Equality Between Sets of Coefficients in Two Linear Regressions,”
  *Econometrica* 28(3), 591–605. The article is © The Econometric Society.
  The regdiag implementation and synthetic fixtures are MIT-licensed.
  [Journal article](https://doi.org/10.2307/1910133)
* J. Durbin, G. S. Watson (1950, 1951), "Testing for serial correlation in least squares regression"
  I and II, *Biometrika*; N. E. Savin, K. J. White (1977), *Econometrica* 45 — tables.
* J. P. Imhof (1961), "Computing the distribution of quadratic forms in normal variables",
  *Biometrika* 48.
* T. S. Breusch (1978); L. G. Godfrey (1978) — LM test for autocorrelation.
* J. B. Ramsey (1969), “Tests for Specification Errors in Classical Linear Least-Squares Regression
  Analysis,” *JRSS-B* 31(2), 350–371 — RESET method reference. The regdiag implementation and
  bundled synthetic test data are MIT-licensed. [Journal article](https://doi.org/10.1111/j.2517-6161.1969.tb00796.x)
* C. M. Jarque, A. K. Bera (1980), *Economics Letters* 6.
* R. D. Cook (1977), *Technometrics* 19; D. A. Belsley, E. Kuh, R. E. Welsch (1980),
  *Regression Diagnostics* — influence measures.
* The Cook screening tests use synthetic responses created for regdiag. The benchmark design
  follows the project's R06 audit protocol and uses a seeded multiplicative congruential
  generator. The test and benchmark sources are MIT-licensed.
* C. Lanczos (1964) — log-gamma approximation; continued fractions for the incomplete gamma and
  beta functions as in *Numerical Recipes* (re-implemented, not copied).
* IETF RFC 4180 and Python Software Foundation standard library `csv` module (PSF-2.0) —
  reference specification and `tools/gen_csv_golden.py` comparison for CSV record splitting and
  `testdata/golden/csv/records.json` (MIT).

## License

MIT — see [LICENSE](LICENSE).
