# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.4.1] - 2026-12-28

### Changed

- The QR factorisation goes through the design matrix row by row, and auxiliary regressions skip the leverages they never used. Every result is bit for bit the same. On 100,000 rows and 10 columns the full set of diagnostics takes 1.5 s on wasm-gc instead of 5.8 s, and 2.6 s on JS instead of 9.2 s.

### Added

- CI also runs the quick start, the reviewer script and the tests on Windows and on ARM Linux, native backend included.

### Documentation

- Every documented command now works as the first one on a fresh clone: the quick start includes `moon update`, and commands no longer pass `--frozen`, which fails until the dependencies have been installed.
- The README lists every third-party project in one table, with its link, license, and what it is used for.

## [0.4.0] - 2026-12-22

### Changed

- Durbin-Watson bounds use a closed form for the sums over all eigenvalues. One evaluation costs `O(k)` instead of `O(n)`: both bounds take about 5 ms at any sample size (8 s at `n = 5000` before), and reports on 100,000 rows finish in seconds.
- `GqTest::df1` and `df2` (and `gq.df1`, `gq.df2` in JSON) are the numerator and denominator of the F distribution, that is, the second and first subsample. Reports print them in that order.
- Coefficient tables switch to scientific notation below `1e-4` and from `1e6`, where a fixed format printed `0.000000` or overflowed the column.
- Autocorrelation advice notes when HAC standard errors are already in use.
- Reports contain no terminal escape codes.

### Added

- `RegError`, `WeightError`, `DataError` and `LinalgError` implement `Show`, so `println("\{error}")` prints the reason.
- 2SLS on the command line accepts models without exogenous regressors (`--x` may be omitted with `--endog`).
- CI requires the test suite to pass on the `native` backend as well.
- Accuracy tests on eight ill-conditioned designs against exact rational arithmetic, and `tools/nist_strd.py` for the NIST StRD certified values.

### Fixed

- One-sided Goldfeld-Quandt p-values used swapped degrees of freedom, following statsmodels 0.15.0. They differ when the subsamples have unequal sizes.
- CSV files that are not UTF-8 (Excel's default "CSV" on Chinese Windows) are reported as such instead of as duplicate or unknown columns.

## [0.3.0] - 2026-12-15

### Added

- Support HC0–HC3 and Bartlett HAC in 2SLS using structural residuals, with CLI, JSON and text reports. Classical inference remains the default.

### Fixed

- Read the CLI report to EOF on Linux and macOS. Keep file capture on Windows hosts that restrict named pipes.
- Exit with status 2 for CLI usage and input errors.
- Reject misspelled CLI options, missing values consumed as flags and orphaned `--instruments` before fitting the wrong model.

### Added

- Exercise the real CLI and an in-memory JS export in CI, including changed inputs.
- Added a Chinese guide with a tested reviewer workflow and benchmark details.
- Reproducible cross-runtime benchmarks with checked results in `tools/compare.py`.
- Added 216 seeded differential regression cases using statsmodels and SciPy references to the regular test suite.

### Changed

- Documented Mooncakes installation and offline workspace setup, and added runnable consumer examples for OLS, WLS, 2SLS, and CSV error handling.

### Fixed

- Form OLS and WLS robust covariance matrices from QR-transformed scores to improve Wald F and tail p-value accuracy on nearly collinear designs.

## [0.2.0] - 2026-12-12

### Added

- `Ols::chow(split=, sort_by=)` and `ChowTest` to test coefficient equality across a specified break, with `chow_break=` and `chow_sort=` in `Ols::diagnose`, `Ols::summary`, and `Ols::to_json`, plus `--chow-break N` and `--chow-sort VAR` in the CLI.
- `CovType::HAC(maxlags=...)` (Newey-West covariance with a Bartlett kernel and normal coefficient inference without a small-sample correction) for OLS and WLS, plus `--robust hac` and `--hac-lags N` in the CLI.
- Optional `columns? : Array[String]` parameter on `@data.parse_csv` to convert only requested columns (in header order) while still validating every row's field count and reporting 1-based physical line numbers and trimmed column names on `RaggedRow`, `NotNumeric`, and `UnterminatedQuote`.
- CLI `--na TOKENS` to replace default missing-value markers with a comma-separated, trimmed list, and restricted CLI CSV numeric conversion to columns used by the requested model.
- Complete `///` API doc comments across all public packages (`regdiag`, `cli`, `data`, `dist`, `linalg`) with executable doc tests (`mbt check`), and this `CHANGELOG.md`.

### Changed

- Hardened CSV parsing in `@data.split_csv` and `@data.parse_csv` to support RFC 4180 quoted fields (embedded commas, `""` escaped quotes, and embedded `CR`/`LF`/`CRLF` line breaks), a leading UTF-8 BOM, `CRLF`/`LF`/`CR` line endings, unquoted blank lines at any position including EOF, and trimmed header names before duplicate checks.
- Changed `Ols::white` from `Ols::white(self : Ols) -> LmTest` to `Ols::white(self : Ols) -> LmTest raise RegError` so insufficient degrees of freedom or invalid auxiliary designs raise `RegError` instead of panicking; direct callers must propagate or catch `RegError`.
- OLS reports (`diagnose`, `summary`, `to_json`) continue when White's auxiliary regression fails (reporting White as unavailable with a JSON `null` p-value) and omit the default Breusch-Godfrey test when unestimable while still reporting explicit `bg_lags` requests as unavailable or CLI validation errors.
- Low-level `Iv2sls::fit` validates `names`, `endog`, and `excluded` bounds upfront and raises `RegError::Shape` on mismatches instead of aborting or producing an inconsistent model; the signature and error variants are unchanged.
- Separated OLS diagnostic orchestration, text formatting, and JSON serialization (`report_findings.mbt`, `report_text.mbt`, `report_json.mbt`, `report_common.mbt`), separated CLI argument parsing, CSV loading, and model dispatch (`cli/args.mbt`, `cli/csv.mbt`, `cli/models.mbt`), unified the Wald F statistic kernel, and made OLS report Cook's distance screening single-pass (`O(n)` time, `O(1)` extra space).
- Reorganized `README.md` with a table of contents, concise top quick-start layout, API overview table, and deduplicated walkthrough sections.

### Fixed

- `Ols::goldfeld_quandt` now raises `RegError::Shape("drop must be non-negative")` when `drop < 0` instead of indexing out of bounds when `drop` is negative or paired with `split > n`.
- `Ols::to_json` now encodes non-finite (`NaN`/`Inf`) fit statistics as JSON `null` (matching `Wls::to_json`), and the CLI clamps default `--robust hac` lags to `(nobs - 1).max(0)`.
- Expanded HAC golden verification (`maxlags=None` default lag checks across OLS/WLS and CLI, plus full OLS `cov_params` matrices), tightened `report_test.mbt` and `ols_test.mbt` assertions, and updated `README.md` / `moon.mod` metadata.

## [0.1.0] - 2026-12-11

### Added

- **Linear algebra (`linalg`)**: dense row-major `Mat`, Householder `Qr` decomposition with `rank_tolerance` collinearity detection, triangular solvers (`solve_upper`, `upper_inverse`), Cholesky SPD inversion (`spd_inverse`), and cyclic Jacobi `symmetric_eigenvalues`.
- **Statistical distributions (`dist`)**: `ln_gamma`, `gamma_inc`, `beta_inc`, `erfc`, and upper/lower/inverse tail functions for standard normal (`normal_cdf`, `normal_sf`, `normal_isf`), Student's t (`t_sf`, `t_two_sided`, `t_isf`), chi-square (`chi2_sf`), and F (`f_sf`, `f_cdf`) distributions.
- **Data tables (`data`)**: `DataFrame`, `parse_csv` with explicit missing-value markers (`default_na_values`, custom `na_values`), `CompleteCases` listwise deletion with per-variable drop counts, and `DataError` diagnostics.
- **Linear regression models**:
  - `Ols` (`fit`, `from_frame`) with classical (`NonRobust`) and heteroskedasticity-robust (`HC0`–`HC3`) covariance matrices, standard errors, t/z statistics, p-values, confidence intervals (`conf_int` with configurable `alpha`), `wald_f`, R², adjusted R², F-statistic, AIC, BIC, log-likelihood, and condition number.
  - `Wls` (`fit`, `from_frame`) with precision-weight validation (`WeightError`), classical and `HC0`–`HC3` inference, confidence intervals, weighted R², and F statistics.
  - `Iv2sls` (`fit`, `from_frame`) two-stage least squares with structural residuals and per-endogenous `FirstStage` R² and F diagnostics.
- **Regression diagnostics**: Breusch-Pagan (Koenker studentised and classical forms), White, Goldfeld-Quandt, Durbin-Watson statistic and exact critical bounds (`dw_critical_bounds`, `durbin_watson_test` via Imhof's formula with adaptive Gauss-Kronrod quadrature and Illinois regula falsi), Breusch-Godfrey (`breusch_godfrey` with configurable `nlags`), Ramsey RESET (`ramsey_reset`), `vif`, `jarque_bera`, and closed-form leave-one-out `influence` (leverage, internal/external studentised residuals, Cook's distance and p-values, DFFITS, DFBETAS).
- **Reporting and CLI**: EViews-style text reports (`summary`), structured JSON reports (`to_json`), diagnostic findings (`diagnose`), and the `cli::run` / `cmd/main` command-line interface supporting OLS, WLS, 2SLS, `--robust`, `--alpha`, `--no-intercept`, `--weights`, `--gq-sort`, `--bg-lags`, `--endog`, `--instruments`, and `--json`.
- **Examples and golden verification**: bundled synthetic `examples/wage.csv` dataset, `examples/wage_influence` influence example, reviewer quick start (`examples/quickstart`), and Python golden test suite (`tools/gen_golden.py`) verified against statsmodels 0.15.0 and SciPy 1.15.3.
