# Changelog

## Unreleased

- Hardened CSV parsing in `@data.split_csv` and `@data.parse_csv`: supports
  RFC 4180 quoted fields (embedded commas, `""` escaped quotes, and embedded
  `CR`/`LF`/`CRLF` line breaks), a leading UTF-8 BOM, `CRLF`/`LF`/`CR` line
  endings, blank lines at any position including EOF, and trimmed header names
  before duplicate checks.
- Added an optional `columns? : Array[String]` parameter to `@data.parse_csv`
  to convert only the requested columns (in header order) while still
  validating every row's field count and reporting 1-based physical line
  numbers and trimmed column names on `RaggedRow`, `NotNumeric`, and
  `UnterminatedQuote`.
- Added `--na TOKENS` to the CLI to replace default missing-value markers with a
  comma-separated, trimmed list, and restricted CLI CSV numeric conversion to
  the columns used by the requested model.
- Added `Ols::chow(split=, sort_by=)` to test coefficient equality at a specified
  split. OLS reporting accepts `chow_break=` and `chow_sort=`, and the CLI
  exposes `--chow-break N` and `--chow-sort VAR` for text and JSON reports.
- Added `CovType::HAC(maxlags=...)` with an unsigned lag count for OLS and WLS.
  HAC uses the Bartlett kernel and normal coefficient inference without a
  small-sample correction. The CLI accepts `--robust hac` and an optional
  `--hac-lags N` and reports the selected lag count in text and JSON.
- The White test signature changed from `Ols::white(self : Ols) -> LmTest` to
  `Ols::white(self : Ols) -> LmTest raise RegError`. Direct callers must propagate
  or catch `RegError`.
- OLS reports continue when White's auxiliary regression fails and show White as
  unavailable with a JSON `null` p-value. When the default Breusch-Godfrey test
  fails, the report continues and omits that finding. Explicit lag requests
  still yield an unavailable finding or a CLI validation error.
- Low-level `Iv2sls::fit` raises `RegError::Shape` when the number of names
  differs from the number of columns in `x`, an `endog` index is outside `x`,
  or an `excluded` index is outside `z`. Invalid indices could previously
  abort at runtime, and a name count mismatch could abort or produce an
  inconsistent model. The signature and error variants are unchanged.
