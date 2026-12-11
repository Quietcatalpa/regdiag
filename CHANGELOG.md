# Changelog

## Unreleased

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
