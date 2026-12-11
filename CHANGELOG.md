# Changelog

## Unreleased

- The White test signature changed from `Ols::white(self : Ols) -> LmTest` to
  `Ols::white(self : Ols) -> LmTest raise RegError`. Direct callers must propagate
  or catch `RegError`.
- OLS reports continue when White's auxiliary regression fails and show White as
  unavailable with a JSON `null` p-value. When the default Breusch-Godfrey test
  fails, the report continues and omits that finding. Explicit lag requests
  still yield an unavailable finding or a CLI validation error.
