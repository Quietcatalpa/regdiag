# regdiag

Regression diagnostics for MoonBit: fit OLS / 2SLS and get the tests an econometrics course (or a referee) asks for -- robust standard errors, heteroskedasticity, autocorrelation, collinearity and influence -- with every number checked against statsmodels.

> **Status: under development** for the MoonBit Hackathon 2026 (December round).
> Sections marked *TODO* are filled in as features land; nothing below is claimed until it has a test.

## Install

```bash
moon add Quietcatalpa/regdiag
```

## Quick start

*TODO -- a runnable example with its real output.*

```bash
moon run cmd/main -- --data wage.csv --y wage --x educ,exper --robust hc3
```

## API at a glance

*TODO*

## How it is verified

Every numeric result is compared against Python statsmodels 0.15.0 (BSD-3-Clause).
`tools/gen_golden.py` regenerates the expected values into `testdata/golden/`
(pinned versions in `tools/requirements.txt`); `moon test` checks them.

```bash
python -m pip install -r tools/requirements.txt
python tools/gen_golden.py
moon test
```

## Not in scope

- GLM, logit/probit and other non-linear models
- Panel data (fixed / random effects)
- Time-series models (ARIMA, VAR, GARCH)
- Plotting

## Known limitations

*None recorded yet.*

## Development notes

AI tools were used to help write code, tests and documentation. Design decisions,
scope and the verification method (golden tests against the reference
implementation) are the author's, and every result is checked by the tests above.

## References

- statsmodels 0.15.0 -- reference implementation for all golden tests (BSD-3-Clause). No code is copied; formulas follow the textbooks below.
- Wooldridge, *Introductory Econometrics: A Modern Approach* -- OLS, 2SLS, BP / White tests.
- MacKinnon & White (1985), 'Some heteroskedasticity-consistent covariance matrix estimators with improved finite sample properties' -- HC1-HC3.
- Savin & White (1977) -- Durbin-Watson bounds table.

## License

MIT -- see [LICENSE](LICENSE).
