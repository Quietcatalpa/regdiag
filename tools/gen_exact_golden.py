"""Ill-conditioned designs with reference values from exact rational arithmetic.

statsmodels fits by pseudo-inverse and loses digits on these designs, so it
cannot be the reference here. Every double is a rational number: the normal
equations are solved exactly with `fractions.Fraction` and only the square
roots of the standard errors are rounded, to 50 digits.
"""
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np
import statsmodels.api as sm

from gen_golden import HEADER, ROOT, mbt_float, mbt_floats, mbt_strings, write_json

getcontext().prec = 50
SEED = 20261222

# Wampler (1970), JASA 65, 549-565: x = 0..20 and polynomials of degree 5.
WAMPLER_X = list(range(21))
WAMPLER_NOISE = [759, -2048, 2048, -2048, 2523, -2048, 2048, -2048, 1838, -2048, 2048,
                 -2048, 1838, -2048, 2048, -2048, 2523, -2048, 2048, -2048, 759]


def wampler_cases():
    columns = {f"x{p}": [float(x ** p) for x in WAMPLER_X] for p in range(1, 6)}
    ones = [sum(x ** p for p in range(6)) for x in WAMPLER_X]
    tenths = [float(sum(Fraction(x ** p, 10 ** p) for p in range(6))) for x in WAMPLER_X]
    yield "wampler1", [float(v) for v in ones], columns, 1e-8, False
    yield "wampler2", tenths, columns, 1e-10, False
    for name, scale, tol in [("wampler3", 1, 1e-8), ("wampler4", 100, 1e-6), ("wampler5", 10000, 1e-4)]:
        yield name, [float(v + scale * e) for v, e in zip(ones, WAMPLER_NOISE)], columns, tol, True


def cases():
    data = sm.datasets.longley.load_pandas()  # public domain, Longley (1967)
    yield ("longley", data.endog.astype(float).tolist(),
           {c.lower(): data.exog[c].astype(float).tolist() for c in data.exog}, 1e-11, True)
    yield from wampler_cases()

    rng = np.random.default_rng(SEED)
    years = np.arange(1991, 2021, dtype=float)
    trend = 0.02 * (years - 1991) ** 2 + 3 + rng.normal(size=30).round(3)
    yield ("year_quadratic", trend.round(3).tolist(),
           {"year": years.tolist(), "year2": (years ** 2).tolist()}, 1e-8, True)
    small, unit, large = rng.normal(size=(3, 40)).round(4) * np.array([[1e-6], [1.0], [1e6]])
    twin = unit + 1e-5 * rng.normal(size=40).round(3)
    y = (2 + 3e5 * small + unit - 2e-6 * large + 0.3 * rng.normal(size=40)).round(4)
    yield ("mixed_scales", y.tolist(),
           {"small": small.tolist(), "unit": unit.tolist(), "twin": twin.tolist(), "large": large.tolist()}, 1e-9, True)


def inverse(a):
    n = len(a)
    m = [row[:] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
    for c in range(n):
        pivot = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[pivot] = m[pivot], m[c]
        lead = m[c][c]
        m[c] = [v / lead for v in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                factor = m[r][c]
                m[r] = [v - factor * w for v, w in zip(m[r], m[c])]
    return [row[n:] for row in m]


def exact_sqrt(value):
    return float((Decimal(value.numerator) / Decimal(value.denominator)).sqrt())


def exact_ols(y, columns):
    """Coefficients, classical and HC3 standard errors of `y` on a constant and `columns`."""
    x = [[Fraction(1)] + [Fraction(v) for v in row] for row in zip(*columns.values())]
    y = [Fraction(v) for v in y]
    n, k = len(x), len(x[0])
    dot = lambda u, v: sum(a * b for a, b in zip(u, v))  # noqa: E731
    xcols = list(zip(*x))
    g = inverse([[dot(a, b) for b in xcols] for a in xcols])
    beta = [dot(row, [dot(c, y) for c in xcols]) for row in g]
    resid = [yi - dot(xi, beta) for xi, yi in zip(x, y)]
    s2 = dot(resid, resid) / (n - k)
    rows = [[dot(gj, xi) for gj in g] for xi in x]  # (X'X)^-1 x_i
    hc3 = [sum((r[j] * e / (1 - dot(r, xi))) ** 2 for r, xi, e in zip(rows, x, resid)) for j in range(k)]
    return dict(params=[float(b) for b in beta], bse=[exact_sqrt(s2 * g[j][j]) for j in range(k)],
                hc3=[exact_sqrt(v) for v in hc3])


def gen_exact():
    payload, body = {}, []
    for name, y, columns, tol, noisy in cases():
        want = exact_ols(y, columns)
        payload[name] = dict(y=y, columns=columns, tol=tol, **want)
        errors = (f"\n    bse={mbt_floats(want['bse'])},\n    hc3={mbt_floats(want['hc3'])}," if noisy else "")
        x = ",\n      ".join(mbt_floats(c) for c in columns.values())
        body.append(f"""
///|
test "golden exact {name}" {{
  check_exact_fit(
    {mbt_floats(y)},
    [{x}],
    {mbt_strings(columns)},
    params={mbt_floats(want['params'])},{errors}
    tol={mbt_float(tol)},
  )
}}
""")
    write_json("exact", "exact", payload)
    path = ROOT / "exact_golden_gen_test.mbt"
    path.write_text(HEADER.replace("gen_golden", "gen_exact_golden") + "".join(body), encoding="utf-8", newline="\n")
    return len(payload)


if __name__ == "__main__":
    print(f"{gen_exact()} exact-arithmetic golden test(s)")
