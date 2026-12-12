"""Reproduce the release-mode comparison from the repository root."""
import os
from pathlib import Path
import subprocess
from statistics import median
from time import perf_counter

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import statsmodels.api as sm
from statsmodels.stats import diagnostic as diag
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.stats.stattools import durbin_watson, jarque_bera

ROOT = Path(__file__).resolve().parents[1]


def moon(target):
    proc = subprocess.run(
        ["moon", "run", "--frozen", "--release", "--target", target, "tools/compare"],
        cwd=ROOT, text=True, stdout=subprocess.PIPE, check=True,
    )
    rows = {}
    for line in proc.stdout.splitlines():
        n, k, *values = line.split(",")
        rows.setdefault((int(n), int(k)), []).append(list(map(float, values)))
    return rows


def inputs(size):
    state = 20261212
    for _ in range(size):
        state = state * 48271 % 2147483647
        yield state / 2147483647


def battery(y, x):
    model = sm.OLS(y, x).fit()
    resid = model.resid
    vif = [variance_inflation_factor(x, j) for j in range(x.shape[1])]
    influence = model.get_influence()
    # Compute all deleted-case measures without n quadratic-cost refits.
    h = influence.hat_matrix_diag
    cov = model.normalized_cov_params
    s2_deleted = (model.ssr - resid**2 / (1 - h)) / (model.df_resid - 1)
    external = resid / np.sqrt(s2_deleted * (1 - h))
    dffits = external * np.sqrt(h / (1 - h))
    delta = (x @ cov) * (resid / (1 - h))[:, None]
    dfbetas = delta / np.sqrt(s2_deleted[:, None] * np.diag(cov))
    return [model.params[1], diag.het_breuschpagan(resid, x)[0],
            diag.het_white(resid, x)[0], durbin_watson(resid),
            diag.acorr_breusch_godfrey(model, nlags=10, result_object=False)[0],
            diag.linear_reset(model, power=3, use_f=True).fvalue,
            jarque_bera(resid)[0], vif[1], influence.cooks_distance[0][0],
            dfbetas[0, 1]]


def reference(n, k):
    x = np.ones((n, k))
    x[:, 1:] = np.fromiter(inputs(n * (k - 1)), float).reshape(n, k - 1) - 0.5
    y = 1 + 0.75 * x[:, 1] - 0.5 * x[:, 2] + (np.arange(n) * 17 % 23 - 11) / 9
    expected = battery(y, x)
    times = []
    for _ in range(3):
        start = perf_counter()
        battery(y, x)
        times.append(1000 * (perf_counter() - start))
    return [median(times)], expected


def main():
    results = [moon(t) for t in ("wasm-gc", "js")]
    print("n,k,statsmodels_ms,wasm_gc_ms,js_ms")
    for key in [(n, k) for n in (1000, 10000, 100000) for k in (5, 10)]:
        timings, expected = reference(*key)
        for backend in results:
            samples = np.array(backend[key])
            if samples.shape != (3, len(timings) + len(expected)):
                raise ValueError(f"unexpected sample shape for {key}")
            for sample in samples:
                np.testing.assert_allclose(sample[-len(expected):], expected,
                                           rtol=1e-8, atol=1e-8, equal_nan=False)
        values = list(timings)
        for backend in results:
            values.extend(np.median(backend[key], axis=0)[:len(timings)])
        print(*key, *(f"{v:.4f}" for v in values), sep=",", flush=True)


if __name__ == "__main__":
    main()
