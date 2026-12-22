"""Correct digits on the NIST StRD linear regression problems.

    python tools/nist_strd.py

The Statistical Reference Datasets (https://www.itl.nist.gov/div898/strd/)
come with certified values and are the standard accuracy benchmark for
regression software. This script downloads them, fits each one with the
regdiag CLI and with statsmodels, and prints the smallest number of correct
significant digits over all coefficients and over all standard errors.
Needs network access, curl, Moon, Node.js and tools/requirements.txt.
"""
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import warnings

import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "_build/js/release/build/cmd/main/main.js"
URL = "https://www.itl.nist.gov/div898/strd/lls/data/LINKS/DATA/{}.dat"
PROBLEMS = ["Norris", "Pontius", "NoInt1", "NoInt2", "Filip", "Longley",
            "Wampler1", "Wampler2", "Wampler3", "Wampler4", "Wampler5"]


def load(name):
    """`(y, columns, intercept, certified coefficients, certified standard errors)`."""
    page = subprocess.run(["curl", "--silent", "--show-error", "--fail", URL.format(name)],
                          capture_output=True, check=True).stdout
    lines = page.decode("latin-1").splitlines()
    certified = [re.fullmatch(r"\s*B\d+\s+(\S+)\s+(\S+)\s*", line) for line in lines[:60]]
    beta, se = np.array([[float(v) for v in m.groups()] for m in certified if m]).T
    start = max(i for i, line in enumerate(lines) if line.startswith("Data:")) + 1
    table = np.array([[float(v) for v in line.split()] for line in lines[start:] if line.strip()])
    y, x = table[:, 0], table[:, 1:]
    intercept = not name.startswith("NoInt")
    if x.shape[1] == 1:  # a polynomial in one variable
        x = x ** np.arange(1, len(beta) + (not intercept))
    return y, x, intercept, beta, se


def digits(got, want):
    """Smallest log relative error, capped at the 15 certified digits."""
    errors = np.abs(np.asarray(got) - want) / np.abs(want)
    return min(15.0 if e == 0 else min(15.0, max(0.0, -math.log10(e))) for e in errors)


def regdiag(folder, y, x, intercept):
    names = [f"x{j}" for j in range(1, x.shape[1] + 1)]
    path = folder / "data.csv"
    rows = [["y", *names]] + [map(repr, map(float, row)) for row in np.column_stack([y, x])]
    path.write_text("\n".join(",".join(row) for row in rows), encoding="utf-8")
    args = ["node", str(CLI), "--data", str(path), "--y", "y", "--x", ",".join(names), "--json"]
    out = subprocess.run(args + ([] if intercept else ["--no-intercept"]),
                         capture_output=True, text=True, encoding="utf-8", check=True).stdout
    table = json.loads(out)["coefficients"]
    return [row["coef"] for row in table], [row["std_err"] for row in table]


def main():
    subprocess.run(["moon", "build", "--release", "--target", "js"], cwd=ROOT, check=True,
                   stdout=subprocess.DEVNULL)
    print("| Problem | Coefficients: regdiag | statsmodels | Standard errors: regdiag | statsmodels |")
    print("|---|---:|---:|---:|---:|")
    with tempfile.TemporaryDirectory() as folder, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name in PROBLEMS:
            y, x, intercept, beta, se = load(name)
            fit = sm.OLS(y, sm.add_constant(x) if intercept else x).fit()
            cells = []
            for want, pair in [(beta, 0), (se, 1)]:
                for got in (regdiag(Path(folder), y, x, intercept), (fit.params, fit.bse)):
                    # Wampler1 and Wampler2 are exact fits with zero standard errors.
                    cells.append(f"{digits(got[pair], want):.1f}" if want.all() else "–")
            print(f"| {name} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
