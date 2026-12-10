"""Generate golden test data for regdiag from Python statsmodels 0.15.0 (BSD-3-Clause).

Writes JSON files into testdata/golden/. These files are committed so that
`moon test` never needs Python; rerun this script only when cases change.

    python -m pip install -r tools/requirements.txt
    python tools/gen_golden.py
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "testdata" / "golden"


def write(case_name, payload):
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{case_name}.json"
    path.write_text(json.dumps(payload, indent=1, sort_keys=True), encoding="utf-8")
    print("wrote", path.relative_to(ROOT))


def main():
    cases = []  # filled in as features are implemented
    for case_name, payload in cases:
        write(case_name, payload)
    print(f"{len(cases)} golden case(s)")


if __name__ == "__main__":
    main()
