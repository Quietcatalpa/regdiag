"""Exercise the real CLI and the browser entry point. No pip or npm packages."""
from pathlib import Path
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "quickstart"


def invoke(*command, success=True):
    result = subprocess.run(command, cwd=ROOT, encoding="utf-8", errors="replace",
                            capture_output=True, timeout=180)
    if (result.returncode == 0) != success:
        raise RuntimeError(f"{command} exited {result.returncode}\n"
                           f"{result.stdout[:500]}\n{result.stderr[-1500:]}")
    return result.stdout


def check(args, expected, success=True):
    output = invoke("moon", "run", "--frozen", "cmd/main", "--", *args, success=success)
    if not (output == expected if success else output.startswith(expected)):
        raise ValueError(f"Unexpected result for {args}\n{output[:500]}")


def main():
    args = (EXAMPLE / "request.txt").read_text(encoding="utf-8").split()
    reference = (EXAMPLE / "expected_output.txt").read_text(encoding="utf-8")
    invoke("moon", "check", "--deny-warn")
    invoke("moon", "fmt", "--check")
    check(args, reference)
    iv = ("moon", "run", "--frozen", "cmd/main", "--", "--data", "examples/iv.csv",
          "--y", "y", "--x", "w", "--endog", "x", "--instruments", "z1,z2", "--json")
    classic = json.loads(invoke(*iv))
    hc3 = json.loads(invoke(*iv, "--robust", "hc3"))
    row = hc3["coefficients"][-1]
    if not (hc3["covariance"] == "HC3" and classic["covariance"] == "nonrobust"
            and row["name"] == "x" and abs(row["std_err"] - 0.03274083) < 1e-8
            and row["coef"] == classic["coefficients"][-1]["coef"]
            and hc3["first_stage"] == classic["first_stage"]):
        raise ValueError("2SLS structural HC3 check failed")
    if not invoke("moon", "run", "--frozen", "cmd/main", "--", "--help").startswith("usage:"):
        raise ValueError("Missing CLI help")
    check(["--bad-input"], "error:", False)
    missing = ["absent-review-input.invalid" if s.startswith("examples/quickstart/")
               else s for s in args]
    check(missing, "error: cannot read absent-review-input.invalid", False)
    print("PASS  CLI output, help, invalid option and missing file", flush=True)
    invoke("moon", "build", "--frozen", "--target", "js", "--release", "examples/browser")
    print(invoke("node", "scripts/review.mjs"), end="")


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
        sys.exit(f"Review failed: {exc}")
