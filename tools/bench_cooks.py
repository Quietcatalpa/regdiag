"""Run the Cook's screening benchmark in an isolated MoonBit module."""

from pathlib import Path
import shutil
import subprocess
import tempfile
from uuid import uuid4


ROOT = Path(__file__).resolve().parent.parent

BENCH_PACKAGE = """\
import {
  "Quietcatalpa/regdiag",
  "Quietcatalpa/regdiag/linalg",
}

pkgtype(kind: "executable")
"""

# This bridge exists only in the staged module so the executable can call the
# private production screen and compare the old and shared formulas directly.
BENCH_BRIDGE = r"""
///|
pub fn bench_cooks_screen(m : Ols) -> (Int32, Array[Int32]) {
  m.cooks_screen()
}

///|
pub fn bench_check_cooks_bits(m : Ols) -> Unit {
  let full = m.influence().cooks_d
  let sd = m.scale().sqrt()
  let k = m.k.to_double()
  for i in 0..<m.nobs {
    let h = m.leverage[i]
    let e = m.resid[i]
    let old_t = e / (sd * (1.0 - h).sqrt())
    let old_d = old_t * old_t / k * h / (1.0 - h)
    let t = internal_studentized_residual(e, h, sd)
    let d = cooks_distance_from_internal(t, h, k)
    let expected = old_d.reinterpret_as_uint64()
    guard d.reinterpret_as_uint64() == expected &&
      full[i].reinterpret_as_uint64() == expected else {
      abort("Cook's distance bits differ at fitted row \{i}")
    }
  }
}
"""


def stage_module(stage):
    for name in ("moon.mod", "moon.pkg"):
        shutil.copy2(ROOT / name, stage / name)
    for source in ROOT.glob("*.mbt"):
        if not source.name.endswith(("_test.mbt", "_wbtest.mbt")):
            shutil.copy2(source, stage / source.name)
    for package in ("data", "dist", "linalg", ".mooncakes"):
        shutil.copytree(ROOT / package, stage / package)
    (stage / "bench_bridge.mbt").write_text(BENCH_BRIDGE, encoding="utf-8")
    bench = stage / "cmd" / "auditbench"
    bench.mkdir(parents=True)
    (bench / "moon.pkg").write_text(BENCH_PACKAGE, encoding="utf-8")
    shutil.copy2(ROOT / "tools" / "bench_cooks.mbt", bench / "main.mbt")


def main():
    temp_root = Path(tempfile.gettempdir()).resolve()
    stage = temp_root / f"regdiag-cooks-{uuid4().hex}"
    stage.mkdir()
    try:
        stage_module(stage)
        subprocess.run(
            [
                "moon", "run", "--frozen", "--release", "--target", "js",
                "--deny-warn", "cmd/auditbench",
            ],
            cwd=stage,
            check=True,
        )
    finally:
        if stage.resolve() == stage:
            shutil.rmtree(stage)


if __name__ == "__main__":
    main()
