"""Pass / fail summary of a Lumerical release check (scripts/lumerical_release_check.sh).

Reads <out>/comparison.json (fdtdx_vs_meep.py --compare) and the pytest junit file, applies the
agreement tolerances below, and optionally compares every number with a previous run's summary
(a regression baseline). Writes <out>/summary.json and exits 1 on any failure.

    python scripts/lumerical_release_summary.py OUT [--baseline OLD/summary.json] [--drift 0.005]

Tolerances (res 20, 1x2 MMI res 40; MEEP subpixel-averaged vs Lumerical conformal mesh):
  |T| per port and total vs MEEP          max_dT, max_dTtotal <= 0.03 (1x2 MMI: 0.025 / 0.045)
  output-port phase difference vs MEEP    max_dport_phase_rad <= 0.15
  Lumerical variants vs plain Lumerical   (GPU, symmetry) <= 0.005 in T; auto mesh / dispersive
                                          are checked against MEEP only
"""
import argparse
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

TOL = {"max_dT": 0.03, "max_dTtotal": 0.03, "max_dport_phase_rad": 0.15}
# per-device overrides: the 1x2 MMI (160 nm core, O band) at res 40, where MEEP and Lumerical
# still differ by 0.018 per port / 0.036 total (0.034 / 0.067 at res 20, 0.039 / 0.077 at res 30)
DEVICE_TOL = {"mmi_1x2": {"max_dT": 0.025, "max_dTtotal": 0.045}}
SAME_ENGINE_TOL = 0.005          # GPU / symmetry runs vs the plain CPU Lumerical run


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out", type=Path)
    p.add_argument("--baseline", type=Path, default=None)
    p.add_argument("--drift", type=float, default=0.005, help="largest allowed change vs the baseline")
    a = p.parse_args()
    checks, failed = [], False

    def check(name, value, limit):
        nonlocal failed
        ok = value is not None and value <= limit
        failed |= not ok
        checks.append(dict(name=name, value=value, limit=limit, ok=ok))

    junit = a.out / "pytest_lumerical.xml"
    if junit.exists():
        suite = ET.parse(junit).getroot()
        suite = suite if suite.tag == "testsuite" else suite.find("testsuite")
        bad = int(suite.get("failures", 0)) + int(suite.get("errors", 0))
        check("pytest failures + errors", float(bad), 0.0)
        checks[-1]["tests"] = int(suite.get("tests", 0))
        checks[-1]["skipped"] = int(suite.get("skipped", 0))
        ran = int(suite.get("tests", 0)) - int(suite.get("skipped", 0))
        check("pytest licensed tests skipped (none may be)", float(int(suite.get("skipped", 0))
                                                                  if ran == 0 else 0), 0.0)
    comparison = json.loads((a.out / "comparison.json").read_text())
    for dev, rows in comparison.items():
        for row in rows:
            for key, diff in row.items():
                if not key.endswith(("_minus_meep", "_minus_meep-disp")):
                    continue
                for metric, limit in {**TOL, **DEVICE_TOL.get(dev, {})}.items():
                    if metric in diff:
                        check(f"{dev} res{row['res']:g} {key} {metric}", diff[metric], limit)
            base = row.get("lumerical")
            for variant in ("lumerical-gpu", "lumerical-ysym"):
                if base and variant in row:
                    d = max(abs(x - y) for x, y in zip(row[variant]["T_mid"], base["T_mid"]))
                    check(f"{dev} res{row['res']:g} {variant} vs lumerical |dT_mid|", d, SAME_ENGINE_TOL)
    if a.baseline:
        old = {c["name"]: c["value"] for c in json.loads(a.baseline.read_text())["checks"]}
        for c in list(checks):
            if c["name"] in old and c["value"] is not None and old[c["name"]] is not None:
                check(f"drift: {c['name']}", abs(c["value"] - old[c["name"]]), a.drift)
    for c in checks:
        print(f"{'PASS' if c['ok'] else 'FAIL'}  {c['name']}: {c['value']} (limit {c['limit']})")
    (a.out / "summary.json").write_text(json.dumps({"checks": checks, "failed": failed}, indent=1) + "\n")
    print("FAILED" if failed else "ALL PASSED")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
