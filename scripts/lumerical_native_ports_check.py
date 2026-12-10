"""Lumerical native ports vs BEEF mode expansions (BEEF issue #34).

For the release-check devices (scripts/fdtdx_vs_meep.py: mmi_1x2, mmi_2x2), runs
``solve_native_ports`` (Lumerical port objects, one engine run per input port) and ``solve``
(BEEF's mode source + expansion planes) from every input, and reports per (output, input) the
largest |dT| and |d phase| between the two over the band, plus the native reflections.

    python scripts/lumerical_native_ports_check.py --device mmi_1x2 mmi_2x2 --res 20 --out ports_check
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fdtdx_vs_meep import WL, device  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--device", nargs="+", default=["mmi_1x2", "mmi_2x2"])
    p.add_argument("--res", type=float, default=20)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--backend", default="cpu")
    p.add_argument("--out", type=Path, default=Path("lumerical_ports_check"))
    a = p.parse_args()
    from beef import LumericalFDTDSolver

    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in a.device:
        geo, common, _ = device(name)
        wl = WL[name]
        s = LumericalFDTDSolver(res=a.res, three_d=True, dispersive=False, conformal=True,
                                backend=a.backend, threads=a.threads, **common)
        t0 = time.time()
        native = s.solve_native_ports(geo, wl)
        t_native = time.time() - t0
        n_in = len(getattr(geo, "input_ys", [0.0]))
        for k in range(n_in):
            t0 = time.time()
            sm = s.solve(geo, wl, input_idx=k)
            t_beef = time.time() - t0
            for i in range(len(common["output_monitor_centers"])):
                a_beef = sm.coeff(port=f"out_{i}", in_mode=1, out_mode=1)
                a_nat = native["S"][(f"out_{i}", f"in_{k}")]
                dphi = np.angle(a_nat / a_beef)
                n_out = len(common["output_monitor_centers"])
                a_swap = native["S"][(f"out_{n_out - 1 - i}", f"in_{k}")]
                rows.append(dict(device=name, res=a.res, to=f"out_{i}", frm=f"in_{k}",
                                 max_dT_vs_mirror_port=float(np.max(np.abs(np.abs(a_swap) ** 2 - np.abs(a_beef) ** 2))),
                                 dphase_vs_mirror_port=np.angle(a_swap / a_beef).round(4).tolist()[:3],
                                 T_beef=(np.abs(a_beef) ** 2).round(5).tolist(),
                                 T_native=(np.abs(a_nat) ** 2).round(5).tolist(),
                                 max_dT=float(np.max(np.abs(np.abs(a_nat) ** 2 - np.abs(a_beef) ** 2))),
                                 dphase_rad=dphi.round(4).tolist(),
                                 dphase_spread_rad=float(np.ptp(np.unwrap(dphi))),
                                 wall_s=dict(native=round(t_native, 1), beef=round(t_beef, 1))))
                print(json.dumps(rows[-1]), flush=True)
            refl = native["S"][(f"in_{k}", f"in_{k}")]
            rows.append(dict(device=name, res=a.res, to=f"in_{k}", frm=f"in_{k}",
                             R_native=(np.abs(refl) ** 2).round(6).tolist()))
            print(json.dumps(rows[-1]), flush=True)
        (a.out / "native_ports_check.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
