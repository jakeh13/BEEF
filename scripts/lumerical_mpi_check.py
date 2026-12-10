"""Lumerical MPI engine check (BEEF issue #35): the same section run as one threaded engine
process and as MPI processes (mpi_processes / mpi_launcher), compared in |T|, phase and wall
time. Device: the release check's 2x2 MMI (scripts/fdtdx_vs_meep.py) at --res.

    python scripts/lumerical_mpi_check.py --np 16 --launcher mpirun --out mpi_check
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
    p.add_argument("--np", type=int, default=16)
    p.add_argument("--launcher", nargs="+", default=["mpirun"])
    p.add_argument("--engine", default="ompi")
    p.add_argument("--res", type=float, default=20)
    p.add_argument("--device", default="mmi_2x2")
    p.add_argument("--out", type=Path, default=Path("lumerical_mpi_check"))
    a = p.parse_args()
    from beef import LumericalFDTDSolver

    a.out.mkdir(parents=True, exist_ok=True)
    geo, common, call = device(a.device)
    wl = WL[a.device]
    runs = {"threads": dict(threads=a.np)}
    for launcher in a.launcher:
        runs[f"mpi {launcher}"] = dict(threads=1, mpi_processes=a.np, mpi_launcher=launcher, mpi_engine=a.engine)
    rows, ref = [], None
    for name, kw in runs.items():
        s = LumericalFDTDSolver(res=a.res, run_mode="engine", dispersive=False, **kw, **common)
        t0 = time.time()
        try:
            sm = s.solve(geo, wl, **call)
        except Exception as e:                                  # report and go on
            rows.append(dict(run=name, error=repr(e)[-600:]))
            print(json.dumps(rows[-1]), flush=True)
            continue
        a_out = np.array([sm.coeff(port=f"out_{i}") for i in range(len(common["output_monitor_centers"]))])
        row = dict(run=name, wall_s=round(time.time() - t0, 1), T=(np.abs(a_out) ** 2).round(5).tolist())
        if ref is None:
            ref = a_out
        else:
            row.update(max_dT=float(np.max(np.abs(np.abs(a_out) ** 2 - np.abs(ref) ** 2))),
                       max_dphase_rad=float(np.max(np.abs(np.angle(a_out / ref)))))
        rows.append(row)
        print(json.dumps(row), flush=True)
        (a.out / "mpi_check.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
