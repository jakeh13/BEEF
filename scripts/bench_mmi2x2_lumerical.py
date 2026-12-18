"""Full-device Lumerical FDTD of the 2x2 MMI at one body length (cost benchmark).

Mirrors examples/mmi_2x2/python/mmi_2x2_fdtd.py (geometry, 220 nm SOI with
dispersion, 1.530-1.565 um at 51 points, 5.0 x 1.5 um transverse domain,
0.5 um PML, uniform 1/res mesh) on LumericalFDTDSolver. Termination differs by
construction: Lumerical stops on its energy auto-shutoff (``--auto-shutoff``)
or at the simulation time (``--run-time-factor`` x (pulse + transit)), not on
Meep's DFT field decay.

    python scripts/bench_mmi2x2_lumerical.py --length 28 --backend gpu --out DIR

Needs a Lumerical install and license in the environment (not configured here).
Writes DIR/mmi2x2_lum_L<length>.json (timings, engine log stats, T at every
wavelength) and keeps the .fsp project and engine logs in DIR/fsp.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import time

import numpy as np


def engine_stats(fsp_dir):
    """Run time, mesh time, peak memory and speed from the engine logs in fsp_dir."""
    out = dict(fdtd_s=0.0, mesh_init_s=0.0, wall_s=0.0, peak_GiB=0.0, mnodes_per_s=[],
               logs=0, early_shutoff=None, max_time_steps=None)
    for log in glob.glob(os.path.join(fsp_dir, "**", "*_p0.log"), recursive=True):
        text = open(log, errors="replace").read()
        out["logs"] += 1
        for key, pat in (("fdtd_s", r"time to run FDTD simulation:\s*([\d.eE+-]+)"),
                         ("mesh_init_s", r"time to mesh and initialize:\s*([\d.eE+-]+)"),
                         ("wall_s", r"Overall wall time measurements in seconds:\s*([\d.eE+-]+)")):
            m = re.search(pat, text)
            if m:
                out[key] += float(m.group(1))
        m = re.search(r"Peak memory used in the simulation \(GiB\):\s*([\d.eE+-]+)", text)
        if m:
            out["peak_GiB"] = max(out["peak_GiB"], float(m.group(1)))
        m = re.search(r"total FDTD solver speed on \d+ processes \(Mnodes/s\):\s*([\d.eE+-]+)", text)
        if m:
            out["mnodes_per_s"].append(float(m.group(1)))
        if re.search(r"[Ee]arly shutoff", text):
            out["early_shutoff"] = True
        m = re.search(r"[Mm]ax(?:imum)? time steps[^\d]*(\d+)", text)
        if m:
            out["max_time_steps"] = int(m.group(1))
        out.setdefault("shutoff_lines", []).extend(
            line.strip() for line in text.splitlines() if "shutoff" in line.lower())
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--length", type=float, required=True, help="MMI body length (um)")
    ap.add_argument("--res", type=float, default=40.0)
    ap.add_argument("--backend", default="gpu", choices=["gpu", "cpu"])
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--auto-shutoff", type=float, default=1e-8)
    ap.add_argument("--run-time-factor", type=float, default=10.0)
    ap.add_argument("--n-wl", type=int, default=51)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    from beef import MMI, LumericalFDTDSolver, SOI_220

    mmi = MMI(n_inputs=2, n_outputs=2, mm_length=args.length, mm_width=2.8,
              waveguide_width=0.45, taper_length=4.0, taper_width=1.3,
              waveguide_offset=1.5, waveguide_height=0.22, use_neighbor_aperture=True)
    wl = np.linspace(1.530, 1.565, args.n_wl)
    fsp_dir = os.path.join(args.out, "fsp", f"L{args.length:g}")
    solver = LumericalFDTDSolver(
        res=args.res, sim_width=5.0, sim_height=1.5, dpml=0.5,
        source_margin=0.25, monitor_margin=0.25, three_d=True,
        num_input_modes=1, num_output_modes=1,
        output_monitor_centers=[1.25, -1.25], output_monitor_widths=[2.5, 2.5],
        material_stack=SOI_220, dispersive=True, mesh="uniform", conformal=True,
        backend=args.backend, threads=args.threads if args.backend == "cpu" else None,
        auto_shutoff=args.auto_shutoff, run_time_factor=args.run_time_factor,
        keep_fsp=fsp_dir,
    )
    try:
        sim_time = float(solver._resolved_run_time(mmi.total_length, wl))
    except Exception:  # noqa: BLE001 - informational only
        sim_time = None
    t0 = time.perf_counter()
    smat = solver.solve(mmi, wl, port="top", input_mode=1)
    wall = time.perf_counter() - t0
    T_bar = smat.transmission(port="out_0", in_mode=1, out_mode=1)
    T_cross = smat.transmission(port="out_1", in_mode=1, out_mode=1)
    i = int(np.argmin(abs(wl - 1.547)))
    rec = dict(length_um=args.length, res=args.res, backend=args.backend,
               auto_shutoff=args.auto_shutoff, run_time_factor=args.run_time_factor,
               simulation_time_s_estimate=sim_time,
               run_mode=solver.run_mode, wall_s=wall, wavelengths=wl.tolist(),
               T_bar=np.asarray(T_bar).tolist(), T_cross=np.asarray(T_cross).tolist(),
               wl_1547=float(wl[i]), T_bar_1547=float(T_bar[i]), T_cross_1547=float(T_cross[i]),
               engine=engine_stats(fsp_dir), label="pre-final code")
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, f"mmi2x2_lum_L{args.length:g}.json")
    with open(path, "w") as f:
        json.dump(rec, f, indent=1)
    print(f"L={args.length:g} wall {wall:.1f} s  T_bar {T_bar[i]:.4f}  T_cross {T_cross[i]:.4f} "
          f"at {wl[i]:.3f} um -> {path}")


if __name__ == "__main__":
    main()
