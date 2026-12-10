"""Time convergence of a weakly coupled (high-Q) ring in Lumerical FDTD (issue #32).

The ring of the release check's shutoff study: a 0.45 um bus at y = -1.825 um and a ring of
outer radius 3.0 um / inner 2.55 um centred at (0, 1.6) um (0.2 um gap), 220 nm SOI, res 20.
It never reached the energy shutoff within 20 ps. This runs it at increasing time caps with a
strict shutoff and reports the through-port spectrum of each, and how much it changes from the
previous cap; the spectrum is time-converged when that change falls below --tol.

    python scripts/lumerical_ring_convergence.py --out ring --caps 20 50 100 200 [--backend gpu]
"""
import argparse
import json
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np


def ring_geometry():
    import gdstk
    bus_y = -1.825
    ring = gdstk.ellipse((0, 1.6), 3.0, inner_radius=2.55, tolerance=0.005)

    def polygons(stub_length=0.0, **kwargs):
        half = 5.0 + stub_length
        bus = [(-half, bus_y - .225), (half, bus_y - .225), (half, bus_y + .225), (-half, bus_y + .225)]
        return {(2, 0): [bus, ring.points]}
    return SimpleNamespace(total_length=10.0, input_ys=[bus_y], polygons=polygons), bus_y


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, default=Path("ring_convergence"))
    p.add_argument("--caps", type=float, nargs="+", default=[20, 50, 100, 200], help="run-time caps, ps")
    p.add_argument("--shutoff", type=float, default=1e-8)
    p.add_argument("--backend", default="gpu", choices=["cpu", "gpu"])
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--tol", type=float, default=1e-3, help="converged when max |dT| vs the previous cap < tol")
    a = p.parse_args()

    from beef import LumericalFDTDSolver, SOI_220
    g, bus_y = ring_geometry()
    wl = np.linspace(1.52, 1.58, 31)
    a.out.mkdir(parents=True, exist_ok=True)
    rows, prev = [], None
    for cap in a.caps:
        s = LumericalFDTDSolver(res=20, sim_width=10.5, sim_height=1.5, dpml=0.5, material_stack=SOI_220,
                                output_monitor_centers=[bus_y], output_monitor_widths=[3.0],
                                auto_shutoff=a.shutoff, run_time=cap * 1e-12, backend=a.backend,
                                threads=a.threads)
        t0 = time.time()
        T = np.abs(np.asarray(s.solve(g, wl).coeff("out_0"))) ** 2
        row = dict(cap_ps=cap, wall_s=time.time() - t0, T=T.tolist(), T_min=float(T.min()),
                   wl_at_min=float(wl[int(np.argmin(T))]))
        if prev is not None:
            row["max_dT_vs_previous"] = float(np.abs(T - prev).max())
            row["converged"] = row["max_dT_vs_previous"] < a.tol
        rows.append(row)
        prev = T
        (a.out / "ring_convergence.json").write_text(json.dumps(dict(shutoff=a.shutoff, backend=a.backend,
                                                                      tol=a.tol, rows=rows), indent=1) + "\n")
        print({k: v for k, v in row.items() if k != "T"}, flush=True)


if __name__ == "__main__":
    main()
