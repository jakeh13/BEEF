"""MPI check: EMESolver mode solves distributed over ranks == the serial path.

    srun -n <N> python scripts/check_distributed_modes.py [--n-wl 11] [--n-modes 14]

Solves the 2x2 MMI body cross-section (examples/mmi_2x2) at n_wl wavelengths both
ways and prints max |Δneff| and max |Δfield| (rank 0), plus each path's wall time.
"""
import argparse
import time

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-wl", type=int, default=11)
    ap.add_argument("--n-modes", type=int, default=14)
    a = ap.parse_args()
    import meep as mp
    import meow as mw
    from beef import MMI, EMESolver, SOI_220
    from beef._utils import extrude_polygons

    mmi = MMI(n_inputs=2, n_outputs=2, mm_length=28.0, mm_width=2.8, waveguide_width=0.45,
              taper_length=4.0, taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22)
    wl = np.linspace(1.530, 1.565, a.n_wl)
    out = {}
    for flag in (False, True):
        s = EMESolver(num_modes=[a.n_modes], num_cells=[1], lengths=[1.0], oxide_width=5.0,
                      oxide_height=1.5, res=40.0, material_stack=SOI_220, mode_solver="meep",
                      distribute_mode_solves=flag)
        polys = mmi.section_gds(-5.0, 5.0, s.oxide_width)
        structs = extrude_polygons(polys, s._extrusion_rules(wl))
        cells = mw.create_cells(structures=structs, mesh=s._build_mesh(), Ls=[1.0])
        t0 = time.perf_counter()
        _, modes = s._modes_for_wavelengths(cells, wl, [a.n_modes] * len(cells))
        out[flag] = (time.perf_counter() - t0, modes)
    if mp.am_really_master():
        (ts, ms), (td, md) = out[False], out[True]
        dn = max(abs(x.neff - y.neff) for rw, rd in zip(ms, md) for cs, cd in zip(rw, rd)
                 for x, y in zip(cs, cd))
        df = max(float(np.max(abs(getattr(x, c) - getattr(y, c))))
                 for rw, rd in zip(ms, md) for cs, cd in zip(rw, rd) for x, y in zip(cs, cd)
                 for c in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz"))
        print(f"ranks {mp.count_processors()} n_wl {a.n_wl} n_modes {a.n_modes}: serial {ts:.1f} s, "
              f"distributed {td:.1f} s, max|dneff| {dn:.3e}, max|dfield| {df:.3e}", flush=True)


if __name__ == "__main__":
    main()
