"""Diagonal anisotropy check (BEEF #29): TE / TM effective indices of x-cut and z-cut LiNbO3
strips (1.2 um x 0.6 um, SiO2 clad, 1.55 um) from MEEP FDTD (epsilon_diag; phase slope of two
section lengths, mode parity selecting TE or TM) and from meow's tidy3d mode solver (diagonal
permittivity). Isotropic n_e / n_o strips are reference points.

    srun python scripts/anisotropy_check.py --res 30 40 60 --out aniso
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

WL, W, H, L0, DL = 1.55, 1.2, 0.6, 0.8, 0.2


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--res", type=float, nargs="+", default=[30, 40, 60])
    p.add_argument("--out", type=Path, default=Path("anisotropy_check"))
    p.add_argument("--skip-meep", action="store_true")
    a = p.parse_args()
    import meep as mp
    from beef import EMESolver, FDTDSolver
    from beef.geometry.uniform import UniformCrossSection
    from beef.materials.stack import MaterialStack, lithium_niobate_axes

    mp.verbosity(0)
    cases = {"x-cut/y": lithium_niobate_axes("x", "y"), "z-cut/x": lithium_niobate_axes("z", "x"),
             "iso n_e": "ln_e", "iso n_o": "ln_o"}
    parity = {"TE": mp.EVEN_Y + mp.ODD_Z, "TM": mp.ODD_Y + mp.EVEN_Z}
    g = UniformCrossSection([(0.0, W)], length=4.0, waveguide_height=H)
    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for res in a.res:
        for name, kind in cases.items():
            st = MaterialStack(wg_height=H, sz=3.0, core_kind=kind, dispersive=False)
            eme = EMESolver(num_modes=[4], num_cells=[1], lengths=[1.0], oxide_width=4.0, oxide_height=3.0,
                            res=res, material_stack=st, mode_solver="tidy3d", dispersive=False)
            modes = {}
            for m in eme.section_modes(g, WL, -1.0, 1.0, n_modes=4)[0]:
                pol = "TE" if (abs(m.Ex) ** 2).sum() > (abs(m.Ey) ** 2).sum() else "TM"
                modes.setdefault(pol, float(m.neff.real))
            for pol in ("TE", "TM"):
                row = dict(res=res, case=name, pol=pol, meow_tidy3d=modes.get(pol))
                if not a.skip_meep:
                    s = FDTDSolver(res=res, sim_width=4.0, sim_height=3.0, dpml=0.6, three_d=True, dispersive=False,
                                   source_margin=0.0, monitor_margin=0.25, decay_tol=1e-9, material_stack=st,
                                   eig_parity=parity[pol])
                    t = s.solve_section_multi_length(g, [WL], 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                                     monitor_size=3.0)[:, 0, 0, 0]
                    row.update(meep_fdtd=float(np.angle(t[1] / t[0]) / DL * WL / (2 * math.pi)),
                               meep_power=(np.abs(t) ** 2).tolist())
                rows.append(row)
                if mp.am_master():
                    print(json.dumps(row), flush=True)
                    (a.out / "anisotropy_check.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
