"""Licensed check of LumericalFDTDSolver's mesh and material controls (BEEF issue #33).

A straight 0.5 x 0.22 um Si strip in SiO2 at 1.55 um; n_eff from the phase slope of two section
lengths (solve_section_multi_length), as scripts/angled_strip_convergence.py:

  * mesh_info() of the auto mesh at accuracy 2, with min step 5 nm, and with grading 1.2 / off
  * every mesh_refinement variant on the uniform res-30 mesh
  * Lumerical's database Si / SiO2 (Palik, fitted by Lumerical) vs BEEF's Sellmeier models,
    both dispersive over 1.50-1.60 um, plus a material_fit variant

    python scripts/lumerical_mesh_materials_check.py --out mesh_check [--threads 8]
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

H, W, L0, DL = 0.22, 0.5, 0.8, 0.2
WLS = np.array([1.50, 1.55, 1.60])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, default=Path("lumerical_mesh_check"))
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--res", type=float, default=30)
    a = p.parse_args()
    from beef import LumericalFDTDSolver
    from beef.geometry.uniform import UniformCrossSection
    from beef.materials.stack import MaterialStack

    a.out.mkdir(parents=True, exist_ok=True)
    st = MaterialStack(wg_height=H, sz=2.0, core_kind="si", clad_kind="sio2")
    g = UniformCrossSection([(0.0, W)], length=4.0, waveguide_height=H)
    base = dict(res=a.res, sim_width=3.0, sim_height=2.0, dpml=0.5, source_margin=0.2, monitor_margin=0.25,
                threads=a.threads, material_stack=st)
    rows = []

    def record(name, **row):
        row = dict(case=name, **row)
        rows.append(row)
        print(json.dumps(row), flush=True)
        (a.out / "mesh_materials_check.json").write_text(json.dumps(rows, indent=1) + "\n")

    def neff(s, wls):
        t0 = time.time()
        t = s.solve_section_multi_length(g, wls, 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                         monitor_size=3.0)[:, :, 0, 0]
        beta = np.angle(t[1] / t[0]) / DL
        return dict(wavelengths=list(map(float, wls)), n_eff=(beta * np.asarray(wls) / (2 * math.pi)).tolist(),
                    power=(np.abs(t) ** 2).min(axis=0).tolist(), wall_s=round(time.time() - t0, 1))

    for name, kw in {"auto": {}, "auto_min5nm": dict(mesh_min_step=0.005),
                     "auto_grading1.2": dict(mesh_grading=1.2), "auto_nograding": dict(mesh_grading=False)}.items():
        try:
            s = LumericalFDTDSolver(mesh="auto", dispersive=False, **kw, **base)
            record(f"mesh_info {name}", **s.mesh_info(g, [1.55], 0.0, L0))
        except Exception as e:                                  # report and go on
            record(f"mesh_info {name}", error=repr(e))
    for ref in LumericalFDTDSolver.MESH_REFINEMENTS:
        try:
            record(f"refinement {ref}", **neff(LumericalFDTDSolver(dispersive=False, mesh_refinement=ref, **base),
                                                [1.55]))
        except Exception as e:
            record(f"refinement {ref}", error=repr(e))
    db = {"si": "Si (Silicon) - Palik", "sio2": "SiO2 (Glass) - Palik"}
    for name, kw in {"beef sellmeier": {}, "lumerical palik": dict(lumerical_materials=db),
                     "lumerical palik fit6": dict(lumerical_materials=db,
                                                  material_fit=dict(tolerance=1e-4, max_coefficients=6))}.items():
        try:
            record(f"materials {name}", **neff(LumericalFDTDSolver(dispersive=True, **kw, **base), WLS))
        except Exception as e:
            record(f"materials {name}", error=repr(e))


if __name__ == "__main__":
    main()
