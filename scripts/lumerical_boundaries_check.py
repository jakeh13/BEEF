"""Licensed check of LumericalFDTDSolver's boundary options (BEEF issue #34, boundaries stage).

A straight 0.5 x 0.22 um Si strip in SiO2 at 1.55 um, res 30: n_eff (phase slope of two section
lengths) and |T| with the default PML and each option. The mode is confined well inside the 3 x 2
um window, so every row should agree with the default within ~1e-3 in n_eff and |T|:
PML profiles, more PML layers, metal (PEC) z faces, periodic y faces, Bloch y faces at k = 0.

    python scripts/lumerical_boundaries_check.py --out bc_check [--threads 8]
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

H, W, WL, L0, DL = 0.22, 0.5, 1.55, 0.8, 0.2


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, default=Path("lumerical_bc_check"))
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--res", type=float, default=30)
    p.add_argument("--only", nargs="*", help="case names to run")
    a = p.parse_args()
    from beef import LumericalFDTDSolver
    from beef.geometry.uniform import UniformCrossSection
    from beef.materials.stack import MaterialStack

    a.out.mkdir(parents=True, exist_ok=True)
    st = MaterialStack(wg_height=H, sz=2.0, core_kind="si", clad_kind="sio2")
    g = UniformCrossSection([(0.0, W)], length=4.0, waveguide_height=H)
    base = dict(res=a.res, sim_width=3.0, sim_height=2.0, dpml=0.5, source_margin=0.2, monitor_margin=0.25,
                threads=a.threads, material_stack=st, dispersive=False)
    only = set(a.only or [])
    cases = {"default": {}, "pml stabilized": dict(pml_profile="stabilized"),
             "pml steep angle": dict(pml_profile="steep angle"), "pml 32 layers": dict(pml_layers=32),
             "z metal": dict(z_boundary="metal"), "y periodic": dict(y_boundary="periodic"),
             "y bloch k=0": dict(y_boundary="bloch", bloch_k={"y": 0.0})}
    rows = []
    for name, kw in cases.items():
        if only and name not in only:
            continue
        t0 = time.time()
        try:
            s = LumericalFDTDSolver(**kw, **base)
            t = s.solve_section_multi_length(g, [WL], 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                             monitor_size=3.0)[:, 0, 0, 0]
            row = dict(case=name, n_eff=float(np.angle(t[1] / t[0]) / DL * WL / (2 * math.pi)),
                       power=(np.abs(t) ** 2).tolist(), wall_s=round(time.time() - t0, 1))
        except Exception as e:
            row = dict(case=name, error=repr(e)[:500])
        rows.append(row)
        print(json.dumps(row), flush=True)
        (a.out / "boundaries_check.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
