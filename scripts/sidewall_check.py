"""Angled-sidewall check: n_eff of a trapezoid strip from every mode solver BEEF drives.

The strip: SOI 220 nm, 0.5 um wide at the bottom (reference_plane="bottom"), walls at
`--angle` deg (default 65, TFLN-like; 90 = vertical), Si core / SiO2 cladding, 1.55 um.
For orientation it also solves vertical strips at the trapezoid's bottom, mean and top
widths: the trapezoid's n_eff must fall between the top- and bottom-width ones, near the
mean.

Local and free by default:
  * meow EME cross-section with the MPB ("meep") and tidy3d mode backends (EMESolver);
  * MEEP's own eigenmode solve on its Yee grid (FDTDSolver.section_mode_neff, 3-D);
  * FDTDX's mode solve on its own grid (FDTDXSolver.section_mode_neff; walls drawn as one
    z slice per cell);
  * tidy3d's local mode solver on the FDTD grid (Tidy3DFDTDSolver.section_mode_neff:
    runs on this machine, no FlexCredits).
Lumerical (FDE modes via EMESolver(mode_solver="lumerical"), FDTD mode solve) only with
--lumerical, on a machine with a Lumerical install and license (PACE). Both draw the walls
as z slices (FDE: 10 nm; FDTD: one per cell).

    python scripts/sidewall_check.py [--angle 65] [--res 40] [--out sidewall_check.json]
"""
from __future__ import annotations

import argparse
import json
import math
import time

import numpy as np

from beef import EMESolver, FDTDSolver, Tidy3DFDTDSolver
from beef.geometry.sidewall import is_vertical as is_vertical_angle
from beef.geometry.uniform import UniformCrossSection
from beef.materials.stack import MaterialStack

H, W, WL, N_MODES = 0.22, 0.5, 1.55, 2
SIM_W, SIM_H = 3.0, 2.0


def _stack(angle):
    return MaterialStack(wg_height=H, sz=SIM_H, dispersive=False, sidewall_angle=angle)


def _strip(width):
    return UniformCrossSection([(0.0, width)], length=2.0, waveguide_height=H)


def _neff(kind, stack, width, res):
    g = _strip(width)
    if kind in ("meow-meep", "meow-tidy3d", "meow-lumerical"):
        s = EMESolver(num_modes=[N_MODES], num_cells=[1], lengths=[1.0], oxide_width=SIM_W,
                      oxide_height=SIM_H, res=res, material_stack=stack,
                      mode_solver=kind.split("-")[1])
        try:
            modes = s.section_modes(g, WL, -1.0, 1.0, n_modes=N_MODES)[0]
        finally:
            s.close() if hasattr(s, "close") else None
        return [float(np.real(m.neff)) for m in modes]
    if kind == "meep-fdtd":
        s = FDTDSolver(res=res, sim_width=SIM_W, sim_height=SIM_H, three_d=True, material_stack=stack)
    elif kind == "tidy3d-fdtd":
        s = Tidy3DFDTDSolver(res=res, sim_width=SIM_W, sim_height=SIM_H, material_stack=stack)
    elif kind == "fdtdx-fdtd":
        from beef import FDTDXSolver
        s = FDTDXSolver(res=res, sim_width=SIM_W, sim_height=SIM_H, material_stack=stack)
    elif kind == "lumerical-fdtd":
        from beef import LumericalFDTDSolver
        s = LumericalFDTDSolver(res=res, sim_width=SIM_W, sim_height=SIM_H, material_stack=stack)
    else:
        raise ValueError(kind)
    return np.asarray(s.section_mode_neff(g, np.array([WL]), -1.0, 1.0, N_MODES), float)[0].tolist()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--angle", type=float, default=65.0)
    ap.add_argument("--res", type=float, default=40.0)
    ap.add_argument("--lumerical", action="store_true", help="also run Lumerical (needs a license)")
    ap.add_argument("--skip-references", action="store_true",
                    help="skip the meow-tidy3d vertical strips at the bottom / mean / top widths")
    ap.add_argument("--solvers", default="meow-meep,meow-tidy3d,meep-fdtd,tidy3d-fdtd,fdtdx-fdtd",
                    help="comma list of meow-meep, meow-tidy3d, meep-fdtd, tidy3d-fdtd, fdtdx-fdtd")
    ap.add_argument("--out", default="sidewall_check.json")
    a = ap.parse_args()

    kinds = [k for k in a.solvers.split(",") if k]
    if a.lumerical:
        kinds += [k for k in ("meow-lumerical", "lumerical-fdtd") if k not in kinds]
    inset = H / math.tan(math.radians(a.angle))
    widths = {"bottom": W, "mean": W - inset, "top": W - 2 * inset}
    vertical = {}
    if not is_vertical_angle(a.angle):
        for k in kinds:                      # each solver's own vertical strip: the shift
            try:                             # 90 -> angle is what must agree across solvers
                vertical[k] = _neff(k, _stack(90.0), W, a.res)
            except NotImplementedError:
                pass
    out = {"angle_deg": a.angle, "res": a.res, "wg_height": H, "bottom_width": W,
           "top_width": widths["top"], "wavelength": WL, "trapezoid": {}, "vertical": {}}

    for k in kinds:
        t = time.time()
        try:
            out["trapezoid"][k] = {"neff": _neff(k, _stack(a.angle), W, a.res), "wall_s": time.time() - t}
        except NotImplementedError as e:
            out["trapezoid"][k] = {"not_implemented": str(e)}
        if k in vertical and "neff" in out["trapezoid"][k]:
            out["trapezoid"][k]["neff_vertical"] = vertical[k]
            out["trapezoid"][k]["shift_te0"] = out["trapezoid"][k]["neff"][0] - vertical[k][0]
        print(k, out["trapezoid"][k], flush=True)

    if not a.skip_references:
        for name, w in widths.items():
            t = time.time()
            out["vertical"][name] = {"width": w, "neff": _neff("meow-tidy3d", _stack(90.0), w, a.res),
                                     "wall_s": time.time() - t}
            print("vertical", name, out["vertical"][name], flush=True)

    got = {k: v["neff"][0] for k, v in out["trapezoid"].items() if "neff" in v}
    if got:
        vals = np.array(list(got.values()))
        out["te0_spread"] = float(vals.max() - vals.min())
        out["te0_vs_meow_tidy3d"] = {k: v - got.get("meow-tidy3d", np.nan) for k, v in got.items()}
        print("TE0 spread across solvers:", out["te0_spread"])
        shifts = [v["shift_te0"] for v in out["trapezoid"].values() if "shift_te0" in v]
        if shifts:
            out["shift_spread"] = float(max(shifts) - min(shifts))
            print("TE0 shift (angle - vertical) spread across solvers:", out["shift_spread"])
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
