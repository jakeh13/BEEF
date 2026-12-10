"""Phase slope (beta) of a straight angled-wall SOI strip from each FDTD solver, vs resolution.

The benchmark of BEEF issue #27: a 0.5 um (bottom) x 0.22 um Si strip in SiO2 with walls at
--angle deg (reference_plane "bottom"), 1.55 um, ports matched (monitor at the strip centre,
3 um window). beta comes from two section lengths 0.2 um apart (solve_section_multi_length);
n_eff = beta * wl / 2 pi. With --align the domain height is chosen so that the core's top
and bottom faces lie on grid lines (at res 50 that turned a 3.6 deg/um MEEP-Lumerical spread
into 1.9 deg/um).

    srun python scripts/angled_strip_convergence.py meep      --res 30 40 60 80 --out conv
    python      scripts/angled_strip_convergence.py lumerical --res 30 40 60 80 --out conv
    python      scripts/angled_strip_convergence.py fdtdx     --res 30 40 60 80 --out conv
    python      scripts/angled_strip_convergence.py --compare --out conv

Mode indices of the same trapezoid from every mode solver: scripts/sidewall_check.py --res R.
--compare prints, per resolution, each solver's n_eff and the spread in deg/um (beta spread x
180/pi), and writes <out>/convergence.json. Acceptance (#27): spread <= 0.3 deg/um.
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

H, W, WL, L0, DL = 0.22, 0.5, 1.55, 0.8, 0.2


def aligned_height(res, nominal=2.0, h=H):
    """Domain height near `nominal` whose grid puts z = +-h/2 on cell faces (domain centred on z = 0)."""
    k = round((nominal / 2 - h / 2) * res)
    return 2 * (k / res + h / 2)


def stack_and_strip(a, sz):
    """(material stack, core height, strip width) for --stack: the #27 SOI strip, or the LNO PDK
    rib (600 nm x-cut LN, 400 nm etch, air cover; mask on top), 1.0 um wide."""
    from beef.materials.stack import MaterialStack, RibStack
    if a.stack == "lnoi_rib":
        return RibStack(film_height=0.6, etch_depth=0.4, sz=sz, sidewall_angle=a.angle,
                        reference_plane="top"), 0.6, 1.0
    return MaterialStack(wg_height=H, sz=sz, sidewall_angle=a.angle, reference_plane="bottom"), H, W


def run(a):
    from beef import FDTDSolver, FDTDXSolver, LumericalFDTDSolver
    from beef.geometry.uniform import UniformCrossSection
    from beef.materials.stack import MaterialStack

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    root = True
    if a.solver == "meep":
        import meep as mp
        root = mp.am_master()
    for res in a.res:
        h0 = 0.6 if a.stack == "lnoi_rib" else H
        sz = aligned_height(res, 3.0 if a.stack == "lnoi_rib" else 2.0, h0) if a.align else 2.0
        stack, h, width = stack_and_strip(a, sz)
        cfg = dict(res=res, sim_width=4.0 if a.stack == "lnoi_rib" else 3.0, sim_height=sz, dpml=0.5,
                   dispersive=False, material_stack=stack)
        if a.solver == "meep":
            solver = FDTDSolver(three_d=True, source_margin=0.0, monitor_margin=0.25, decay_tol=1e-9, **cfg)
        elif a.solver == "fdtdx":
            solver = FDTDXSolver(backend=a.backend, dtype="float32", source_margin=0.2, monitor_margin=0.25,
                                 subpixel_smoothing=a.fdtdx_smoothing,
                                 z_align_faces=(False if a.fdtdx_no_z_align else True if a.fdtdx_z_align else None), **cfg)
        else:
            solver = LumericalFDTDSolver(threads=a.threads, source_margin=0.2, monitor_margin=0.25,
                                         conformal=True, **cfg)
        g = UniformCrossSection([(0.0, width)], length=4.0, waveguide_height=h)
        t0 = time.time()
        t = solver.solve_section_multi_length(g, [WL], 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                              monitor_size=3.0)[:, 0, 0, 0]
        beta = float(np.angle(t[1] / t[0]) / DL)
        label = a.solver + ("-smooth" if a.fdtdx_smoothing else "") + ("-nozalign" if a.fdtdx_no_z_align else "-zalign" if a.fdtdx_z_align else "")
        row = dict(solver=label, stack=a.stack, res=res, angle=a.angle, sim_height=sz, aligned=a.align,
                   power=(np.abs(t) ** 2).tolist(), beta_rad_per_um=beta,
                   n_eff=beta * WL / (2 * math.pi), wall_s=time.time() - t0)
        if root:
            (out / f"{label}_{a.stack}_res{res:g}_a{a.angle:g}.json").write_text(json.dumps(row, indent=1) + "\n")
            print(json.dumps(row), flush=True)


def compare(a):
    rows = [r for r in (json.loads(p.read_text()) for p in Path(a.out).glob("*_res*_a*.json"))
            if r.get("stack", "soi") == a.stack]
    report = {}
    for res in sorted({r["res"] for r in rows}):
        at = {r["solver"]: r for r in rows if r["res"] == res}
        betas = [r["beta_rad_per_um"] for r in at.values()]
        report[f"{res:g}"] = dict(
            n_eff={s: round(r["n_eff"], 5) for s, r in sorted(at.items())},
            power_min={s: round(min(r["power"]), 5) for s, r in sorted(at.items())},
            spread_deg_per_um=round(math.degrees(max(betas) - min(betas)), 3) if len(betas) > 1 else None)
    print(json.dumps(report, indent=1))
    (Path(a.out) / "convergence.json").write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("solver", nargs="?", choices=["meep", "fdtdx", "lumerical"])
    p.add_argument("--res", type=float, nargs="+", default=[30, 40, 60, 80])
    p.add_argument("--angle", type=float, default=65.0)
    p.add_argument("--stack", default="soi", choices=["soi", "lnoi_rib"],
                   help="soi: the #27 0.5 x 0.22 um Si strip; lnoi_rib: 1.0 um LNO PDK rib (RibStack)")
    p.add_argument("--no-align", dest="align", action="store_false")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--backend", default="gpu", help="FDTDX backend")
    p.add_argument("--fdtdx-smoothing", action="store_true", help="FDTDX subpixel_smoothing (x-y edges)")
    p.add_argument("--fdtdx-z-align", action="store_true", help="force FDTDX z_align_faces=True")
    p.add_argument("--fdtdx-no-z-align", action="store_true",
                   help="FDTDX z_align_faces=False (default: on for angled walls, slice faces on grid lines)")
    p.add_argument("--out", default="angled_strip_convergence")
    p.add_argument("--compare", action="store_true")
    a = p.parse_args()
    if a.compare:
        compare(a)
    elif a.solver:
        run(a)
    else:
        p.error("give a solver or --compare")
