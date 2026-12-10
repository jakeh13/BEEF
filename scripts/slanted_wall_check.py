"""Slanted / blazed wall check (BEEF #28): a leaning Si strip in every engine.

The strip: SOI 220 nm, mask 0.5 um wide at the TOP face (reference_plane "top"), Si core /
SiO2 cladding (frozen indices), 1.55 um. Profiles (beef.WallProfile):

* ``vertical``  -- reference;
* ``lean0``     -- WallProfile.slanted(1e-3, 90): the leaning (z-sliced) code path at a lean
                   too small to matter; must reproduce ``vertical`` up to the staircase;
* ``slant15``   -- WallProfile.slanted(15, 90): both walls tilted 15 deg toward +y
                   (parallelogram, same area as the vertical strip);
* ``slant15x``  -- WallProfile.slanted(15, 0): the same lean along the propagation axis; a
                   straight strip's cross-section is unchanged, so n_eff must equal ``vertical``;
* ``blaze70``   -- WallProfile.blazed(70, 90): +y wall vertical, -y wall at 70 deg
                   (bottom 0.58 um wide).

Per profile and resolution: meow's tidy3d mode solver on the exact cross-section (the
reference), the engine's own mode solve on its own grid (``section_mode_neff``), and the
engine's FDTD phase slope over two section lengths (mode 1, ``solve_section_multi_length``).

    srun --mpi=pmi2 -n 8 python scripts/slanted_wall_check.py meep --res 30 40 --out out
    python scripts/slanted_wall_check.py fdtdx --res 30 40 --out out         # GPU
    python scripts/slanted_wall_check.py lumerical --res 30 40 --out out     # license
    python scripts/slanted_wall_check.py modes --res 40 --out out            # meow only
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

WL, W, H, L0, DL = 1.55, 0.5, 0.22, 0.8, 0.2
SIM_W, SIM_H = 3.0, 2.0


def profiles():
    from beef import WallProfile
    return {"vertical": None, "lean0": WallProfile.slanted(1e-3, 90.0),
            "slant15": WallProfile.slanted(15.0, 90.0), "slant15x": WallProfile.slanted(15.0, 0.0),
            "blaze70": WallProfile.blazed(70.0, 90.0)}


def stack(profile):
    from beef.materials.stack import MaterialStack
    return MaterialStack(wg_height=H, sz=SIM_H, dispersive=False, reference_plane="top",
                         wall_profile=profile)


def meow_neff(st, res, g):
    from beef import EMESolver
    eme = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=SIM_W, oxide_height=SIM_H,
                    res=res, material_stack=st, mode_solver="tidy3d", dispersive=False)
    return float(eme.section_modes(g, WL, -1.0, 1.0, n_modes=2)[0][0].neff.real)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("engine", choices=["meep", "fdtdx", "lumerical", "modes"])
    p.add_argument("--res", type=float, nargs="+", default=[30, 40])
    p.add_argument("--profiles", nargs="+", default=list(profiles()))
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--backend", default="gpu")
    p.add_argument("--no-fdtd", action="store_true", help="mode solves only")
    p.add_argument("--out", type=Path, default=Path("slanted_wall_check"))
    a = p.parse_args()
    from beef.geometry.uniform import UniformCrossSection

    master = True
    if a.engine == "meep":
        import meep as mp
        mp.verbosity(0)
        master = mp.am_master()
    g = UniformCrossSection([(0.0, W)], length=4.0, waveguide_height=H)
    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for res in a.res:
        for name in a.profiles:
            prof = profiles()[name]
            st = stack(prof)
            row = dict(engine=a.engine, res=res, profile=name,
                       wall=None if prof is None else prof._asdict(),
                       front_back_deg=None if prof is None else [prof.front_angle, prof.back_angle],
                       meow_tidy3d=meow_neff(st, res, g))
            cfg = dict(res=res, sim_width=SIM_W, sim_height=SIM_H, dpml=0.6, dispersive=False,
                       source_margin=0.2, monitor_margin=0.25, material_stack=st)
            if a.engine == "meep":
                from beef import FDTDSolver
                # leaning walls need eps_averaging=False in MEEP; the vertical reference too,
                # so the lean's shift is measured on one discretization
                cfg.update(three_d=True, source_margin=0.0, decay_tol=1e-9, eps_averaging=False)
                s = FDTDSolver(**cfg)
            elif a.engine == "fdtdx":
                from beef import FDTDXSolver
                s = FDTDXSolver(backend=a.backend, dtype="float32", **cfg)
            elif a.engine == "lumerical":
                from beef import LumericalFDTDSolver
                s = LumericalFDTDSolver(threads=a.threads, **cfg)
            else:
                s = None
            if s is not None:
                row["own_mode"] = float(np.asarray(s.section_mode_neff(g, np.array([WL]), -1.0, 1.0, 1),
                                                   float).ravel()[0])
                if not a.no_fdtd:
                    t = s.solve_section_multi_length(g, [WL], 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                                     monitor_size=SIM_W)[:, 0, 0, 0]
                    row.update(fdtd_phase=float(np.angle(t[1] / t[0]) / DL * WL / (2 * math.pi)),
                               power=(np.abs(t) ** 2).tolist())
            rows.append(row)
            if master:
                print(json.dumps(row), flush=True)
                (a.out / f"slanted_{a.engine}.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
