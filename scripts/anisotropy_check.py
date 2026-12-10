"""Diagonal anisotropy check (BEEF #29): TE / TM effective indices of x-cut and z-cut LiNbO3
strips (1.2 um x 0.6 um, SiO2 clad, 1.55 um) from MEEP FDTD (epsilon_diag; phase slope of two
section lengths, mode parity selecting TE or TM) and from meow's tidy3d mode solver (diagonal
permittivity). Isotropic n_e / n_o strips are reference points.

    srun python scripts/anisotropy_check.py --res 30 40 60 --out aniso
    python scripts/anisotropy_check.py --lumerical --res 40 --out aniso   # Lumerical FDTD, mode 1
    python scripts/anisotropy_check.py --fdtdx --res 40 --out aniso       # FDTDX (GPU), mode 1

--rib: the LNO PDK rib instead (RibStack: 600 nm x-cut LN film, 400 nm etch, 200 nm slab, SiO2
BOX, air cover; ridge 1.2 um wide at the top), at each of --angles (sidewall angle, deg). x-cut /
y and isotropic n_e / n_o films, TE and TM selected by polarization in every solver (in x-cut
LN the TE mode sees n_e < n_o, so the highest-index mode is not always TE): meow-tidy3d by its
TE fraction, MEEP by the y mirror parity (the rib has no z mirror), Lumerical by its y symmetry
plane, FDTDX by filter_pol.

    srun python scripts/anisotropy_check.py --rib --res 40 60 --out aniso_rib
    python scripts/anisotropy_check.py --rib --lumerical --res 40 --out aniso_rib
    python scripts/anisotropy_check.py --rib --fdtdx --res 40 --out aniso_rib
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
    p.add_argument("--lumerical", action="store_true",
                   help="instead: Lumerical FDTD mode-1 phase slope vs meow-tidy3d's highest-index mode")
    p.add_argument("--fdtdx", action="store_true",
                   help="instead: FDTDX mode-1 phase slope and FDTDX's own mode solve vs meow-tidy3d")
    p.add_argument("--backend", default="gpu", help="FDTDX backend")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--rib", action="store_true", help="the x-cut LN rib (RibStack) instead of the strip")
    p.add_argument("--angles", type=float, nargs="+", default=[90.0, 65.0], help="rib sidewall angles (deg)")
    a = p.parse_args()
    if a.rib:
        return rib(a)
    from beef import EMESolver
    from beef.geometry.uniform import UniformCrossSection
    from beef.materials.stack import MaterialStack, lithium_niobate_axes

    cases = {"x-cut/y": lithium_niobate_axes("x", "y"), "z-cut/x": lithium_niobate_axes("z", "x"),
             "iso n_e": "ln_e", "iso n_o": "ln_o"}
    g = UniformCrossSection([(0.0, W)], length=4.0, waveguide_height=H)
    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    if a.lumerical or a.fdtdx:
        from beef import FDTDXSolver, LumericalFDTDSolver
        for res in a.res:
            for name, kind in cases.items():
                st = MaterialStack(wg_height=H, sz=3.0, core_kind=kind, dispersive=False)
                eme = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=4.0, oxide_height=3.0,
                                res=res, material_stack=st, mode_solver="tidy3d", dispersive=False)
                top = float(eme.section_modes(g, WL, -1.0, 1.0, n_modes=2)[0][0].neff.real)
                cfg = dict(res=res, sim_width=4.0, sim_height=3.0, dpml=0.6, dispersive=False,
                           source_margin=0.2, monitor_margin=0.25, material_stack=st)
                if a.fdtdx:
                    s = FDTDXSolver(backend=a.backend, dtype="float32", **cfg)
                else:
                    s = LumericalFDTDSolver(threads=a.threads, **cfg)
                t = s.solve_section_multi_length(g, [WL], 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                                 monitor_size=3.0)[:, 0, 0, 0]
                key = "fdtdx" if a.fdtdx else "lumerical"
                row = dict(res=res, case=name, meow_tidy3d_mode1=top,
                           **{f"{key}_fdtd": float(np.angle(t[1] / t[0]) / DL * WL / (2 * math.pi))},
                           power=(np.abs(t) ** 2).tolist())
                if a.fdtdx:
                    row["fdtdx_mode1"] = float(np.real(s.mode_neff(g, 0.0, WL)[0]))
                rows.append(row)
                print(json.dumps(row), flush=True)
                (a.out / f"anisotropy_{key}.json").write_text(json.dumps(rows, indent=1) + "\n")
        return
    import meep as mp
    from beef import FDTDSolver

    mp.verbosity(0)
    # MEEP parities are of the mirror planes y = 0 and z = 0. This mapping matches meow-tidy3d's
    # TE (E along device y) and TM; the reverse one swapped them (PACE job 16896071).
    parity = {"TE": mp.ODD_Y + mp.EVEN_Z, "TM": mp.EVEN_Y + mp.ODD_Z}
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


def _meow_te_tm(eme, g, n_modes=6):
    """{"TE": n_eff, "TM": n_eff}: the highest-index mode of each polarization (TE: E along
    device y, meow's Ex, dominant)."""
    out = {}
    for m in eme.section_modes(g, WL, -1.0, 1.0, n_modes=n_modes)[0]:
        pol = "TE" if (abs(m.Ex) ** 2).sum() > (abs(m.Ey) ** 2).sum() else "TM"
        out.setdefault(pol, float(m.neff.real))
    return out


def rib(a):
    from beef import EMESolver, RibStack
    from beef.geometry.uniform import UniformCrossSection
    from beef.materials.stack import lithium_niobate_axes

    cases = {"x-cut/y": lithium_niobate_axes("x", "y"), "iso n_e": "ln_e", "iso n_o": "ln_o"}
    g = UniformCrossSection([(0.0, W)], length=4.0, waveguide_height=H)
    a.out.mkdir(parents=True, exist_ok=True)
    key = "fdtdx" if a.fdtdx else "lumerical" if a.lumerical else "meep"
    rows = []
    master = True
    if key == "meep":
        import meep as mp
        mp.verbosity(0)
        master = mp.am_master()
        parity = {"TE": mp.ODD_Y, "TM": mp.EVEN_Y}        # y mirror only (no z mirror in a rib)
    for res in a.res:
        for angle in a.angles:
            for name, kind in cases.items():
                st = RibStack(film_height=H, etch_depth=0.4, sz=3.0, core_kind=kind, sidewall_angle=angle)
                eme = EMESolver(num_modes=[6], num_cells=[1], lengths=[1.0], oxide_width=4.0, oxide_height=3.0,
                                res=res, material_stack=st, mode_solver="tidy3d", dispersive=False)
                modes = _meow_te_tm(eme, g)
                for pol in ("TE", "TM"):
                    row = dict(res=res, angle=angle, case=name, pol=pol, meow_tidy3d=modes.get(pol))
                    if not a.skip_meep or key != "meep":
                        t, extra = _rib_fdtd(a, key, st, res, pol, g, parity if key == "meep" else None)
                        row.update({f"{key}_fdtd": float(np.angle(t[1] / t[0]) / DL * WL / (2 * math.pi)),
                                    f"{key}_power": (np.abs(t) ** 2).tolist(), **extra})
                    rows.append(row)
                    if master:
                        print(json.dumps(row), flush=True)
                        (a.out / f"anisotropy_rib_{key}.json").write_text(json.dumps(rows, indent=1) + "\n")


def _rib_fdtd(a, key, st, res, pol, g, parity):
    """Transmission of the selected-polarization fundamental over L0 and L0 + DL, and extras."""
    cfg = dict(res=res, sim_width=4.0, sim_height=3.0, dpml=0.6, dispersive=False, material_stack=st)
    extra = {}
    if key == "meep":
        from beef import FDTDSolver
        s = FDTDSolver(three_d=True, source_margin=0.0, monitor_margin=0.25, decay_tol=1e-9,
                       eig_parity=parity[pol], **cfg)
    elif key == "fdtdx":
        from beef import FDTDXSolver
        s = FDTDXSolver(backend=a.backend, dtype="float32", source_margin=0.2, monitor_margin=0.25,
                        filter_pol=pol.lower(), **cfg)
        extra["fdtdx_mode"] = float(np.real(s.mode_neff(g, 0.0, WL)[0]))
    else:
        from beef import LumericalFDTDSolver
        # TE (Ey dominant) is anti-symmetric about the y = 0 plane in Lumerical's convention
        s = LumericalFDTDSolver(threads=a.threads, source_margin=0.2, monitor_margin=0.25,
                                y_symmetry="anti-symmetric" if pol == "TE" else "symmetric", **cfg)
    t = s.solve_section_multi_length(g, [WL], 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                     monitor_size=3.0)[:, 0, 0, 0]
    return t, extra


if __name__ == "__main__":
    main()
