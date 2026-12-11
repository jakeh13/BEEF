"""Full permittivity tensor check (BEEF #30): x-cut LiNbO3 strip (1.2 um x 0.6 um, SiO2 clad,
1.55 um) propagating at phi = 0..90 deg from crystal y in the film plane
(`lithium_niobate_tensor("x", phi)`; device-frame eps has an xy term in between). TE-like (E
along device y) and TM-like (E along z) effective indices, selected by polarization, never by
mode number (x-cut along y: TE sees n_e < n_o, so mode 1 is TM-like):

  reference   tidy3d's tensorial eigen solver (tidy3d-extras EigSolver, local and free) on a
              grid-aligned strip raster at each --res, plus a (second-order) Richardson
              extrapolation of the two finest; and Tidy3DFDTDSolver's own local ModeSolver (td.FullyAnisotropicMedium
              for phi != 0, 90; td.AnisotropicMedium, subpixel-averaged, at 0 / 90) for comparison.
              TE / TM by the TE fraction |E_y|^2 / (|E_y|^2 + |E_z|^2).
  meep        MEEP FDTD phase slope over two section lengths; TE / TM by the z mirror parity
              (EVEN_Z / ODD_Z: the strip is z symmetric and an in-plane rotation keeps the z mirror;
              the y parity is refused for phi != 0, 90).
  fdtdx       FDTDX FDTD phase slope, filter_pol="te" / "tm" (needs tidy3d-extras for the
              tensorial mode solver), and FDTDX's own mode solve.
  lumerical   Lumerical FDTD phase slope, mode_polarization="te" / "tm" (matrix transform grid
              attribute).

At phi = 0 and 90 the stack reduces to `lithium_niobate_axes("x", "y" / "z")`, so those rows are
the diagonal (#29) results exactly (same media, same cache keys).

    python scripts/tensor_check.py reference --res 40 80 120 --out tensor
    srun python scripts/tensor_check.py meep --res 30 40 --out tensor
    python scripts/tensor_check.py fdtdx --res 40 --out tensor
    python scripts/tensor_check.py lumerical --res 40 --out tensor
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

WL, W, H, L0, DL = 1.55, 1.2, 0.6, 0.8, 0.2
ANGLES = [0.0, 30.0, 45.0, 60.0, 90.0]


def _stack(phi):
    from beef.materials.stack import MaterialStack, lithium_niobate_tensor
    return MaterialStack(wg_height=H, sz=3.0, core_kind=lithium_niobate_tensor("x", phi), dispersive=False)


def _geometry():
    from beef.geometry.uniform import UniformCrossSection
    return UniformCrossSection([(0.0, W)], length=4.0, waveguide_height=H)


def _phase_neff(t):
    return float(np.angle(t[1] / t[0]) / DL * WL / (2 * math.pi))


def raw_modes(phi, res, span_y=6.0, span_z=5.0, n_modes=4):
    """{"TE": n, "TM": n} of the strip from tidy3d's tensorial eigen solver on a staircase
    raster whose cell edges lie on the core faces (uniform 1/res grid)."""
    from types import SimpleNamespace
    from tidy3d_extras.mode import EigSolver
    from beef.materials.stack import sellmeier_index
    d = 1.0 / res
    y = np.arange(-span_y / 2, span_y / 2 + 0.5 * d, d)
    z = np.arange(-span_z / 2, span_z / 2 + 0.5 * d, d)
    yc, zc = 0.5 * (y[1:] + y[:-1]), 0.5 * (z[1:] + z[:-1])
    core = ((np.abs(yc)[:, None] < W / 2) & (np.abs(zc)[None, :] < H / 2)).astype(float)
    clad = sellmeier_index("sio2", WL) ** 2
    m = _stack(phi).core_eps(WL)
    m = m.matrix() if hasattr(m, "matrix") else np.diag(np.broadcast_to(np.asarray(m, float), (3,)))
    p = [1, 2, 0]                     # tidy3d's frame (x, y, z) = device (y, z, x)
    t = m[np.ix_(p, p)]
    eps = [clad * (i == j) * (1 - core) + t[i, j] * core for i in range(3) for j in range(3)]
    spec = SimpleNamespace(num_modes=n_modes, target_neff=None, num_pml=(0, 0), filter_pol=None,
                           angle_theta=0.0, angle_phi=0.0, bend_radius=None, precision="double",
                           bend_axis=None, track_freq="central", group_index_step=False)
    (e, _), neff = EigSolver.compute_modes(eps_cross=eps, coords=[y, z], freq=299792458.0 / (WL * 1e-6),
                                           mode_spec=spec, precision="double")[:2]
    out = {}
    for k in np.argsort(-np.real(neff)):
        ey, ez = (np.abs(e[0][..., k]) ** 2).sum(), (np.abs(e[1][..., k]) ** 2).sum()
        out.setdefault("TE" if ey > ez else "TM", float(np.real(neff[k])))
    return out


def reference(a):
    from beef import Tidy3DFDTDSolver
    g = _geometry()
    rows = []
    for phi in a.angles:
        row = {"phi": phi}
        for res in a.res:
            row[f"raw_res{res:g}"] = raw_modes(phi, res)
        r1, r2 = sorted(a.res)[-2:]
        # second order in the cell size (faces on cell edges; measured at phi = 0, res 40 / 60 /
        # 80): n(0) = (r2^2 n2 - r1^2 n1) / (r2^2 - r1^2)
        row["raw_extrapolated"] = {p: (r2 ** 2 * row[f"raw_res{r2:g}"][p] - r1 ** 2 * row[f"raw_res{r1:g}"][p])
                                   / (r2 ** 2 - r1 ** 2) for p in ("TE", "TM")}
        for res in a.td_res:
            s = Tidy3DFDTDSolver(res=res, sim_width=4.0, sim_height=3.0, material_stack=_stack(phi),
                                 mode_subpixel=True)
            with s._local_subpixel():
                data = s._mode_solver(g, np.array([WL]), -0.5, 0.5, 4, None, None, {}).solve()
            n = np.asarray(data.n_eff.values, float).ravel()
            te = np.asarray(data.pol_fraction["te"].values, float).ravel()
            out = {}
            for k in np.argsort(-n):
                out.setdefault("TE" if te[k] > 0.5 else "TM", float(n[k]))
            row[f"tidy3d_modesolver_res{res:g}"] = out
        rows.append(row)
        print(json.dumps(row), flush=True)
        (a.out / "tensor_reference.json").write_text(json.dumps(rows, indent=1) + "\n")


def fdtd(a):
    g = _geometry()
    rows, master = [], True
    if a.kind == "meep":
        import meep as mp
        mp.verbosity(0)
        master = mp.am_master()
    for res in a.res:
        for phi in a.angles:
            st = _stack(phi)
            for pol in ("TE", "TM"):
                cfg = dict(res=res, sim_width=4.0, sim_height=3.0, dpml=0.6, dispersive=False, material_stack=st)
                extra = {}
                if a.kind == "meep":
                    from beef import FDTDSolver
                    s = FDTDSolver(three_d=True, source_margin=0.0, monitor_margin=0.25, decay_tol=a.decay_tol,
                                   eig_parity=mp.EVEN_Z if pol == "TE" else mp.ODD_Z, **cfg)
                elif a.kind == "fdtdx":
                    from beef import FDTDXSolver
                    s = FDTDXSolver(backend=a.backend, dtype="float32", source_margin=0.2, monitor_margin=0.25,
                                    filter_pol=pol.lower(), **cfg)
                    extra["fdtdx_mode"] = float(np.real(s.mode_neff(g, 0.0, WL)[0]))
                else:
                    from beef import LumericalFDTDSolver
                    s = LumericalFDTDSolver(threads=a.threads, source_margin=0.2, monitor_margin=0.25,
                                            mode_polarization=pol.lower(), **cfg)
                t = s.solve_section_multi_length(g, [WL], 0.0, [L0, L0 + DL], 1, monitor_center=0.0,
                                                 monitor_size=3.0)[:, 0, 0, 0]
                row = dict(res=res, phi=phi, pol=pol, full_tensor=st.has_full_tensor(),
                           **{f"{a.kind}_fdtd": _phase_neff(t), f"{a.kind}_power": (np.abs(t) ** 2).tolist()},
                           **extra)
                rows.append(row)
                if master:
                    print(json.dumps(row), flush=True)
                    (a.out / f"tensor_{a.kind}.json").write_text(json.dumps(rows, indent=1) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("kind", choices=["reference", "meep", "fdtdx", "lumerical"])
    p.add_argument("--res", type=float, nargs="+", default=[40.0])
    p.add_argument("--td-res", type=float, nargs="+", default=[40.0],
                   help="reference: Tidy3DFDTDSolver ModeSolver resolutions")
    p.add_argument("--angles", type=float, nargs="+", default=ANGLES)
    p.add_argument("--out", type=Path, default=Path("tensor_check"))
    p.add_argument("--backend", default="gpu", help="FDTDX backend")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--decay-tol", type=float, default=1e-9, help="MEEP DFT decay tolerance")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    reference(a) if a.kind == "reference" else fdtd(a)


if __name__ == "__main__":
    main()
