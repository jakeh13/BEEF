"""
Example: the same 1x2 MMI hybrid with any FDTD solver — MEEP, FDTDX or Lumerical.

    [FDTD input section] -> [EME body] -> [FDTD output section]

`make_fdtd_solver(kind, ...)` builds the FDTD sections from one set of shared settings,
so the only thing that changes between runs is the solver name. Each run writes
<out>/<solver>/result.npz; `--compare` overlays every solver found under <out>.

Run (one solver per call; each needs its own environment):
    python mmi_1x2_hybrid_solvers.py --solver meep        # mpirun -np N ... for 3-D
    python mmi_1x2_hybrid_solvers.py --solver fdtdx --option backend=gpu
    python mmi_1x2_hybrid_solvers.py --solver lumerical --option backend=gpu
    python mmi_1x2_hybrid_solvers.py --compare

Lumerical: the install is found in the standard Ansys locations or $LUMERICAL_DIR, and the
license comes from the machine's own setup (ANSYSLMD_LICENSE_FILE, or the Ansys client's
ansyslmd.ini). Nothing license-related is stored by BEEF. See docs/lumerical.md.

`calibration_target="fdtd"` (propagating the EME body on the FDTD's own beta) needs the FDTD
solver's `section_mode_beta`; all three solvers have it.
"""

import argparse
import os

import numpy as np

from beef import MMI, SOI_160, EMESolver, HybridSolver, make_fdtd_solver

_HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.abspath(os.path.join(_HERE, "..", "..", "..", "..", "example_output",
                                           "solver_comparison", "mmi_1x2_hybrid"))
N_MODES = 8


def _value(s):
    for conv in (int, float):
        try:
            return conv(s)
        except ValueError:
            pass
    return {"true": True, "false": False, "none": None}.get(s.lower(), s)


def run(args):
    mmi = MMI(n_inputs=1, n_outputs=2, mm_length=4.5, mm_width=2.0, waveguide_width=0.35,
              taper_length=1.0, taper_width=0.8, waveguide_offset=1.0, waveguide_height=0.16)
    options = dict(kv.split("=", 1) for kv in args.option)
    options = {k: _value(v) for k, v in options.items()}
    common = dict(res=args.res, sim_width=5.0, sim_height=1.5, dpml=0.5, source_margin=0.25,
                  monitor_margin=0.25, three_d=True, material_stack=SOI_160)
    f_in = make_fdtd_solver(args.solver, **common, options=options)
    f_out = make_fdtd_solver(args.solver, **common, half_domain_aperture=True, options=options)
    body = EMESolver(num_modes=[N_MODES], num_cells=[1], lengths=[1.0], oxide_width=5.0,
                     oxide_height=1.5, res=args.res, material_stack=SOI_160, mode_solver="meep")
    hb, ht, stub = mmi.mm_length / 2, mmi.total_length / 2, 0.25
    calibration_target = "fdtd" if hasattr(f_in, "section_mode_beta") else "none"
    hybrid = HybridSolver(solvers=[f_in, body, f_out], boundaries=[-ht, -hb + stub, hb - stub, ht],
                          interface_modes=[N_MODES, N_MODES], calibration_target=calibration_target)
    wl = np.linspace(1.26, 1.36, args.n_wl)
    cache, T = {}, {}
    for port, idx in (("out_top", 1), ("out_bot", 0)):
        sm = hybrid.solve(mmi, wl, port=port, cache=cache, save_dir=args.save_dir,
                          geometry_kwargs={2: {"output_idx": idx}})
        T[port] = sm.transmission(port=port)
    out = os.path.join(args.out, args.solver)
    os.makedirs(out, exist_ok=True)
    np.savez(os.path.join(out, "result.npz"), wavelengths=wl, T_top=T["out_top"], T_bot=T["out_bot"],
             res=args.res, calibrated=calibrate)
    c = len(wl) // 2
    print(f"{args.solver}: T_top {T['out_top'][c]:.4f}  T_bot {T['out_bot'][c]:.4f}  total "
          f"{T['out_top'][c] + T['out_bot'][c]:.4f} at {wl[c]:.3f} um (calibrated body: {calibrate})")


def compare(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    found = []
    for kind, color in (("meep", "#0072B2"), ("fdtdx", "#009E73"), ("lumerical", "#D55E00")):
        p = os.path.join(args.out, kind, "result.npz")
        if not os.path.exists(p):
            continue
        z = np.load(p)
        found.append(kind)
        wl = z["wavelengths"]
        ax[0].plot(wl, z["T_top"], color=color, label=f"{kind} top")
        ax[0].plot(wl, z["T_bot"], color=color, ls="--", label=f"{kind} bottom")
        ax[1].plot(wl, 10 * np.log10(np.clip(z["T_top"] + z["T_bot"], 1e-20, None)), color=color, label=kind)
    if not found:
        raise SystemExit(f"no results under {args.out}")
    ax[0].set(xlabel="Wavelength (um)", ylabel="Transmission", title="Per-port transmission")
    ax[1].set(xlabel="Wavelength (um)", ylabel="Total IL (dB)", title="Total insertion loss")
    for a in ax:
        a.grid(True)
        a.legend(fontsize=8)
    fig.suptitle("1x2 MMI hybrid: FDTD sections by solver")
    fig.tight_layout()
    path = os.path.join(args.out, "compare.png")
    fig.savefig(path, dpi=200)
    print(f"compared {', '.join(found)} -> {path}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--solver", choices=["meep", "fdtdx", "lumerical", "tidy3d"],
                   help="tidy3d runs on the Flexcompute cloud and spends credits")
    p.add_argument("--option", action="append", default=[], metavar="KEY=VALUE",
                   help="solver-specific setting, repeatable (e.g. backend=gpu, mesh=auto)")
    p.add_argument("--res", type=float, default=30.0)
    p.add_argument("--n-wl", type=int, default=11)
    p.add_argument("--out", default=DEFAULT_OUT)
    p.add_argument("--save-dir", default=None, help="BEEF result cache folder")
    p.add_argument("--compare", action="store_true")
    a = p.parse_args()
    if a.compare:
        compare(a)
    elif a.solver:
        run(a)
    else:
        p.error("give --solver or --compare")
