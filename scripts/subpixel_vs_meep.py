"""Subpixel smoothing: FDTDX vs MEEP, on off-grid and tilted walls.

One run = one solver x one smoothing mode x one case x one resolution, written to
<out>/<case>_<solver>-<smooth>_res<res>.npz. --compare reads every npz in <out>.

    # MEEP (jmh env, MPI): smoothing on (MEEP's default) and off
    srun --mpi=pmi2 python scripts/subpixel_vs_meep.py --solver meep --smooth on  --case taper12 --res 40 --out OUT
    srun --mpi=pmi2 python scripts/subpixel_vs_meep.py --solver meep --smooth off --case taper12 --res 40 --out OUT
    # FDTDX (fdtdx env, GPU): staircase and diagonal smoothing tensor; several
    # cases/resolutions per call. ("full", FDTDX's 3x3 tensor, needs tidy3d-extras.)
    python scripts/subpixel_vs_meep.py --solver fdtdx --smooth off,diag --case all --res 25,30,40,50,100,200 --out OUT
    python scripts/subpixel_vs_meep.py --compare --out OUT

Cases (SOI_220 core 0.22 um, cladding oxide, frozen index, TE0 in, 1.53/1.55/1.57 um):
- strip1p5, strip3p5: straight 0.46 um strip, 1.5 and 3.5 um long. Off-grid in y at most
  resolutions (edges at +-0.23 um) and in z wherever 0.22*res is fractional. --compare
  turns the two lengths into beta = (phase(3.5) - phase(1.5)) / 2 um and neff.
- taper12: linear taper 0.46 -> 2.0 um over 3.5 um, walls at 12.4 deg to x.
- taper30: linear taper 0.46 -> 2.2 um over 1.5 um, walls at 30.1 deg to x.
  For the tapers: |S|^2 into output modes 1-4 and the phase of mode 1.

Every length L has L/2 + 0.25 a whole number of um, so at any integer resolution the
normalization and output planes (monitor_margin 0.25 um from the PML) are grid lines in
FDTDX too: absolute phases are comparable between the solvers. As in fdtdx_vs_meep.py,
MEEP uses source_margin 0 and FDTDX 0.25 (TFSF source one cell upstream of the same
normalization plane).

The reference is FDTDX at the highest resolution run (res 200 is grid-aligned for the
strip: 46 x 44 cells); --compare reports every run's deviation from the same case's
highest-resolution FDTDX full-tensor run (or the highest-resolution FDTDX run if no
full-tensor run exists) and plots it against resolution.
"""
import argparse
import glob
import json
import os
import time

import numpy as np

WL = np.array([1.53, 1.55, 1.57])
CASES = {
    # name: (kind, kwargs, sim_width, n_out_modes)
    "strip1p5": ("strip", dict(length=1.5), 2.4, 1),
    "strip3p5": ("strip", dict(length=3.5), 2.4, 1),
    "taper12": ("taper", dict(length=3.5, width_start=0.46, width_end=2.0), 3.6, 4),
    "taper30": ("taper", dict(length=1.5, width_start=0.46, width_end=2.2), 3.6, 4),
}
NEFF_GUESS = 2.38          # 0.46 x 0.22 um Si strip in oxide at 1.55 um (branch pick only)


def geometry(case):
    from beef import SOI_220, Taper
    from beef.geometry.uniform import UniformCrossSection
    kind, kw, _, _ = CASES[case]
    if kind == "strip":
        return UniformCrossSection([(0.0, 0.46)], length=kw["length"], waveguide_height=SOI_220.wg_height)
    return Taper(waveguide_height=SOI_220.wg_height, **kw)


def run_one(args, case, res, smooth):
    from beef import SOI_220
    _, _, sim_width, n_out = CASES[case]
    geo = geometry(case)
    common = dict(sim_width=sim_width, sim_height=1.6, dpml=0.5, monitor_margin=0.25,
                  num_input_modes=1, num_output_modes=n_out, output_monitor_centers=[0.0],
                  material_stack=SOI_220)
    meta = dict(case=case, solver=args.solver, smooth=smooth, res=res, wavelengths=WL.tolist(),
                sim_width=sim_width, sim_height=1.6, n_out_modes=n_out)
    if args.solver == "meep":
        from beef import FDTDSolver
        solver = FDTDSolver(res=res, three_d=True, dispersive=False, source_margin=0.0,
                            decay_tol=args.decay_tol, eps_averaging=(smooth == "on"), **common)
        meta.update(decay_tol=args.decay_tol, eps_averaging=(smooth == "on"))
    elif args.solver == "tidy3d":
        # Flexcompute cloud (the user's own tidy3d account): subpixel averaging on / off
        from beef import Tidy3DFDTDSolver
        solver = Tidy3DFDTDSolver(res=res, three_d=True, dispersive=False, source_margin=0.25,
                                  subpixel=(smooth == "on"), max_credits_per_run=args.max_credits, **common)
        meta.update(subpixel=(smooth == "on"))
    else:
        import jax
        from beef import FDTDXSolver
        solver = FDTDXSolver(res=res, three_d=True, dispersive=False, source_margin=0.25,
                             backend=args.backend, dtype=args.dtype,
                             subpixel_smoothing=(smooth != "off"),
                             subpixel_full_tensor=(smooth == "full"), **common)
        meta.update(jax_devices=[str(d) for d in jax.devices()], dtype=args.dtype,
                    grid=list(solver.build_grid(geo.total_length).shape),
                    grid_alignment=solver.grid_alignment(geo))
    t0 = time.time()
    smat = solver.solve(geo, WL, input_mode=1)
    meta["wall_s"] = time.time() - t0
    S = np.stack([smat.coeff("out_0", in_mode=1, out_mode=m) for m in range(1, n_out + 1)])
    if args.solver == "tidy3d":
        meta.update(tasks=solver.tasks, billed_credits=sum(t["billed_credits"] or 0.0 for t in solver.tasks))
    rank0 = True
    if args.solver == "meep":
        import meep as mp
        rank0 = mp.am_master()
    if rank0:
        os.makedirs(args.out, exist_ok=True)
        path = os.path.join(args.out, f"{case}_{args.solver}-{smooth}_res{res:g}.npz")
        np.savez(path, S=S, wavelengths=WL, meta=json.dumps(meta))
        print(f"saved {path}  wall {meta['wall_s']:.0f}s  |S|^2(mid) {np.round(np.abs(S[:, 1]) ** 2, 4)}",
              flush=True)


def _load(out):
    runs = {}
    for f in sorted(glob.glob(os.path.join(out, "*.npz"))):
        d = np.load(f)
        m = json.loads(str(d["meta"]))
        runs[(m["case"], f"{m['solver']}-{m['smooth']}", float(m["res"]))] = dict(S=d["S"], meta=m)
    return runs


def _beta(S_short, S_long, wl):
    """beta (rad/um) from the phase gained over the 2 um length difference, on the branch
    nearest the neff guess."""
    dphi = np.angle(S_long[0] / S_short[0])
    guess = 2 * np.pi * NEFF_GUESS / wl * 2.0
    k = np.round((guess - dphi) / (2 * np.pi))
    return (dphi + 2 * np.pi * k) / 2.0


def compare(out, plot=True):
    runs = _load(out)
    configs = sorted({c for (_, c, _) in runs})
    summary = {}
    # observables per (case-group, config, res)
    obs = {}
    for (case, cfg, res), r in runs.items():
        if case == "strip3p5" and ("strip1p5", cfg, res) in runs:
            beta = _beta(runs[("strip1p5", cfg, res)]["S"], r["S"], WL)
            obs[("strip", cfg, res)] = dict(neff=beta * WL / (2 * np.pi))
        elif case.startswith("taper"):
            S = r["S"]
            obs[(case, cfg, res)] = dict(T1=np.abs(S[0]) ** 2, T_modes=np.abs(S) ** 2, phase1=np.angle(S[0]))
    for group in sorted({g for (g, _, _) in obs}):
        fd = [(c, res) for (g, c, res) in obs if g == group and c.startswith("fdtdx")]
        if not fd:
            continue
        if not any(g == group for (g, _, _) in obs):
            continue
        top = max(res for _, res in fd)
        ref_cfg = "fdtdx-full" if (group, "fdtdx-full", top) in obs else sorted(c for c, r_ in fd if r_ == top)[0]
        ref = obs[(group, ref_cfg, top)]
        rows = {}
        for (g, cfg, res), o in sorted(obs.items()):
            if g != group:
                continue
            row = {}
            for k, v in o.items():
                if k == "phase1":
                    row["dphase1_rad"] = np.angle(np.exp(1j * (v - ref[k]))).tolist()
                else:
                    row[f"d{k}"] = (np.asarray(v) - np.asarray(ref[k])).tolist()
                    row[k] = np.asarray(v).tolist()
            m = runs[next(key for key in runs if key[1] == cfg and key[2] == res
                          and (key[0] == g or (g == "strip" and key[0].startswith("strip"))))]["meta"]
            row["wall_s"] = m.get("wall_s")
            rows[f"{cfg}@res{res:g}"] = row
        summary[group] = dict(reference=f"{ref_cfg}@res{top:g}", runs=rows)
    path = os.path.join(out, "subpixel_comparison.json")
    with open(path, "w") as f:
        json.dump(summary, f, indent=1)
    print(f"wrote {path}")
    for group, s in summary.items():
        print(f"\n{group}: reference {s['reference']}")
        key = "dneff" if group == "strip" else "dT1"
        for name, row in s["runs"].items():
            extra = "" if group == "strip" else f"  dphase1 {np.round(row['dphase1_rad'][1], 4)}"
            print(f"  {name:28s} {key}(1.55) {row[key][1]:+.5f}{extra}")
    if plot and summary:
        _plot(summary, out)
    return summary


def _plot(summary, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    styles = {"fdtdx-off": ("#999999", "s", "FDTDX staircase"), "fdtdx-diag": ("#d55e00", "o", "FDTDX smoothed, diagonal"),
              "fdtdx-full": ("#cc79a7", "D", "FDTDX smoothed, full tensor"),
              "meep-on": ("#0072b2", "^", "MEEP smoothed"), "meep-off": ("#56b4e9", "v", "MEEP no smoothing")}
    groups = list(summary)
    panels = [(g, "dneff" if g == "strip" else "dT1") for g in groups] + \
             [(g, "dphase1_rad") for g in groups if g != "strip"]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.2 * len(panels), 3.4), squeeze=False)
    for ax, (g, key) in zip(axes[0], panels):
        by_cfg = {}
        for name, row in summary[g]["runs"].items():
            cfg, res = name.split("@res")
            by_cfg.setdefault(cfg, []).append((float(res), abs(row[key][1])))
        for cfg, pts in sorted(by_cfg.items()):
            pts = [p for p in sorted(pts) if p[1] > 0]
            if not pts:
                continue
            col, mk, lab = styles.get(cfg, ("k", "x", cfg))
            ax.loglog(*zip(*pts), marker=mk, color=col, label=lab)
        ax.set_xlabel("resolution (cells/um)")
        ax.set_ylabel({"dneff": "|neff - ref|", "dT1": "|T(TE0) - ref|", "dphase1_rad": "|phase(TE0) - ref| (rad)"}[key])
        ax.set_title(f"{g}  (ref {summary[g]['reference']})", fontsize=8)
        ax.grid(True, which="both", alpha=0.3)
    axes[0][0].legend(fontsize=7)
    fig.tight_layout()
    path = os.path.join(out, "subpixel_convergence.png")
    fig.savefig(path, dpi=150)
    print(f"wrote {path}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--solver", choices=["meep", "fdtdx", "tidy3d"])
    p.add_argument("--max-credits", type=float, default=0.5, help="tidy3d: largest estimated FlexCredits of one run")
    p.add_argument("--smooth", default="on",
                   help="comma list; meep / tidy3d: on|off, fdtdx: off|diag|full")
    p.add_argument("--case", default="all", help=f"comma list of {sorted(CASES)} or 'all'")
    p.add_argument("--res", help="comma list of integer resolutions")
    p.add_argument("--out", required=True)
    p.add_argument("--compare", action="store_true")
    p.add_argument("--no-plot", action="store_true")
    p.add_argument("--decay-tol", type=float, default=1e-9, help="MEEP DFT decay tolerance")
    p.add_argument("--backend", default="gpu")
    p.add_argument("--dtype", default="float32", choices=["float32", "float64"])
    p.add_argument("--skip-existing", action="store_true")
    args = p.parse_args()
    if args.compare:
        compare(args.out, plot=not args.no_plot)
        return
    cases = sorted(CASES) if args.case == "all" else args.case.split(",")
    smooths = args.smooth.split(",")
    allowed = {"meep": {"on", "off"}, "tidy3d": {"on", "off"}, "fdtdx": {"off", "diag", "full"}}[args.solver]
    if not set(smooths) <= allowed:  # noqa: E501
        p.error(f"--smooth for {args.solver} must be from {sorted(allowed)}")
    for res in [float(r) for r in args.res.split(",")]:
        if res != int(res):
            p.error("integer resolutions only (keeps every plane on the FDTDX grid)")
        for case in cases:
            for smooth in smooths:
                path = os.path.join(args.out, f"{case}_{args.solver}-{smooth}_res{res:g}.npz")
                if args.skip_existing and os.path.exists(path):
                    print(f"skip {path}", flush=True)
                    continue
                run_one(args, case, res, smooth)


if __name__ == "__main__":
    main()
