"""FDTDX vs MEEP full-device solve() on the same device (plan validation step 4).

One run = one solver x one device x one resolution, written to
<out>/<device>_<solver>_res<res>.npz. Run both solvers at the same --res, then
compare with --compare. Each pair should run as its own job: MEEP on CPU with
MPI, FDTDX on a GPU.

    # MEEP (jmh env, MPI)
    srun --mpi=pmi2 python scripts/fdtdx_vs_meep.py --solver meep  --device mmi_1x2 --res 50 --out OUT
    # FDTDX (fdtdx env, GPU node)
    python scripts/fdtdx_vs_meep.py --solver fdtdx --device mmi_1x2 --res 50 --out OUT
    # compare every (device, res) present in OUT; writes comparison.json and
    # <device>_convergence.png (T per port, total T, inter-port phase vs res)
    python scripts/fdtdx_vs_meep.py --compare --out OUT

Lumerical (licensed; BEEF_LUMERICAL_LICENSE / LUMERICAL_DIR from the environment):

    python scripts/fdtdx_vs_meep.py --solver lumerical --device mmi_2x2 --res 20 --out OUT \
        [--lum-backend gpu] [--lum-mesh auto] [--dispersive] [--y-symmetry] [--reflection]

Variant flags become part of the solver label in the file name and the comparison
(lumerical-gpu, lumerical-automesh, meep-disp, lumerical-ysym, ...); --compare reports every
solver against the MEEP run with the same --dispersive setting. --reflection runs
solve_reflection (device tag <device>_refl, S = the reflected amplitude of the input mode).
scripts/lumerical_release_check.sh runs the licensed release set (BEEF issue #32).

Devices: mmi_1x2, mmi_2x2 (examples' C-band 2x2, 28 um body), dc, and the hybrid chain
mmi_2x2_hybrid ([FDTD taper | EME body | FDTD taper], as the golden test): its FDTD sections
come from --solver, around an EME body that is identical for both solvers
(--eme-mode-solver, --eme-res). Hybrid npz files also hold each section's transfer matrix, and
--compare reports per-section differences.

To make the two runs comparable:
- The devices and settings come from examples/mmi_1x2/python/mmi_1x2_fdtd.py
  and examples/directional_coupler/python/directional_coupler_fdtd.py.
- monitor_margin = 0.25 um for both, so both normalize on the same plane and
  get the same stub length waveguide_length = 0.5 um. source_margin is 0.0 for
  MEEP (the examples' value; its source must not share the monitor's plane)
  and 0.25 for FDTDX, whose TFSF source cannot sit on the PML and is placed
  one cell upstream of the normalization plane anyway.
- The material index is frozen at the band centre on both sides
  (FDTDSolver(dispersive=False)); FDTDXSolver has no dispersion yet.
- MEEP keeps its subpixel averaging (its normal mode). FDTDX staircases, and
  the npz records FDTDXSolver.grid_alignment() so off-grid faces are visible
  when reading the results.

Absolute phases depend on each solver's exact monitor planes (FDTDX snaps them
to its grid), so --compare reports |S|^2 and the phase DIFFERENCE between the
two output ports, which does not depend on the reference planes.
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np

WL = {
    "mmi_1x2": np.linspace(1.26, 1.36, 11),
    "mmi_2x2": np.linspace(1.530, 1.565, 11),
    "dc": np.linspace(1.50, 1.60, 11),
}


def device(name):
    from beef import MMI, DirectionalCoupler, SOI_160, SOI_220
    if name == "mmi_1x2":
        geo = MMI(n_inputs=1, n_outputs=2, mm_length=4.5, mm_width=2.0, waveguide_width=0.35,
                  taper_length=1.0, taper_width=0.8, waveguide_offset=1.0, waveguide_height=0.16)
        common = dict(sim_width=5.0, sim_height=1.5, dpml=0.5, source_margin=0.25,
                      monitor_margin=0.25, num_input_modes=1, num_output_modes=1,
                      output_monitor_centers=[1.25, -1.25], output_monitor_widths=[2.5, 2.5],
                      material_stack=SOI_160)
        return geo, common, dict(port="top")
    if name == "mmi_2x2":
        # examples/mmi_2x2/python/mmi_2x2_fdtd.py; out_0 = top half (bar), out_1 = bottom (cross)
        geo = MMI(n_inputs=2, n_outputs=2, mm_length=28.0, mm_width=2.8, waveguide_width=0.45,
                  taper_length=4.0, taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22,
                  use_neighbor_aperture=True)
        common = dict(sim_width=5.0, sim_height=1.5, dpml=0.5, source_margin=0.25,
                      monitor_margin=0.25, num_input_modes=1, num_output_modes=1,
                      output_monitor_centers=[1.25, -1.25], output_monitor_widths=[2.5, 2.5],
                      material_stack=SOI_220)
        return geo, common, dict(port="top")
    if name == "dc":
        cl = float(os.environ.get("DC_COUPLING_LENGTH", 15.1))
        geo = DirectionalCoupler(waveguide_width=0.45, gap=0.25, coupling_length=cl, bend_length=9.0,
                                 waveguide_offset=3.0, bend_type="euler", waveguide_height=0.22)
        common = dict(sim_width=6.0, sim_height=1.5, dpml=0.5, source_margin=0.25,
                      monitor_margin=0.25, num_input_modes=1, num_output_modes=1,
                      output_monitor_centers=[-1.5, 1.5], output_monitor_widths=[3.0, 3.0],
                      material_stack=SOI_220)
        return geo, common, dict(port="bot")
    raise ValueError(f"unknown device {name!r}")


def solver_label(args):
    """The solver name plus its variant flags (file names and --compare keys)."""
    tags = []
    if args.solver == "lumerical":
        tags += ["gpu"] if args.lum_backend == "gpu" else []
        tags += ["automesh"] if args.lum_mesh == "auto" else []
        tags += ["ysym"] if args.y_symmetry else []
    if getattr(args, "dispersive", False):
        tags.append("disp")
    return "-".join([args.solver] + tags)


def _lumerical(args, **common):
    from beef import LumericalFDTDSolver
    return LumericalFDTDSolver(res=args.res, three_d=True, dispersive=args.dispersive,
                               backend=args.lum_backend, mesh=args.lum_mesh, conformal=True,
                               threads=args.threads,
                               y_symmetry="anti-symmetric" if args.y_symmetry else None,
                               license=os.environ.get("BEEF_LUMERICAL_LICENSE"), **common)


def run(args):
    geo, common, call = device(args.device)
    wl = WL[args.device]
    label = solver_label(args)
    tag = args.device + ("_refl" if args.reflection else "")
    meta = dict(device=tag, solver=label, res=args.res, wavelengths=wl.tolist(),
                total_length=geo.total_length, **{k: v for k, v in common.items() if k != "material_stack"},
                stack_wg_height=common["material_stack"].wg_height)
    if args.solver == "meep":
        from beef import FDTDSolver
        # MEEP's solve() puts its input normalization monitor at monitor_margin and
        # the source at source_margin from the PML. They must not coincide: with
        # both at 0.25 the monitor sits ON the source plane and the normalization
        # is wrong (mmi_2x2 res 20 gave total T = 2.61, PACE job 15818475). Use the
        # examples' source_margin = 0.0. The normalization plane (0.25 um) and the
        # stub (waveguide_length = 0.5 um) stay identical to the FDTDX run's.
        common = dict(common, source_margin=0.0)
        solver = FDTDSolver(res=args.res, three_d=True, dispersive=args.dispersive,
                            decay_tol=args.decay_tol, **common)
        meta["decay_tol"] = args.decay_tol
        meta["source_margin"] = 0.0
    elif args.solver == "lumerical":
        solver = _lumerical(args, **common)
        meta.update(lum_backend=args.lum_backend, lum_mesh=args.lum_mesh, y_symmetry=args.y_symmetry,
                     dispersive=args.dispersive)
    elif args.solver == "tidy3d":
        # Flexcompute cloud, the user's own tidy3d account; subpixel averaging on (as MEEP's eps
        # averaging, FDTDX's smoothing, Lumerical's conformal mesh)
        from beef import Tidy3DFDTDSolver
        solver = Tidy3DFDTDSolver(res=args.res, three_d=True, dispersive=False, subpixel=True,
                                  run_time_factor=args.run_time_factor,
                                  max_credits_per_run=args.max_credits,
                                  source_num_freqs=args.source_num_freqs, **common)
        sim = solver.build_solve(geo, wl, input_mode=1, **call)
        meta.update(grid=[int(n) for n in sim.grid.num_cells], time_steps=int(sim.num_time_steps),
                    run_time_factor=args.run_time_factor, subpixel=True,
                    source_num_freqs=args.source_num_freqs)
    else:
        import jax
        from beef import FDTDXSolver
        solver = FDTDXSolver(res=args.res, three_d=True, dispersive=False, backend=args.backend,
                             dtype=args.dtype, run_time_factor=args.run_time_factor, **common)
        meta.update(jax_devices=[str(d) for d in jax.devices()], jax_x64=bool(jax.config.jax_enable_x64),
                    grid_alignment=solver.grid_alignment(geo),
                    grid=list(solver.build_grid(geo.total_length).shape),
                    run_time_factor=args.run_time_factor, dtype=args.dtype)
    t0 = time.time()
    if args.reflection:
        # the input (and the MMI's output) waveguides run through the PML: no cut-end facet
        refl = solver.solve_reflection(geo, wl, input_mode=1, extend_input_waveguide=True, **call)
    else:
        smat = solver.solve(geo, wl, input_mode=1, **call)
    meta["wall_s"] = time.time() - t0
    if args.solver == "fdtdx":
        try:        # peak device memory as JAX's allocator saw it (None on CPU backends)
            import jax
            stats = jax.devices()[0].memory_stats() or {}
            meta["peak_device_bytes"] = stats.get("peak_bytes_in_use")
        except Exception:
            meta["peak_device_bytes"] = None
    if args.solver == "tidy3d":
        import tidy3d
        meta.update(tidy3d_version=tidy3d.__version__, tasks=solver.tasks,
                    billed_credits=sum(t["billed_credits"] or 0.0 for t in solver.tasks),
                    estimated_credits=sum(t["estimated_credits"] or 0.0 for t in solver.tasks))
    if args.reflection:
        S = np.atleast_2d(_reflection_coeff(refl, call["port"]))
    else:
        n_out = len(common["output_monitor_centers"])
        S = np.stack([smat.coeff(f"out_{i}", in_mode=1, out_mode=1) for i in range(n_out)])
    rank0 = True
    if args.solver == "meep":
        import meep as mp
        rank0 = mp.am_master()
    if rank0:
        os.makedirs(args.out, exist_ok=True)
        path = os.path.join(args.out, f"{tag}_{label}_res{args.res:g}.npz")
        np.savez(path, S=S, wavelengths=wl, meta=json.dumps(meta))
        T = np.abs(S) ** 2
        mid = len(wl) // 2
        print(f"saved {path}  wall {meta['wall_s']:.0f}s")
        print("T(mid wl) per port:", np.round(T[:, mid], 4), " total:", round(float(T[:, mid].sum()), 4))


def _reflection_coeff(refl, port):
    """Reflected amplitude of the input mode from a solve_reflection result (S-matrix-like or array)."""
    if hasattr(refl, "coeff"):
        return np.asarray(refl.coeff("in", in_mode=1, out_mode=1))   # both solvers store r under "in"
    if hasattr(refl, "total_power"):
        return np.sqrt(np.asarray(refl.total_power(), float)).ravel()
    return np.asarray(refl).ravel()


HYBRID = {
    # device -> (base device for geometry/wavelengths, EME body modes, section kwargs per port)
    # Mirrors tests/test_golden_examples.py::run_mmi_2x2_hybrid: [FDTD in-taper | EME body | FDTD
    # out-taper], input 1 (top), bar = output 1 (top), cross = output 0. Port order in S matches
    # the full-device runs: S[0] = bar, S[1] = cross.
    "mmi_2x2_hybrid": ("mmi_2x2", 6, [("bar", [{"input_idx": 1}, {}, {"output_idx": 1}]),
                                      ("cross", [{"input_idx": 1}, {}, {"output_idx": 0}])]),
}


def _section_solver(args, common):
    """FDTD section solver of the requested engine, with matched settings."""
    sec = dict(sim_width=common["sim_width"], sim_height=common["sim_height"], dpml=common["dpml"],
               monitor_margin=common["monitor_margin"], material_stack=common["material_stack"],
               half_domain_aperture=True)
    if args.solver == "meep":
        from beef import FDTDSolver
        return FDTDSolver(res=args.res, three_d=True, dispersive=False, decay_tol=args.decay_tol,
                          source_margin=0.0, **sec)
    if args.solver == "lumerical":
        return _lumerical(args, source_margin=0.25, **sec)
    if args.solver == "tidy3d":
        from beef import Tidy3DFDTDSolver
        return Tidy3DFDTDSolver(res=args.res, three_d=True, dispersive=False, subpixel=True,
                                run_time_factor=args.run_time_factor, max_credits_per_run=args.max_credits,
                                source_margin=0.25, **sec)
    from beef import FDTDXSolver
    return FDTDXSolver(res=args.res, three_d=True, dispersive=False, backend=args.backend,
                       dtype=args.dtype, run_time_factor=args.run_time_factor, source_margin=0.25, **sec)


def run_hybrid(args):
    """Hybrid chain whose FDTD sections come from args.solver, around an EME body that is
    IDENTICAL between the MEEP and FDTDX runs (same meow mode solver, resolution, window),
    so any difference in S is the section solvers'. Saves S plus every section's transfer
    matrix (sections/<i>, keys in meta["section_keys"]) so a disagreement can be traced to
    the section that causes it."""
    from beef import EMESolver, HybridSolver
    base, n_modes, ports = HYBRID[args.device]
    geo, common, _ = device(base)
    wl = WL[base]
    tag = args.device + ("" if args.eme_mode_solver == "tidy3d" else f"_eme{args.eme_mode_solver}")
    inp, out = _section_solver(args, common), _section_solver(args, common)
    body = EMESolver(num_modes=[n_modes], num_cells=[1], lengths=[1.0],
                     oxide_width=common["sim_width"], oxide_height=common["sim_height"],
                     res=args.eme_res, material_stack=common["material_stack"],
                     mode_solver=args.eme_mode_solver, dispersive=False)
    half_body, half_total, body_stub = geo.mm_length / 2, geo.total_length / 2, 0.25
    boundaries = [-half_total, -half_body + body_stub, half_body - body_stub, half_total]
    hyb = HybridSolver(solvers=[inp, body, out], boundaries=boundaries,
                       interface_modes=[n_modes, n_modes], check_mode_correspondence=True,
                       mode_correspondence_action="warn")
    meta = dict(device=tag, solver=solver_label(args), res=args.res, wavelengths=wl.tolist(),
                boundaries=boundaries, n_modes=n_modes, eme_mode_solver=args.eme_mode_solver,
                eme_res=args.eme_res, ports=[p for p, _ in ports])
    cache = {}
    t0 = time.time()
    S = []
    for port, kw in ports:
        sm = hyb.solve(geo, wl, port=port, cache=cache, geometry_kwargs=kw)
        S.append(sm.coeff(port, in_mode=1, out_mode=1))
    meta["wall_s"] = time.time() - t0
    if args.solver == "tidy3d":
        import tidy3d
        tasks = inp.tasks + ([t for t in out.tasks if t not in inp.tasks] if out is not inp else [])
        meta.update(tidy3d_version=tidy3d.__version__, tasks=tasks,
                    billed_credits=sum(t["billed_credits"] or 0.0 for t in tasks),
                    estimated_credits=sum(t["estimated_credits"] or 0.0 for t in tasks))
    S = np.stack(S)
    # section matrices, in a solver-independent key: (x0, x1, n_in, n_out, kwargs)
    keys, mats = [], []
    for key, mat in sorted(cache.items(), key=lambda kv: (kv[0][1], str(kv[0][6]))):
        _, x0, x1, n_in, n_out, _calib, kw = key[:7]
        keys.append(f"{x0:.4f}|{x1:.4f}|{n_in}|{n_out}|{dict(kw)}")
        mats.append(np.asarray(mat))
    meta["section_keys"] = keys
    rank0 = True
    if args.solver == "meep":
        import meep as mp
        rank0 = mp.am_master()
    if rank0:
        os.makedirs(args.out, exist_ok=True)
        path = os.path.join(args.out, f"{tag}_{solver_label(args)}_res{args.res:g}.npz")
        np.savez(path, S=S, wavelengths=wl, meta=json.dumps(meta),
                 **{f"section_{i}": m for i, m in enumerate(mats)})
        T = np.abs(S) ** 2
        mid = len(wl) // 2
        print(f"saved {path}  wall {meta['wall_s']:.0f}s")
        print("T(mid wl) per port:", np.round(T[:, mid], 4), " total:", round(float(T[:, mid].sum()), 4))


def section_diffs(a_path, b_path):
    """{section key: max |T_a - T_b| over wavelengths and mode pairs} for two hybrid npz."""
    a, b = np.load(a_path), np.load(b_path)
    ka = json.loads(str(a["meta"]))["section_keys"]
    kb = json.loads(str(b["meta"]))["section_keys"]
    out = {}
    for i, k in enumerate(ka):
        if k in kb:
            Ta, Tb = a[f"section_{i}"], b[f"section_{kb.index(k)}"]
            out[k] = dict(max_abs_complex=float(np.abs(Ta - Tb).max()),
                          max_abs_magnitude=float(np.abs(np.abs(Ta) - np.abs(Tb)).max()))
    return out


def _load(out):
    """{(device, solver, res): (S [n_port, n_wl], wavelengths, meta)}"""
    runs = {}
    for f in glob.glob(os.path.join(out, "*_res*.npz")):
        d = np.load(f)
        m = json.loads(str(d["meta"]))
        runs[(m["device"], m["solver"], float(m["res"]))] = (d["S"], d["wavelengths"], m)
    return runs


def compare(out, plot=True):
    """Per device: every resolution and solver (label) side by side, and each solver's
    difference from the MEEP run with the same dispersion setting where both exist;
    convergence plot. Writes comparison.json and <device>_convergence.png into `out`."""
    runs = _load(out)
    report = {}
    for dev in sorted({k[0] for k in runs}):
        rows = []
        solvers = sorted({k[1] for k in runs if k[0] == dev})
        for res in sorted({k[2] for k in runs if k[0] == dev}):
            row = {"res": res}
            for solver in solvers:
                if (dev, solver, res) not in runs:
                    continue
                S, wl, m = runs[(dev, solver, res)]
                T = np.abs(S) ** 2
                mid = len(wl) // 2
                row[solver] = dict(
                    T_mid=np.round(T[:, mid], 5).tolist(),
                    total_mid=round(float(T[:, mid].sum()), 5),
                    port_phase_mid_rad=(round(float(np.angle(S[1, mid] * np.conj(S[0, mid]))), 4)
                                        if S.shape[0] > 1 else None),
                    wall_s=round(m["wall_s"]),
                    peak_device_GB=(round(m["peak_device_bytes"] / 1e9, 2)
                                    if m.get("peak_device_bytes") else None),
                    grid_alignment=m.get("grid_alignment"),
                    grid=m.get("grid"))
            for solver in solvers:
                ref = "meep-disp" if solver.endswith("-disp") else "meep"
                if solver == ref or (dev, solver, res) not in runs or (dev, ref, res) not in runs:
                    continue
                Sa, _, _ = runs[(dev, ref, res)]
                Sb, _, _ = runs[(dev, solver, res)]
                Ta, Tb = np.abs(Sa) ** 2, np.abs(Sb) ** 2
                diff = dict(max_dT=float(np.abs(Ta - Tb).max()),
                            max_dTtotal=float(np.abs(Ta.sum(0) - Tb.sum(0)).max()))
                if Sa.shape[0] > 1:
                    da = np.angle(Sa[1] * np.conj(Sa[0]))
                    db = np.angle(Sb[1] * np.conj(Sb[0]))
                    diff["max_dport_phase_rad"] = float(np.abs(np.angle(np.exp(1j * (da - db)))).max())
                fa = os.path.join(out, f"{dev}_{ref}_res{res:g}.npz")
                fb = os.path.join(out, f"{dev}_{solver}_res{res:g}.npz")
                if "section_0" in np.load(fa).files and "section_0" in np.load(fb).files:
                    diff["sections"] = section_diffs(fa, fb)
                row[f"{solver}_minus_{ref}"] = diff
            rows.append(row)
        report[dev] = rows
        if plot:
            _plot(dev, runs, out)
    print(json.dumps(report, indent=1))
    with open(os.path.join(out, "comparison.json"), "w") as fh:
        json.dump(report, fh, indent=1)


def _plot(dev, runs, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    marks = ("o-", "s--", "^-.", "v:", "d-", "x--")
    for solver, mk in zip(sorted({k[1] for k in runs if k[0] == dev}), marks):
        keys = sorted(k for k in runs if k[0] == dev and k[1] == solver)
        if not keys:
            continue
        res = [k[2] for k in keys]
        T = [np.abs(runs[k][0]) ** 2 for k in keys]
        mid = [t.shape[1] // 2 for t in T]
        for p in range(T[0].shape[0]):
            ax[0].plot(res, [t[p, i] for t, i in zip(T, mid)], mk, label=f"{solver} out_{p}")
        ax[1].plot(res, [t[:, i].sum() for t, i in zip(T, mid)], mk, label=solver)
        if runs[keys[0]][0].shape[0] > 1:
            ph = [np.angle(runs[k][0][1, i] * np.conj(runs[k][0][0, i])) for k, i in zip(keys, mid)]
            ax[2].plot(res, ph, mk, label=solver)
    for a, t in zip(ax, ("T per port (mid wl)", "total T (mid wl)", "arg(S1/S0) (mid wl, rad)")):
        a.set_xlabel("resolution (cells/um)")
        a.set_title(t)
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.suptitle(f"{dev}: solver resolution sweep")
    fig.tight_layout()
    path = os.path.join(out, f"{dev}_convergence.png")
    fig.savefig(path, dpi=120)
    print(f"saved {path}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--solver", choices=["meep", "fdtdx", "tidy3d", "lumerical"])
    p.add_argument("--lum-backend", default="cpu", choices=["cpu", "gpu"], help="Lumerical device type")
    p.add_argument("--lum-mesh", default="uniform", choices=["uniform", "auto"], help="Lumerical mesh")
    p.add_argument("--threads", type=int, default=None, help="Lumerical CPU threads")
    p.add_argument("--dispersive", action="store_true", help="MEEP / Lumerical: dispersive materials")
    p.add_argument("--y-symmetry", action="store_true",
                   help="Lumerical: anti-symmetric y = 0 boundary (y-symmetric devices, TE0)")
    p.add_argument("--reflection", action="store_true", help="solve_reflection instead of solve")
    p.add_argument("--device", choices=sorted(WL) + sorted(HYBRID))
    p.add_argument("--eme-mode-solver", default="tidy3d", choices=["tidy3d", "meep"],
                   help="hybrid devices: meow mode solver of the EME body (same for both runs)")
    p.add_argument("--eme-res", type=float, default=40.0, help="hybrid devices: EME body mesh resolution")
    p.add_argument("--no-plot", action="store_true", help="--compare without the convergence plot")
    p.add_argument("--res", type=float)
    p.add_argument("--out", required=True)
    p.add_argument("--compare", action="store_true")
    p.add_argument("--decay-tol", type=float, default=1e-9, help="MEEP DFT decay tolerance")
    p.add_argument("--backend", default="gpu", help="FDTDX backend (gpu falls back to cpu)")
    p.add_argument("--dtype", default="float32", choices=["float32", "float64"])
    p.add_argument("--max-credits", type=float, default=2.0,
                   help="tidy3d: largest estimated FlexCredit cost of one run that is started")
    p.add_argument("--source-num-freqs", type=int, default=1,
                   help="tidy3d: frequencies the source mode is solved at (1: centre only; >1 broadband)")
    p.add_argument("--run-time-factor", type=float, default=3.0,
                   help="FDTDX run time as a multiple of (pulse + one transit)")
    a = p.parse_args()
    if a.compare:
        compare(a.out, plot=not a.no_plot)
        sys.exit(0)
    if not (a.solver and a.device and a.res):
        p.error("--solver, --device and --res are required unless --compare")
    run_hybrid(a) if a.device in HYBRID else run(a)
