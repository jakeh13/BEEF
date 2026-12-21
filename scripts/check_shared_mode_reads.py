"""MPI check: shared monitor-plane mode reads reproduce cached 2x2 MMI FDTD sections.

Recomputes, with the current code (FDTDSolver shared_mode_reads=True), the 2x2 MMI
hybrid's input FDTD section and a subset of its multi-length body calibration, and
compares them with cache entries written by the per-read get_eigenmode_coefficients()
code (same config.json, so the same simulation):

    srun -n 48 python scripts/check_shared_mode_reads.py OLD_CACHE_DIR NEW_CACHE_DIR \
        [--bands 1,7,14]

Prints max|dT|, max|d|T|| and the stage timings / MPB solve counts. Same rank count and
node type as the old run keep the time stepping bit-identical, so any difference is the
read itself.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import pickle
import time

import numpy as np


def _old(cache, prefix):
    hits = sorted(glob.glob(os.path.join(cache, prefix + "*")))
    if len(hits) != 1:
        raise SystemExit(f"expected one {prefix}* in {cache}, got {hits}")
    with open(os.path.join(hits[0], "config.json")) as f:
        cfg = json.load(f)
    with open(os.path.join(hits[0], "result.pkl"), "rb") as f:
        res = pickle.load(f)
    return cfg, np.asarray(res)


def _new_config(cache, prefix):
    hits = sorted(glob.glob(os.path.join(cache, prefix + "*")))
    with open(os.path.join(hits[-1], "config.json")) as f:
        return json.load(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("old_cache")
    ap.add_argument("new_cache")
    ap.add_argument("--bands", default="1,7,14")
    ap.add_argument("--skip-section", action="store_true")
    a = ap.parse_args()

    import meep as mp
    from beef import FDTDSolver, SOI_220, timing
    from beef.geometry.mmi import MMI

    master = mp.am_master()
    mmi = MMI(n_inputs=2, n_outputs=2, mm_length=28.0, mm_width=2.8, waveguide_width=0.45,
              taper_length=4.0, taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22)
    solver = FDTDSolver(res=40, sim_width=5.0, sim_height=1.5, dpml=0.5, source_margin=0.0,
                        monitor_margin=0.25, three_d=True, material_stack=SOI_220,
                        decay_tol=1e-11, half_domain_aperture=True)
    out = {}

    if not a.skip_section:
        cfg, T_old = _old(a.old_cache, "FDTDSolver_solve_section_MMI_")
        ck = cfg["call_kwargs"]
        n0 = len(timing.records())
        t0 = time.time()
        T = np.asarray(solver.solve_section(
            mmi, np.array(ck["wavelengths"]), ck["x0"], ck["x1"], ck["n_modes_in"],
            ck["n_modes_out"], stub_left=ck["stub_left"], stub_right=ck["stub_right"],
            save_dir=a.new_cache, **ck["geometry_kwargs"]))
        wall = time.time() - t0
        rec = [r for r in timing.since(n0) if r["stage"] == "fdtd.solve_section"][-1]
        same_cfg = _new_config(a.new_cache, "FDTDSolver_solve_section_MMI_") == cfg
        d = np.abs(T - T_old)
        out["section"] = dict(
            wall_s=wall, same_config=same_cfg, mpb_solves=rec.get("counts", {}).get("mpb_solves"),
            max_abs_dT=float(np.nanmax(d)), max_abs_T=float(np.nanmax(np.abs(T_old))),
            max_d_absT=float(np.nanmax(np.abs(np.abs(T) - np.abs(T_old)))),
            timesteps=[r.get("timesteps") for r in rec.get("meep_runs", [])])

    cfg, T_old = _old(a.old_cache, "FDTDSolver_solve_section_multi_length_MMI_")
    ck = cfg["call_kwargs"]
    bands = [int(b) for b in a.bands.split(",")]
    n0 = len(timing.records())
    t0 = time.time()
    T = np.asarray(solver.solve_section_multi_length(
        mmi, np.array(ck["wavelengths"]), ck["mid"], ck["lengths"], ck["n_modes"],
        monitor_center=ck["monitor_center"], monitor_size=ck["monitor_size"],
        measure_diagonal_only=ck["measure_diagonal_only"], excite_bands=bands,
        save_dir=a.new_cache, **ck["geometry_kwargs"]))
    wall = time.time() - t0
    rec = [r for r in timing.since(n0) if r["stage"] == "fdtd.solve_section_multi_length"][-1]
    new_cfg = _new_config(a.new_cache, "FDTDSolver_solve_section_multi_length_MMI_")
    new_cfg["call_kwargs"].pop("excite_bands", None)
    idx = [b - 1 for b in bands]
    t_new = T[:, :, idx, idx]
    t_old = T_old[:, :, idx, idx]
    d = np.abs(t_new - t_old)
    out["multi_length"] = dict(
        wall_s=wall, bands=bands, same_config=new_cfg == cfg,
        mpb_solves=rec.get("counts", {}).get("mpb_solves"),
        nan_match=bool(np.array_equal(np.isnan(t_new), np.isnan(t_old))),
        n_nan=int(np.isnan(t_old).sum()),
        max_abs_dT=float(np.nanmax(d)), max_abs_T=float(np.nanmax(np.abs(t_old))),
        max_d_absT=float(np.nanmax(np.abs(np.abs(t_new) - np.abs(t_old)))),
        max_d_phase=float(np.nanmax(np.abs(np.angle(t_new / t_old)))),
        timesteps=[r.get("timesteps") for r in rec.get("meep_runs", [])])
    if master:
        print("CHECK_RESULT " + json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
