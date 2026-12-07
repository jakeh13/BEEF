"""EMESolver(mode_solver="lumerical") vs the tidy3d and meep mode backends (needs Lumerical MODE).

Three checks, same EMESolver settings except mode_solver:
  1. strip modes: n_eff of the first 4 modes of a 0.5 x 0.16 um SOI strip, and the |overlap|
     of each Lumerical mode with the same-index mode of the other backends;
  2. EME section: the 2x2 MMI body (mm 10 x 3 um), 8 modes, S at 3 wavelengths;
  3. length sweep: the same body at 5 lengths (meow re-propagates one mode solve).

    python scripts/eme_lumerical_modes_check.py [--out eme_lumerical_modes_check.json]

License and install come from the environment (ANSYSLMD_LICENSE_FILE, LUMERICAL_DIR).
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

from beef import EMESolver, SOI_160
from beef.geometry.mmi import MMI
from beef.geometry.uniform import UniformCrossSection

SOLVERS = ("lumerical", "tidy3d", "meep")


def _solver(mode_solver, n_modes):
    return EMESolver(num_modes=[n_modes], num_cells=[1], lengths=[1.0], oxide_width=5.0,
                     oxide_height=1.5, res=40, material_stack=SOI_160, mode_solver=mode_solver)


def _overlap(a, b):
    """|<E_a, E_b>| / (|E_a| |E_b|) over the transverse E components on the shared mesh."""
    ea = np.concatenate([np.ravel(a.Ex), np.ravel(a.Ey)])
    eb = np.concatenate([np.ravel(b.Ex), np.ravel(b.Ey)])
    return float(abs(np.vdot(ea, eb)) / (np.linalg.norm(ea) * np.linalg.norm(eb)))


def strip_modes():
    g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=0.16)
    out, modes = {}, {}
    for ms in SOLVERS:
        s = _solver(ms, 4)
        t = time.time()
        modes[ms] = s.section_modes(g, 1.55, -1.0, 1.0, n_modes=4)[0]
        out[ms] = {"neff": [complex(m.neff).real for m in modes[ms]], "wall_s": time.time() - t}
        s.close() if hasattr(s, "close") else None
    for ms in ("tidy3d", "meep"):
        out[f"overlap_lumerical_{ms}"] = [_overlap(a, b) for a, b in zip(modes["lumerical"], modes[ms])]
    return out


def mmi_body(lengths=(8.0, 9.0, 10.0, 11.0, 12.0)):
    g = MMI(2, 2, 10.0, 3.0, taper_length=2.0, taper_width=1.0)
    wl = np.array([1.53, 1.55, 1.57])
    out = {}
    for ms in SOLVERS:
        s = _solver(ms, 8)
        t = time.time()
        S = np.asarray(s.solve_section(g, wl, -4.9, 4.9, n_modes_in=2, n_modes_out=2))
        t1 = time.time()
        Ssw = np.asarray(s.solve_section_length_sweep(g, wl, -4.9, 4.9, np.asarray(lengths),
                                                      n_modes_in=2, n_modes_out=2))
        out[ms] = {"S_abs": np.abs(S).tolist(), "S_phase": np.angle(S).tolist(),
                   "sweep_abs": np.abs(Ssw).tolist(), "sweep_phase": np.angle(Ssw).tolist(),
                   "section_s": t1 - t, "sweep_s": time.time() - t1, "shape": list(S.shape),
                   "sweep_shape": list(Ssw.shape)}
        s.close() if hasattr(s, "close") else None
    for ms in ("tidy3d", "meep"):
        a = np.array(out["lumerical"]["S_abs"]) * np.exp(1j * np.array(out["lumerical"]["S_phase"]))
        b = np.array(out[ms]["S_abs"]) * np.exp(1j * np.array(out[ms]["S_phase"]))
        sa = np.array(out["lumerical"]["sweep_abs"]) * np.exp(1j * np.array(out["lumerical"]["sweep_phase"]))
        sb = np.array(out[ms]["sweep_abs"]) * np.exp(1j * np.array(out[ms]["sweep_phase"]))
        out[f"max_abs_dS_lumerical_{ms}"] = float(np.max(np.abs(np.abs(a) - np.abs(b))))
        out[f"max_complex_dS_lumerical_{ms}"] = float(np.max(np.abs(a - b)))
        out[f"sweep_max_complex_dS_lumerical_{ms}"] = float(np.max(np.abs(sa - sb)))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="eme_lumerical_modes_check.json")
    a = p.parse_args()
    res = {"strip": strip_modes()}
    print(json.dumps(res["strip"], indent=1), flush=True)
    res["mmi_body"] = mmi_body()
    print({k: v for k, v in res["mmi_body"].items() if k.startswith(("max", "sweep_max"))}, flush=True)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
