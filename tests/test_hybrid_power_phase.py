"""Interface normalization end to end: power and phase through FDTD | EME | FDTD.

Reviewer comment 3 asks how modal amplitudes and phases are normalized across
the FDTD/EME interfaces. Both sides carry unit-power amplitudes (|a_n|^2 is
the power in mode n: Meep's get_eigenmode_coefficients on the FDTD side, the
averaged-MPB modes normalized to 0.5*int(E x H).z = 1 on the EME side), each
phase referenced to that side's own eigenmode at the cut. If that is right, a
lossless straight waveguide split into FDTD | EME | FDTD must

  1. conserve power:  sum |a|^2 at the output = 1, within FDTD tolerance;
  2. carry the analytic phase beta * L_ref (beta the calibrated, FDTD beta
     the EME body propagates on), and
  3. not care where the two cuts sit.

L_ref is the distance between the chain's phase reference planes, which are
the end FDTD sections' normalization / measurement monitors: those sit
`monitor_margin` outside each device port, in the access-waveguide stubs, so
L_ref = L_total + 2 * monitor_margin (measured: the residual against
beta * L_total is linear in beta with slope 0.50 µm = 2 * 0.25 µm).

Measured on revision-comphy-mpbavg (PACE job 17812822, res 20):
sum |a|^2 at the output 0.990-0.994 (0.3-0.5 % per FDTD section; the sum at
the first interface is 0.995-0.997), |arg t - beta L_ref| <= 0.79 deg, and
0.74 deg maximum change across cuts of 1.0 / 1.5 / 2.0 µm.

Small 3-D (220 nm SOI strip, res 20, three wavelengths); ~40 min on one
cluster core, so marked slow. BEEF_C3_SAVE_DIR reuses a persistent cache.
"""
from __future__ import annotations

import numpy as np
import pytest

WLS = np.array([1.53, 1.55, 1.57])
L_TOTAL = 6.0
CUTS = (1.0, 1.5, 2.0)          # FDTD section length at each end (µm)
N_IFACE = 2                     # TE0 + TM0 of the 0.45 x 0.22 µm strip


MONITOR_MARGIN = 0.25


def _solve(cut, save_dir=None):
    from beef import EMESolver, FDTDSolver, HybridSolver, SOI_220
    from beef.geometry.uniform import UniformCrossSection

    g = UniformCrossSection([(0.0, 0.45)], length=L_TOTAL, waveguide_height=0.22)
    fdtd = FDTDSolver(res=20.0, sim_width=3.0, sim_height=1.5, dpml=0.5,
                      source_margin=0.0, monitor_margin=MONITOR_MARGIN, three_d=True,
                      material_stack=SOI_220, decay_tol=1e-9)
    eme = EMESolver(num_modes=[N_IFACE], num_cells=[1], lengths=[1.0],
                    oxide_width=3.0, oxide_height=1.5, res=40.0,
                    material_stack=SOI_220, mode_solver="meep")
    h = L_TOTAL / 2
    hs = HybridSolver(solvers=[fdtd, eme, fdtd], boundaries=[-h, -h + cut, h - cut, h],
                      interface_modes=[N_IFACE, N_IFACE], mirror_pairs={2: 0},
                      calibration_target="fdtd")
    res = hs.solve(g, WLS, port="out", save_dir=save_dir)
    t = np.asarray(res.coeff(port="out", in_mode=1, out_mode=1))
    m_in = hs.last_section_matrices[0][:, :, 0]               # [n_wl, N_IFACE]
    beta = np.asarray(hs.last_calibrations[1].beta)[:, 0]      # rad/µm, TE0
    return dict(t=t, iface_power=np.sum(np.abs(m_in) ** 2, axis=1), beta=beta)


def _wrap_deg(x):
    return (np.degrees(x) + 180.0) % 360.0 - 180.0


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    pytest.importorskip("meep")
    import os
    d = os.environ.get("BEEF_C3_SAVE_DIR") or str(tmp_path_factory.mktemp("c3cache"))
    return {cut: _solve(cut, save_dir=d) for cut in CUTS}


@pytest.mark.slow
def test_power_is_conserved(runs):
    dev = {cut: np.abs(np.abs(r["t"]) ** 2 - 1.0) for cut, r in runs.items()}
    iface = {cut: np.abs(r["iface_power"] - 1.0) for cut, r in runs.items()}
    worst = max(float(v.max()) for v in dev.values())
    print(f"\nC3 power: max | sum|a|^2 - 1 | at the output = {worst:.3e}; "
          f"at the first interface = {max(float(v.max()) for v in iface.values()):.3e}")
    assert worst < 1.5e-2


@pytest.mark.slow
def test_phase_is_beta_L_and_cut_invariant(runs):
    err = {}
    for cut, r in runs.items():
        err[cut] = _wrap_deg(np.angle(r["t"]) - r["beta"] * (L_TOTAL + 2 * MONITOR_MARGIN))
    ref = runs[CUTS[0]]["t"]
    dcut = max(float(np.max(np.abs(_wrap_deg(np.angle(r["t"]) - np.angle(ref)))))
               for r in runs.values())
    worst = max(float(np.max(np.abs(e))) for e in err.values())
    print(f"\nC3 phase: max |arg t - beta_cal L_ref| = {worst:.3f} deg "
          f"(per cut: {', '.join(f'{c}: {np.max(np.abs(e)):.3f}' for c, e in err.items())}); "
          f"max change with cut position = {dcut:.3f} deg")
    assert worst < 1.5
    assert dcut < 1.5
