"""Failed reversed-k (backward) mode reads near cutoff: NaN + warning, not 0;
excluded from the beta fit; harmless in the cascade when the mode carries no power."""
from __future__ import annotations

import logging

import numpy as np
import pytest

from beef.solvers import fdtd
from beef.solvers.hybrid import HybridSolver


class _Coeffs:
    def __init__(self, alpha):
        self.alpha = alpha


class _FakeSim:
    """get_eigenmode_coefficients() as meep returns it when the reversed-k
    eigensolve finds no mode at some frequencies: amplitude exactly 0."""

    def __init__(self, amps, freqs):
        self.amps, self.freqs = np.asarray(amps, complex), list(freqs)

    def get_eigenmode_coefficients(self, flux, bands, **kwargs):
        alpha = np.zeros((1, len(self.amps), 2), complex)
        alpha[0, :, 0] = self.amps
        return _Coeffs(alpha)

    def get_flux_freqs(self, flux):
        return self.freqs


def test_failed_backward_read_is_nan_with_warning(caplog):
    pytest.importorskip("meep")
    sim = _FakeSim([0.9 + 0.1j, 0.8j, 0.0, 0.0], [1 / 1.53, 1 / 1.54, 1 / 1.55, 1 / 1.56])
    with caplog.at_level(logging.WARNING):
        a = fdtd._mode_amplitude(sim, None, 7, None, "x", 1)
    assert np.isnan(a[2:]).all() and np.isfinite(a[:2]).all()
    assert a[0] == 0.9 + 0.1j
    assert "band 7" in caplog.text and "1.5500 um" in caplog.text


def test_mark_failed_reads_leaves_good_reads_alone():
    a = np.array([1.0 + 0j, 0.5j])
    assert fdtd._mark_failed_reads(a, 1) is a


def _phases(beta, lengths, n_wl):
    return np.angle(np.exp(1j * np.outer(lengths, beta)))[:, None].repeat(n_wl, axis=1)


def test_beta_fit_skips_nan_cells_and_interpolates_excess():
    lengths = [1.0, 2.0, 3.0]
    wl = np.array([1.53, 1.54, 1.55, 1.56])
    true = np.array([10.0, 9.0])
    seed = np.tile(true / 1.02, (len(wl), 1))           # MPB ~2% low, as measured
    phases = _phases(true, lengths, len(wl))            # [n_L, n_wl, n_modes]
    phases[:, 2:, 1] = np.nan                           # mode 1 fails at the long end
    beta, fits, resid, *_, excluded, fallback = fdtd._fit_beta_grid(lengths, phases, seed, wl)
    np.testing.assert_allclose(beta[:, 0], true[0], rtol=1e-9)
    np.testing.assert_allclose(beta[:, 1], true[1], rtol=1e-9)   # excess carried over
    assert excluded == ((1, (2, 3)),) and fallback == ()
    assert fits[2][1] is None and fits[0][1] is not None
    assert resid[2, 1] == 0.0


def test_beta_fit_falls_back_to_seed_with_too_few_valid_wavelengths():
    lengths = [1.0, 2.0, 3.0]
    wl = np.array([1.53, 1.54, 1.55])
    seed = np.tile([9.8, 8.8], (3, 1))
    phases = _phases(np.array([10.0, 9.0]), lengths, 3)
    phases[:, 1:, 1] = np.nan
    beta, *_, excluded, fallback = fdtd._fit_beta_grid(lengths, phases, seed, wl)
    assert fallback == (1,)
    np.testing.assert_array_equal(beta[:, 1], seed[:, 1])


class _Fixed:
    def __init__(self, mat):
        self.mat = np.asarray(mat, complex)

    def solve_section(self, geometry, wavelengths, x0, x1, n_modes_in, n_modes_out,
                      stub_left=0.0, stub_right=0.0, **kwargs):
        return np.broadcast_to(self.mat, (len(wavelengths),) + self.mat.shape).copy()


def test_nan_in_unpowered_mode_leaves_cascade_unchanged(caplog):
    # Section 1 couples the input only into interface mode 1; mode 2's column of
    # section 2 is NaN (failed read), but mode 2 carries no power.
    s1 = [[0.9], [0.0]]
    s2_nan = [[0.8, np.nan]]
    s2_ref = [[0.8, 0.0]]
    wl = np.array([1.55, 1.56])

    def run(s2):
        h = HybridSolver([_Fixed(s1), _Fixed(s2)], boundaries=[0.0, 1.0, 2.0],
                         interface_modes=[2])
        return h.solve(None, wl).coeff()

    with caplog.at_level(logging.WARNING):
        got = run(s2_nan)
    np.testing.assert_allclose(got, run(s2_ref))
    np.testing.assert_allclose(got, 0.72)
    assert "NaN" in caplog.text
