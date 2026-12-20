"""HybridSolver(calibration_anchors=n): beta measured at n anchor wavelengths and
interpolated to the full grid."""
from __future__ import annotations

import numpy as np
import pytest

from beef.solvers.hybrid import HybridSolver


class _Src:
    def __init__(self):
        self.calls = []

    def section_mode_beta(self, geometry, wavelengths, x0, x1, n_modes, **kw):
        wl = np.asarray(wavelengths, float)
        self.calls.append(wl.copy())
        b = np.stack([10.0 - 3.0 * (wl - 1.55) + 7.0 * (wl - 1.55) ** 2,
                      9.0 - 2.0 * (wl - 1.55)], axis=1)
        if len(wl) == 3:
            b[1, 1] = np.nan          # a failed read at one anchor
        return b[:, :n_modes]


class _Sec:
    def solve_section(self, *a, **k):
        raise AssertionError("not used")


def _hybrid(n):
    return HybridSolver([_Sec(), _Sec()], boundaries=[0.0, 1.0, 2.0], interface_modes=[2],
                        calibration_anchors=n)


def test_anchor_fit_matches_smooth_beta():
    wl = np.linspace(1.53, 1.565, 51)
    src = _Src()
    beta, cal = _hybrid(5)._beta_from_source(src, None, wl, 0.0, 1.0, 2, {})
    assert len(src.calls) == 1 and len(src.calls[0]) == 5
    assert src.calls[0][0] == wl[0] and src.calls[0][-1] == wl[-1]
    ref = _Src().section_mode_beta(None, wl, 0, 1, 2)
    np.testing.assert_allclose(beta, ref, atol=1e-12)
    assert cal is None


def test_nan_anchor_is_skipped():
    wl = np.linspace(1.53, 1.565, 11)
    beta, _ = _hybrid(3)._beta_from_source(_Src(), None, wl, 0.0, 1.0, 2, {})
    assert np.isfinite(beta).all()
    np.testing.assert_allclose(beta[:, 1], 9.0 - 2.0 * (wl - 1.55), atol=1e-12)  # linear from 2 anchors


def test_full_grid_when_off_or_short():
    wl = np.linspace(1.53, 1.565, 4)
    src = _Src()
    _hybrid(5)._beta_from_source(src, None, wl, 0.0, 1.0, 2, {})
    assert len(src.calls[0]) == 4
    with pytest.raises(ValueError):
        _hybrid(1)
