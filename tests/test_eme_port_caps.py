"""Multi-cell EME sections pin their ports to the boundary cross-section
(EMESolver.port_caps), so a width ramp cut in two and cascaded reproduces the
uncut ramp, signs included. Regression for the tapered 2x2 hybrid (21% bar/cross
error when the ramp's port modes were solved half a cell inside the ramp)."""
from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("meow")


def _mmi():
    from beef import MMI
    return MMI(n_inputs=2, n_outputs=2, mm_length=22.0, mm_width=2.8, body_waist_width=2.24,
               body_waist_length=6.0, body_transition_length=5.0, waveguide_width=0.45,
               taper_length=4.0, taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22)


def _eme(n_cells, length, caps=True):
    from beef import EMESolver, SOI_220
    return EMESolver(num_modes=[4], num_cells=[n_cells], lengths=[length], oxide_width=5.0,
                     oxide_height=1.5, res=12.0, material_stack=SOI_220, mode_solver="meep",
                     port_caps=caps)


@pytest.mark.slow
def test_split_ramp_matches_uncut_ramp():
    geo, wl = _mmi(), np.array([1.55])
    full = np.asarray(_eme(4, 5.0).solve_section(geo, wl, -8.0, -3.0, n_modes_in=4, n_modes_out=4))[0]
    a = np.asarray(_eme(2, 2.5).solve_section(geo, wl, -8.0, -5.5, n_modes_in=4, n_modes_out=4))[0]
    b = np.asarray(_eme(2, 2.5).solve_section(geo, wl, -5.5, -3.0, n_modes_in=4, n_modes_out=4))[0]
    cascade = b @ a
    # Fundamental (carries the power in an MMI): same amplitude AND sign/phase.
    assert abs(cascade[0, 0] - full[0, 0]) < 2e-2
    # Whole matrix within cell-discretization error -- a sign flip would be ~2|T|.
    assert np.max(np.abs(cascade - full)) < 0.1


def test_caps_only_change_multicell_keys():
    from beef.cache.config import _solver_config
    a, b = _eme(1, 5.0, caps=True), _eme(1, 5.0, caps=False)
    assert _solver_config(a, "solve_section") == _solver_config(b, "solve_section")
