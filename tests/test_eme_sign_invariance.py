"""A multi-cell EME section must not depend on the arbitrary sign MPB gives each
cell's modes: flipping every cell's modes by a random +-1 (once per cell) may only
re-sign the PORT bases, T -> D_out T D_in. This is what makes one merged EME body
safe, and what a chain of separately solved EME sections (identity interfaces
between different cells' modes) is not -- the tapered 2x2 regression after the
meep 1.36 update."""
from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("meow")


@pytest.mark.slow
def test_random_cell_signs_only_resign_the_ports(monkeypatch):
    from beef import MMI, EMESolver, SOI_220

    geo = MMI(n_inputs=2, n_outputs=2, mm_length=22.0, mm_width=2.8, body_waist_width=2.24,
              body_waist_length=6.0, body_transition_length=5.0, waveguide_width=0.45,
              taper_length=4.0, taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22)

    def solver():
        return EMESolver(num_modes=[4], num_cells=[4], lengths=[5.0], oxide_width=5.0,
                         oxide_height=1.5, res=12.0, material_stack=SOI_220, mode_solver="meep",
                         distribute_mode_solves=False)

    wl = np.array([1.55])
    T0 = np.asarray(solver().solve_section(geo, wl, -8.0, -3.0, n_modes_in=4, n_modes_out=4))[0]

    rng = np.random.default_rng(7)
    signs = []
    orig = EMESolver._solve_modes_raw

    def flipped(self, cs, n):
        modes = orig(self, cs, n)
        s = rng.choice([-1.0, 1.0], size=len(modes))
        signs.append(s[:n])
        return [m * float(si) for m, si in zip(modes, s)]

    monkeypatch.setattr(EMESolver, "_solve_modes_raw", flipped)
    T1 = np.asarray(solver().solve_section(geo, wl, -8.0, -3.0, n_modes_in=4, n_modes_out=4))[0]
    assert len(signs) == 4                       # one solve per cell, reused everywhere
    d_in, d_out = np.diag(signs[0]), np.diag(signs[-1])
    np.testing.assert_allclose(T1, d_out @ T0 @ d_in, atol=1e-8)
