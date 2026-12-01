"""Backward mode amplitudes on grid-aligned monitor planes (beef.solvers.fdtd._mode_amplitude).

meep's get_eigenmode_coefficients() backward entry undercounts (~0.47x power) when the plane
sits on a grid line; solve_section() reads backward amplitudes as the forward amplitude of the
mode solved with k along -axis. A straight waveguide must transmit ~1 in BOTH directions at
every monitor offset, grid-aligned or not.
"""
from __future__ import annotations

import numpy as np
import pytest


@pytest.mark.slow
@pytest.mark.parametrize("sign", [1, -1])
def test_straight_waveguide_transmits_one_both_ways_at_every_plane(tmp_path, sign):
    gdstk = pytest.importorskip("gdstk")
    pytest.importorskip("meep")
    from beef.geometry.gds_import import GdsGeometry
    from beef.materials import SOI_220
    from beef.solvers.fdtd import FDTDSolver, PortSpec

    lib = gdstk.Library()
    lib.new_cell("WG").add(gdstk.rectangle((-4.0, -0.25), (4.0, 0.25), layer=2))
    path = tmp_path / "wg.gds"
    lib.write_gds(str(path))
    geom = GdsGeometry(path, [(2, 0)], [8.0], access_extension=True)
    solver = FDTDSolver(res=20, sim_width=4.0, dpml=0.5, three_d=False, material_stack=SOI_220,
                        source_margin=0.0, monitor_margin=0.25, decay_tol=1e-9)
    # 0.25 / 0.3 / 0.5 land on grid lines at res 20, 0.275 half a pixel off
    T = solver.solve_section(geom, np.array([1.55]), -3.0, 3.0,
                             excite_port=PortSpec("x", sign, 0.0, 2.5),
                             measure_port=PortSpec("x", sign, 0.0, 2.5),
                             y0=-2.0, y1=2.0, y_pml=0.5, measure_margins=[0.25, 0.275, 0.3, 0.5])
    P = np.abs(np.asarray(T)[0, :, 0, 0]) ** 2
    assert np.allclose(P, 1.0, atol=0.01), f"sign {sign}: |T|^2 per plane {P}"
