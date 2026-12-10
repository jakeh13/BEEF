"""RibStack (partially etched film, separate cover): layer description, MEEP drawing, cache key."""
import numpy as np
import pytest

from beef import LNOI_RIB, RibStack
from beef.materials.stack import sellmeier_index


def test_levels_and_layers():
    s = RibStack(film_height=0.6, etch_depth=0.4, sidewall_angle=65)
    assert (s.z_bottom, s.z_slab, s.z_top) == pytest.approx((-0.3, -0.1, 0.3))
    spec = s.fdtdx_layers(1.55)
    (b0, b1, b2) = spec["background"]
    assert b1[:2] == pytest.approx((-0.3, -0.1)) and b1[2] == pytest.approx(sellmeier_index("ln_e", 1.55) ** 2)
    assert b2[2] == pytest.approx(1.0) and b0[2] == pytest.approx(sellmeier_index("sio2", 1.55) ** 2)
    (ridge,) = spec["extrusions"]
    assert ridge[1:3] == pytest.approx((-0.1, 0.3)) and ridge[4:] == (65, "top")


def test_cache_key_and_validation():
    assert LNOI_RIB.cache_key()["model"] == "rib-v1" and "sidewall_angle" not in LNOI_RIB.cache_key()
    assert RibStack(sidewall_angle=65).cache_key()["sidewall_angle"] == 65
    with pytest.raises(ValueError):
        RibStack(film_height=0.6, etch_depth=0.7)
    with pytest.raises(ValueError):
        RibStack(cover_kind="unobtainium")


def test_meep_draws_slab_cover_and_ridge():
    mp = pytest.importorskip("meep")
    from beef import FDTDSolver
    mp.verbosity(0)
    s = FDTDSolver(res=50, three_d=True, dispersive=False, material_stack=RibStack(sidewall_angle=65))
    s._media(np.array([1.55]))
    ridge = [mp.Prism(vertices=[mp.Vector3(x, y, -0.3) for x, y in [(-1, -0.5), (1, -0.5), (1, 0.5), (-1, 0.5)]],
                      height=0.6, material=mp.Medium(epsilon=1))]
    geo = s._place_prisms(ridge)
    sim = mp.Simulation(cell_size=mp.Vector3(0.4, 3, 1.4), geometry=geo, resolution=50,
                        default_material=mp.Medium(index=1.444), eps_averaging=False)
    sim.init_sim()
    eps = lambda x, y, z: sim.get_epsilon_point(mp.Vector3(x, y, z)).real  # noqa: E731
    n_ln = sellmeier_index("ln_e", 1.55) ** 2
    assert eps(0, 1.2, -0.2) == pytest.approx(n_ln)          # slab beside the ridge
    assert eps(0, 1.2, 0.1) == pytest.approx(1.0)            # air cover beside the ridge
    assert eps(0, 1.2, -0.5) == pytest.approx(sellmeier_index("sio2", 1.55) ** 2)    # BOX
    assert eps(0, 0.0, 0.2) == pytest.approx(n_ln)           # ridge
    # 65 deg wall, mask (0.5) at the top: the wall is 0.023 um out at z = 0.25, 0.163 um out at z = -0.05
    # (probes >= 2 cells from every interface; get_epsilon_point interpolates the grid)
    assert eps(0, 0.44, 0.25) == pytest.approx(n_ln) and eps(0, 0.61, 0.25) == pytest.approx(1.0)
    assert eps(0, 0.58, -0.05) == pytest.approx(n_ln) and eps(0, 0.76, -0.05) == pytest.approx(1.0)
    with pytest.raises(NotImplementedError):
        FDTDSolver(res=20, three_d=True, dispersive=True, material_stack=RibStack())._media(np.array([1.5, 1.6]))
