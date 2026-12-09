"""Diagonal anisotropy (BEEF #29): material model, meow-tidy3d modes, MEEP media, guards."""
import numpy as np
import pytest

from beef.materials.stack import MaterialStack, lithium_niobate_axes, sellmeier_index


def test_lithium_niobate_axes():
    assert lithium_niobate_axes("x", "y") == ("ln_o", "ln_e", "ln_o")
    assert lithium_niobate_axes("x", "z") == ("ln_e", "ln_o", "ln_o")
    assert lithium_niobate_axes("z", "x") == ("ln_o", "ln_o", "ln_e")
    with pytest.raises(ValueError):
        lithium_niobate_axes("x", "x")


def test_stack_keys_and_indices():
    iso = MaterialStack(wg_height=0.6, sz=3.0, core_kind="ln_e")
    assert iso.is_isotropic() and "core_axes" not in iso.cache_key()
    assert MaterialStack(wg_height=0.6, sz=3.0, core_kind=("ln_e",) * 3).is_isotropic()
    s = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
    assert not s.is_isotropic() and s.cache_key()["core_axes"] == ["ln_o", "ln_e", "ln_o"]
    n = s.core_indices(1.55)
    assert n == pytest.approx((sellmeier_index("ln_o", 1.55), sellmeier_index("ln_e", 1.55),
                               sellmeier_index("ln_o", 1.55)))
    assert s.core_index(1.55) == pytest.approx(n[1])


def test_meep_medium_is_diagonal():
    pytest.importorskip("meep")
    s = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
    m = s.core_medium(1.55)
    n = s.core_indices(1.55)
    assert (m.epsilon_diag.x, m.epsilon_diag.y, m.epsilon_diag.z) == pytest.approx(tuple(v * v for v in n))


def test_unsupported_solvers_refuse():
    from beef import LumericalFDTDSolver
    s = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
    with pytest.raises(NotImplementedError, match="anisotropic"):
        LumericalFDTDSolver(res=20, material_stack=s)


def test_meow_tidy3d_modes_see_the_tensor():
    """TE of x-cut LN (E along device y = crystal z) is near the isotropic-n_e TE; TM (E along
    device z = crystal x) near the isotropic-n_o TM; z-cut swaps them."""
    pytest.importorskip("tidy3d")
    from beef import EMESolver
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=2.0, waveguide_height=0.6)

    def te_tm(kind):
        st = MaterialStack(wg_height=0.6, sz=3.0, core_kind=kind, dispersive=False)
        s = EMESolver(num_modes=[4], num_cells=[1], lengths=[1.0], oxide_width=4.0, oxide_height=3.0, res=30,
                      material_stack=st, mode_solver="tidy3d", dispersive=False)
        out = {}
        for m in s.section_modes(g, 1.55, -1.0, 1.0, n_modes=4)[0]:
            pol = "TE" if (abs(m.Ex) ** 2).sum() > (abs(m.Ey) ** 2).sum() else "TM"
            out.setdefault(pol, float(m.neff.real))
        return out
    e, o = te_tm("ln_e"), te_tm("ln_o")
    x = te_tm(lithium_niobate_axes("x", "y"))
    z = te_tm(lithium_niobate_axes("z", "x"))
    assert abs(x["TE"] - e["TE"]) < 0.01 and abs(x["TM"] - o["TM"]) < 0.005
    assert abs(z["TE"] - o["TE"]) < 0.005 and abs(z["TM"] - e["TM"]) < 0.015
    st = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
    with pytest.raises(NotImplementedError, match="tidy3d"):
        EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=4.0, oxide_height=3.0, res=20,
                  material_stack=st, mode_solver="meep", dispersive=False).section_modes(g, 1.55, -1.0, 1.0, n_modes=2)
