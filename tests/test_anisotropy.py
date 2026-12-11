"""Diagonal anisotropy (BEEF #29): material model, meow-tidy3d modes, MEEP media, guards."""
import math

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
    from beef import Tidy3DFDTDSolver
    s = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
    Tidy3DFDTDSolver(res=20, material_stack=s)                 # frozen: td.AnisotropicMedium
    with pytest.raises(NotImplementedError, match="anisotropic"):
        Tidy3DFDTDSolver(res=20, material_stack=s, dispersive=True)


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



def test_fdtdx_diagonal_core():
    """FDTDX takes a (eps_x, eps_y, eps_z) core; smoothing and dispersion refuse."""
    from beef import FDTDXSolver
    s = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
    sol = FDTDXSolver(res=20, material_stack=s, dispersive=False)
    core, clad = sol._eps([1.55])
    assert core == pytest.approx(tuple(n * n for n in s.core_indices(1.55)))
    poly = [[(-1.0, -0.3), (1.0, -0.3), (1.0, 0.3), (-1.0, 0.3)]]
    eps = sol._raster_plain(poly, 0.0, np.linspace(-1, 1, 41), np.linspace(-1, 1, 41), core, clad)
    assert eps.shape == (3, 40, 40)
    assert eps[:, 20, 20] == pytest.approx(core) and eps[:, 0, 0] == pytest.approx([clad] * 3)
    with pytest.raises(NotImplementedError, match="fdtdx#400"):
        FDTDXSolver(res=20, material_stack=s, subpixel_smoothing=True)
    with pytest.raises(NotImplementedError, match="anisotropic"):
        FDTDXSolver(res=20, material_stack=s, dispersive=True)


# ---------------------------------------------------------------------------
# Layered stacks (RibStack) and angled walls with a diagonal core (BEEF #29 follow-up)
# ---------------------------------------------------------------------------
XY = lithium_niobate_axes("x", "y")


def _rib(**kw):
    from beef import RibStack
    return RibStack(film_height=0.6, etch_depth=0.4, sz=3.0, core_kind=XY, **kw)


def test_rib_layers_and_keys():
    from beef import LNOI_RIB, RibStack
    from beef.materials.stack import DiagEps
    # isotropic rib keys stay exactly what they were
    assert LNOI_RIB.cache_key() == {"model": "rib-v1", "film_height": 0.6, "etch_depth": 0.4, "sz": 3.0,
                                    "core_kind": "ln_e", "clad_kind": "sio2", "cover_kind": "air"}
    assert RibStack(core_kind=("ln_e",) * 3).cache_key() == LNOI_RIB.cache_key()
    s = _rib(sidewall_angle=65)
    key = s.cache_key()
    assert key["core_kind"] == ["ln_o", "ln_e", "ln_o"] and key["sidewall_angle"] == 65
    import json
    json.dumps(key)
    eps = DiagEps(*(n * n for n in s.core_indices(1.55)))
    spec = s.fdtdx_layers(1.55)
    sub, slab, cov = spec["background"]
    assert isinstance(slab[2], DiagEps) and slab[2] == pytest.approx(eps)
    assert not isinstance(sub[2], tuple) and cov[2] == pytest.approx(1.0)
    (ridge,) = spec["extrusions"]
    assert isinstance(ridge[3], DiagEps) and ridge[3] == pytest.approx(eps) and ridge[4:] == (65, "top")
    assert LNOI_RIB.fdtdx_layers(1.55)["extrusions"][0][3] == pytest.approx(sellmeier_index("ln_e", 1.55) ** 2)


def test_rib_meep_layers_are_diagonal():
    mp = pytest.importorskip("meep")
    from beef import FDTDSolver
    s = FDTDSolver(res=20, three_d=True, dispersive=False, material_stack=_rib(sidewall_angle=65))
    s._media(np.array([1.55]))
    ridge = [mp.Prism(vertices=[mp.Vector3(x, y, -0.3) for x, y in [(-1, -0.5), (1, -0.5), (1, 0.5), (-1, 0.5)]],
                      height=0.6, material=mp.Medium(epsilon=1))]
    geo = s._place_prisms(ridge)
    want = tuple(n * n for n in s.material_stack.core_indices(1.55))
    diag = lambda m: (m.epsilon_diag.x, m.epsilon_diag.y, m.epsilon_diag.z)  # noqa: E731
    slab = geo[1].material
    assert diag(slab) == pytest.approx(want)
    assert diag(geo[0].material) == pytest.approx((sellmeier_index("sio2", 1.55) ** 2,) * 3)
    assert len(geo) >= 4 and all(diag(p.material) == pytest.approx(want) for p in geo[3:])


def test_rib_meow_tidy3d_modes_see_the_tensor():
    """x-cut rib: TE (E along device y) near the isotropic-n_e rib's TE, TM near the isotropic-n_o
    rib's TM, as for the strip."""
    pytest.importorskip("tidy3d")
    from beef import EMESolver, RibStack
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=2.0, waveguide_height=0.6)

    def te_tm(kind, angle=90.0):
        st = RibStack(film_height=0.6, etch_depth=0.4, sz=3.0, core_kind=kind, sidewall_angle=angle)
        s = EMESolver(num_modes=[4], num_cells=[1], lengths=[1.0], oxide_width=4.0, oxide_height=3.0, res=30,
                      material_stack=st, mode_solver="tidy3d", dispersive=False)
        out = {}
        for m in s.section_modes(g, 1.55, -1.0, 1.0, n_modes=4)[0]:
            pol = "TE" if (abs(m.Ex) ** 2).sum() > (abs(m.Ey) ** 2).sum() else "TM"
            out.setdefault(pol, float(m.neff.real))
        return out
    for angle in (90.0, 65.0):
        e, o, x = te_tm("ln_e", angle), te_tm("ln_o", angle), te_tm(XY, angle)
        assert abs(x["TE"] - e["TE"]) < 0.01 and abs(x["TM"] - o["TM"]) < 0.01
        assert x["TE"] < o["TE"] - 0.03 and x["TM"] > e["TM"] + 0.03


def test_fdtdx_layered_and_angled_diagonal_core(monkeypatch):
    """FDTDX draws an anisotropic rib / angled strip from a layer table with DiagEps entries;
    the mode-solve cross-section is eps[3, ny, nz]."""
    from importlib import metadata
    from beef import FDTDXSolver
    from beef.geometry.uniform import UniformCrossSection
    monkeypatch.setattr(metadata, "version", lambda name: "test")      # no fdtdx needed
    g = UniformCrossSection([(0.0, 1.2)], length=2.0, waveguide_height=0.6)
    for st in (_rib(), _rib(sidewall_angle=65),
               MaterialStack(wg_height=0.6, sz=3.0, core_kind=XY, sidewall_angle=65.0, dispersive=False)):
        sol = FDTDXSolver(res=20, sim_width=3.0, sim_height=2.0, material_stack=st, dispersive=False)
        eps = sol.cross_section_eps(g, 0.0, 1.55)
        want = tuple(n * n for n in st.core_indices(1.55))
        assert eps.shape[0] == 3
        ny, nz = eps.shape[1:]
        assert eps[:, ny // 2, nz // 2] == pytest.approx(want)            # ridge / core centre
        import json
        layers = sol._cache_extras([1.55])["layer_spec"]
        json.dumps(layers)
        flat = [v for k in ("background", "extrusions") for e in layers[k] for v in e]
        assert [round(v, 9) for v in want] in [[round(c, 9) for c in v] for v in flat if isinstance(v, list)]
    with pytest.raises(NotImplementedError, match="fdtdx#400"):
        FDTDXSolver(res=20, material_stack=_rib(), subpixel_smoothing=True)


def test_tidy3d_diagonal_medium_and_dispersive_refusal():
    td = pytest.importorskip("tidy3d")
    from beef import Tidy3DFDTDSolver
    from beef.materials.stack import DiagEps
    from beef.solvers.tidy3d_solver import _frozen_medium
    m = _frozen_medium(DiagEps(4.0, 5.0, 6.0))
    assert isinstance(m, td.AnisotropicMedium) and m.yy.permittivity == pytest.approx(5.0)
    assert isinstance(_frozen_medium(2.0), td.Medium)
    with pytest.raises(NotImplementedError, match="anisotropic"):
        Tidy3DFDTDSolver(res=20, material_stack=_rib(), dispersive=True)


# ---------------------------------------------------------------------------
# Full permittivity tensors: rotated crystals (BEEF #30)
# ---------------------------------------------------------------------------
from beef.materials.stack import CrystalCore, FullEps, lithium_niobate_tensor  # noqa: E402

NO2, NE2 = sellmeier_index("ln_o", 1.55) ** 2, sellmeier_index("ln_e", 1.55) ** 2


def _full(phi=45.0, **kw):
    return MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_tensor("x", phi), dispersive=False, **kw)


@pytest.mark.parametrize("phi", [15.0, 30.0, 45.0, 60.0, 75.0])
def test_lithium_niobate_tensor_is_the_rotated_crystal(phi):
    """x-cut, propagation at phi from crystal y: R diag(n_o^2, n_o^2, n_e^2) R^T in the device frame."""
    e = lithium_niobate_tensor("x", phi).eps(1.55)
    c, s = math.cos(math.radians(phi)), math.sin(math.radians(phi))
    assert isinstance(e, FullEps)
    assert e.xx == pytest.approx(NO2 * c * c + NE2 * s * s, rel=1e-14)
    assert e.yy == pytest.approx(NO2 * s * s + NE2 * c * c, rel=1e-14)
    assert e.zz == pytest.approx(NO2, rel=1e-14)
    assert e.xy == pytest.approx((NE2 - NO2) * s * c, rel=1e-12)
    assert e.xz == 0.0 and e.yz == 0.0                       # in-plane rotation: exact zeros
    m = e.matrix()
    np.testing.assert_array_equal(m, m.T)
    np.testing.assert_allclose(np.linalg.eigvalsh(m), sorted([NO2, NO2, NE2]), rtol=1e-13)
    assert FullEps.from_matrix(m) == e
    assert len(e.row_major()) == 9 and e.row_major()[1] == e.row_major()[3] == e.xy
    assert e.mirror_symmetric("z") and not e.mirror_symmetric("y")


@pytest.mark.parametrize("cut,phi,axes", [("x", 0.0, ("x", "y")), ("x", 90.0, ("x", "z")), ("x", 180.0, ("x", "y")),
                                          ("x", -90.0, ("x", "z")), ("x", 270.0, ("x", "z")),
                                          ("y", 0.0, ("y", "x")), ("y", 90.0, ("y", "z")),
                                          ("z", 0.0, ("z", "x")), ("z", 37.0, ("z", "x"))])
def test_axis_aligned_tensor_is_exactly_the_diagonal_stack(cut, phi, axes):
    """An aligned orientation (or z-cut rotated in its isotropic plane) reduces to the three device-axis
    kinds: same core_kind, media and cache keys as lithium_niobate_axes (#29)."""
    from beef import RibStack
    s = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_tensor(cut, phi), dispersive=False)
    d = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes(*axes), dispersive=False)
    assert not s.has_full_tensor() and s.core_kind == d.core_kind
    assert s.cache_key() == d.cache_key() and s.core_eps(1.55) == d.core_eps(1.55)
    r = RibStack(core_kind=lithium_niobate_tensor(cut, phi))
    assert r.cache_key() == RibStack(core_kind=lithium_niobate_axes(*axes)).cache_key()
    # an isotropic crystal at any orientation is the plain kind
    iso = MaterialStack(core_kind=CrystalCore(("ln_e",) * 3).rotated("z", 33).rotated("y", 12))
    assert iso.core_kind == "ln_e" and iso.cache_key() == MaterialStack(core_kind="ln_e").cache_key()


def test_full_tensor_stack_keys_and_api():
    import json
    from beef import RibStack
    from beef.materials.stack import resolved_material_config
    s30, s60 = _full(30.0), _full(60.0)
    assert s30.has_full_tensor() and not s30.is_isotropic()
    k = s30.cache_key()
    assert "core_axes" not in k and k["core_tensor"]["principal_kinds"] == ["ln_o", "ln_o", "ln_e"]
    json.dumps(k)
    assert k == _full(30.0).cache_key() and k != s60.cache_key()
    assert k["core_tensor"] != _full(-30.0).cache_key()["core_tensor"]      # mirror image: its own key
    rk = RibStack(core_kind=lithium_niobate_tensor("x", 30.0)).cache_key()
    assert rk["core_kind"] == k["core_tensor"]
    json.dumps(rk)
    assert s30.core_index(1.55) == pytest.approx(math.sqrt(s30.core_eps(1.55).yy))
    json.dumps(resolved_material_config(s30, np.array([1.55])))
    with pytest.raises(NotImplementedError, match="BEEF #30"):
        s30.core_indices(1.55)
    with pytest.raises(NotImplementedError, match="BEEF #30"):
        s30.extrusion_rules_at(1.55)
    spec = RibStack(core_kind=lithium_niobate_tensor("x", 30.0)).fdtdx_layers(1.55)
    assert isinstance(spec["background"][1][2], FullEps) and isinstance(spec["extrusions"][0][3], FullEps)


def test_tilted_c_axis_breaks_the_z_mirror():
    tilt = MaterialStack(core_kind=lithium_niobate_tensor("z", 0.0).rotated("y", 20.0), dispersive=False)
    e = tilt.core_eps(1.55)
    assert e.xz != 0.0 and e.xy == 0.0 and e.yz == 0.0
    tilt.check_tensor_symmetry(y=True)
    with pytest.raises(ValueError, match="z symmetry"):
        tilt.check_tensor_symmetry(z=True)
    with pytest.raises(ValueError, match="y symmetry"):
        _full().check_tensor_symmetry(y=True)
    _full().check_tensor_symmetry(z=True)
    with pytest.raises(ValueError):
        CrystalCore(("ln_o", "ln_o", "ln_e"), [[1, 1, 0], [0, 1, 0], [0, 0, 1]])


def test_meep_full_tensor_medium_and_parity_guard():
    mp = pytest.importorskip("meep")
    from beef import FDTDSolver
    from beef.solvers.fdtd import _layer_medium
    s = _full(30.0)
    e = s.core_eps(1.55)
    for m in (s.core_medium(1.55), _layer_medium(e)):
        assert (m.epsilon_diag.x, m.epsilon_diag.y, m.epsilon_diag.z) == (e.xx, e.yy, e.zz)
        assert (m.epsilon_offdiag.x, m.epsilon_offdiag.y, m.epsilon_offdiag.z) == (e.xy, e.xz, e.yz)
    with pytest.raises(NotImplementedError, match="dispersive"):
        s.core_medium(np.array([1.5, 1.6]), dispersive=True)
    with pytest.raises(ValueError, match="y symmetry"):
        FDTDSolver(res=10, three_d=True, material_stack=s, eig_parity=mp.ODD_Y + mp.EVEN_Z)._media(np.array([1.55]))
    FDTDSolver(res=10, three_d=True, material_stack=s, eig_parity=mp.EVEN_Z)._media(np.array([1.55]))


def test_meep_mode_solve_sees_the_offdiagonal_tensor():
    """MPB (MEEP's eigenmode solver) on the rotated x-cut strip: the TE-like index at 45 deg lies
    between the 0 and 90 deg (diagonal) ones, near the tidy3d tensorial solve; TM stays near n_o's."""
    mp = pytest.importorskip("meep")
    from beef import FDTDSolver
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=2.0, waveguide_height=0.6)

    def neff(phi, parity):
        s = FDTDSolver(res=15, sim_width=4.0, sim_height=3.0, dpml=0.5, three_d=True, dispersive=False,
                       material_stack=_full(phi), eig_parity=parity)
        return float(s.section_mode_neff(g, np.array([1.55]), -0.5, 0.5, 1).ravel()[0])
    te = [neff(p, mp.EVEN_Z) for p in (0.0, 45.0, 90.0)]
    assert te[0] < te[1] < te[2] and abs(te[1] - 0.5 * (te[0] + te[2])) < 0.006


def test_meow_eme_refuses_full_tensor():
    from beef import EMESolver
    with pytest.raises(NotImplementedError, match="diagonal permittivity"):
        EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=4.0, oxide_height=3.0, res=20,
                  material_stack=_full(), mode_solver="tidy3d", dispersive=False)


def test_tidy3d_fully_anisotropic_medium_and_guards():
    td = pytest.importorskip("tidy3d")
    from beef import Tidy3DFDTDSolver
    from beef.solvers.tidy3d_solver import _frozen_medium
    e = _full(30.0).core_eps(1.55)
    m = _frozen_medium(e)
    assert isinstance(m, td.FullyAnisotropicMedium)
    np.testing.assert_allclose(np.asarray(m.permittivity), e.matrix(), rtol=1e-14)
    Tidy3DFDTDSolver(res=20, material_stack=_full(), z_symmetry="symmetric")
    with pytest.raises(ValueError, match="y symmetry"):
        Tidy3DFDTDSolver(res=20, material_stack=_full(), y_symmetry="anti-symmetric")
    with pytest.raises(NotImplementedError, match="anisotropic"):
        Tidy3DFDTDSolver(res=20, material_stack=_full(), dispersive=True)


def test_fdtdx_full_tensor_rasters_and_materials(monkeypatch):
    from importlib import metadata
    import json
    from beef import FDTDXSolver, RibStack
    from beef.geometry.uniform import UniformCrossSection
    from beef.solvers.fdtdx_solver import _components, _eps_key, _invert_eps
    monkeypatch.setattr(metadata, "version", lambda name: "test")      # no fdtdx needed
    st = _full(30.0)
    e = st.core_eps(1.55)
    sol = FDTDXSolver(res=20, sim_width=3.0, sim_height=2.0, material_stack=st, dispersive=False)
    core, clad = sol._eps([1.55])
    assert core == e and _eps_key(core) == tuple(round(v, 12) for v in e.row_major())
    poly = [[(-1.0, -0.3), (1.0, -0.3), (1.0, 0.3), (-1.0, 0.3)]]
    eps = sol._raster_plain(poly, 0.0, np.linspace(-1, 1, 41), np.linspace(-1, 1, 41), core, clad)
    assert eps.shape == (9, 40, 40)
    assert eps[:, 20, 20] == pytest.approx(e.row_major())
    assert eps[:, 0, 0] == pytest.approx(np.diag([clad] * 3).ravel())
    inv = _invert_eps(eps)
    np.testing.assert_allclose(inv[:, 20, 20].reshape(3, 3), np.linalg.inv(e.matrix()), rtol=1e-12)
    np.testing.assert_allclose(_components(2.0, 9), np.diag([2.0] * 3).ravel())
    np.testing.assert_allclose(_components((1.0, 2.0, 3.0), 9), np.diag([1.0, 2.0, 3.0]).ravel())
    g = UniformCrossSection([(0.0, 1.2)], length=2.0, waveguide_height=0.6)
    for stack in (RibStack(core_kind=lithium_niobate_tensor("x", 30.0)),
                  RibStack(core_kind=lithium_niobate_tensor("x", 30.0), sidewall_angle=65),
                  _full(30.0, sidewall_angle=65.0)):
        s = FDTDXSolver(res=20, sim_width=3.0, sim_height=2.0, material_stack=stack, dispersive=False)
        x = s.cross_section_eps(g, 0.0, 1.55)
        ny, nz = x.shape[1:]
        assert x.shape[0] == 9 and x[:, ny // 2, nz // 2] == pytest.approx(e.row_major())
        json.dumps(s._cache_extras([1.55]))
    with pytest.raises(NotImplementedError, match="fdtdx#400"):
        FDTDXSolver(res=20, material_stack=st, subpixel_smoothing=True)
    with pytest.raises(NotImplementedError, match="anisotropic"):
        FDTDXSolver(res=20, material_stack=st, dispersive=True)


def test_tidy3d_tensorial_eigensolve_reference():
    """tidy3d's tensorial eigen solver (tidy3d-extras, local) on the rotated strip: TE at 45 deg between
    the diagonal 0 / 90 deg TE indices, TM near both TMs (needs tidy3d-extras with a valid key)."""
    pytest.importorskip("tidy3d")
    extras = pytest.importorskip("tidy3d_extras")
    if extras.extension is None:
        pytest.skip("tidy3d-extras did not initialize (no tidy3d API key)")
    import importlib.util
    import os
    spec = importlib.util.spec_from_file_location(
        "tensor_check", os.path.join(os.path.dirname(__file__), "..", "scripts", "tensor_check.py"))
    tc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tc)
    n = {phi: tc.raw_modes(phi, 20, span_y=4.0, span_z=3.0) for phi in (0.0, 45.0, 90.0)}
    assert n[0.0]["TE"] < n[45.0]["TE"] < n[90.0]["TE"]
    assert abs(n[45.0]["TE"] - 0.5 * (n[0.0]["TE"] + n[90.0]["TE"])) < 0.006
    assert abs(n[45.0]["TM"] - 0.5 * (n[0.0]["TM"] + n[90.0]["TM"])) < 0.006
