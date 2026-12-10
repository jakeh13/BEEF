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
