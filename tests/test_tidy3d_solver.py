"""Tidy3DFDTDSolver without a tidy3d account: tidy3d.web is replaced by a fake server.

Checks the scene BEEF builds (domain, planes, grid), how T is assembled from ModeMonitor
amplitudes (fixed mode phase convention), the cost guard and task records, and that no
account detail reaches a cache config. Real runs: BEEF_TIDY3D=1 pytest --runslow -k tidy3d.
"""
from __future__ import annotations

import os
from types import SimpleNamespace

import numpy as np
import pytest

td = pytest.importorskip("tidy3d")
xr = pytest.importorskip("xarray")

from beef import Tidy3DCostError, Tidy3DFDTDSolver, make_fdtd_solver  # noqa: E402
from beef.geometry.uniform import UniformCrossSection  # noqa: E402
from beef.solvers import tidy3d_solver  # noqa: E402

WL = np.linspace(1.5, 1.6, 3)


def _strip():
    return UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=0.16)


def _mode_data(amps_plus, sign=1.0):
    """Fake ModeData: amps [n_f, n_modes] in both directions, fields whose dominant Ey is
    `sign` * a positive bump (so the gauge factor is `sign`)."""
    a = np.asarray(amps_plus, complex)
    n_f, n_m = a.shape
    amps = xr.DataArray(np.stack([a, a]), dims=("direction", "f", "mode_index"),
                        coords={"direction": ["+", "-"]})
    y = np.linspace(-1, 1, 9)
    z = np.linspace(-0.5, 0.5, 5)
    bump = np.exp(-(y[:, None] ** 2) / 0.1 - (z[None, :] ** 2) / 0.05)
    Ey = np.broadcast_to(sign * bump[None, :, :, None, None], (1, 9, 5, n_f, n_m)).astype(complex)
    Ez = 0.01 * Ey
    dims = ("x", "y", "z", "f", "mode_index")
    return SimpleNamespace(amps=amps, Ey=xr.DataArray(Ey, dims=dims), Ez=xr.DataArray(Ez, dims=dims))


class FakeWeb:
    def __init__(self, estimate=0.03, billed=0.02, data=None):
        self.estimate, self.billed, self.data = estimate, billed, data or {}
        self.uploaded, self.started, self.deleted = [], [], []

    def upload(self, sim, task_name=None, folder_name="default", verbose=True):
        self.uploaded.append((task_name, folder_name, sim))
        return f"id-{task_name}"

    def estimate_cost(self, tid, verbose=True):
        return self.estimate

    def start(self, tid):
        self.started.append(tid)

    def monitor(self, tid, verbose=True):
        pass

    def load(self, tid, path=None, verbose=True):
        return self.data[tid.removeprefix("id-")]

    def real_cost(self, tid, verbose=True):
        return self.billed

    def delete(self, tid):
        self.deleted.append(tid)


@pytest.fixture
def fake(monkeypatch):
    w = FakeWeb()
    monkeypatch.setattr(tidy3d_solver, "_web", lambda: w)
    return w


def test_scene_domain_planes_grid():
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0)
    lay = s._port_layout(s.section_layout(_strip(), -1.0, 1.0, 1, 2), None, [], 1, 2)
    sim, names = s._build(_strip(), WL, -1.0, 1.0, 0.0, 0.0, lay, [], 1, lay.n_measure, {})
    assert names == {"planes": ["norm", "mea"], "direction": "+"}
    assert sim.size == pytest.approx((3.0, 3.0, 2.0))           # section + 0.5 um pad each side
    assert list(sim.grid.num_cells) == [80, 80, 60]             # 1/20 um cells + 10 PML layers each side
    src, (norm, mea) = sim.sources[0], sim.monitors
    assert src.center[0] < norm.center[0] < mea.center[0]
    assert mea.center[0] == pytest.approx(1.0) and mea.mode_spec.num_modes == 2
    assert norm.store_fields_direction == "+"
    assert sim.subpixel is True or getattr(sim.subpixel, "__class__", None) is not None


def test_solve_section_ratio_and_phase_convention(fake):
    a_norm = np.array([[2.0 + 0j], [2.0], [2.0]])
    a_mea = np.array([[1.0 + 1j, 0.1], [1.0, 0.2], [0.5j, 0.3]])
    # the measure plane's modes come back sign-flipped (fields and amplitudes): the gauge undoes it
    fake.data = {"section_exc1": {"norm": _mode_data(a_norm), "mea": _mode_data(-a_mea, sign=-1.0)}}
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0)
    T = s.solve_section(_strip(), WL, -1.0, 1.0, n_modes_in=1, n_modes_out=2)
    assert T.shape == (3, 2, 1)
    np.testing.assert_allclose(T[:, :, 0], a_mea / a_norm, rtol=1e-12)
    assert fake.started == ["id-section_exc1"] and not fake.deleted
    assert s.tasks == [{"task_id": "id-section_exc1", "task_name": "section_exc1",
                        "estimated_credits": 0.03, "billed_credits": 0.02}]
    assert fake.uploaded[0][1] == "beef"


def test_cost_guard_deletes_unrun_tasks(fake):
    fake.estimate = 7.0
    s = Tidy3DFDTDSolver(res=20, max_credits_per_run=5.0)
    with pytest.raises(Tidy3DCostError, match="max_credits_per_run"):
        s.solve_section(_strip(), WL, -1.0, 1.0)
    assert fake.started == [] and fake.deleted == ["id-section_exc1"] and s.tasks == []


def test_two_excitations_are_all_estimated_before_any_starts(fake):
    calls = []
    fake.estimate_cost = lambda tid, verbose=True: calls.append(("est", tid)) or 0.03
    fake.start = lambda tid: calls.append(("start", tid))
    m = _mode_data(np.ones((3, 2)))
    fake.data = {"section_exc1": {"norm": m, "mea": m}, "section_exc2": {"norm": m, "mea": m}}
    Tidy3DFDTDSolver(res=20).solve_section(_strip(), WL, -1.0, 1.0, n_modes_in=2, n_modes_out=2)
    assert [c[0] for c in calls] == ["est", "est", "start", "start"]


def test_cache_config_has_no_account_details(fake, tmp_path):
    m = _mode_data(np.ones((3, 1)))
    fake.data = {"section_exc1": {"norm": m, "mea": m}}
    s = Tidy3DFDTDSolver(res=20, task_folder="private-folder", keep_data=str(tmp_path / "keep"))
    s.solve_section(_strip(), WL, -1.0, 1.0, save_dir=str(tmp_path / "cache"))
    text = "".join(p.read_text() for p in (tmp_path / "cache").rglob("*.json"))
    assert text and "private-folder" not in text and "max_credits" not in text
    assert "keep" not in text.replace("keep_data", "")
    # a second call is a cache hit: no new task
    s.solve_section(_strip(), WL, -1.0, 1.0, save_dir=str(tmp_path / "cache"))
    assert len(fake.uploaded) == 1


def test_factory_and_unsupported_options():
    assert isinstance(make_fdtd_solver("tidy3d", res=20), Tidy3DFDTDSolver)
    assert isinstance(make_fdtd_solver("td", res=20), Tidy3DFDTDSolver)
    assert not make_fdtd_solver("tidy3d", three_d=False).three_d
    assert make_fdtd_solver("tidy3d", dispersive=True).dispersive
    with pytest.raises(NotImplementedError, match="z_symmetry"):
        Tidy3DFDTDSolver(three_d=False, z_symmetry="symmetric")
    with pytest.raises(ValueError, match="y_symmetry"):
        Tidy3DFDTDSolver(y_symmetry="even")


def test_planar_section_and_local_mode_fields(fake):
    from tidy3d import Periodic

    m = _mode_data(np.ones((len(WL), 1)))
    fake.data = {"section_exc1": {"norm": m, "mea": m}}
    s = Tidy3DFDTDSolver(res=20, three_d=False)
    np.testing.assert_allclose(s.solve_section(_strip(), WL, -1, 1), 1)
    _, _, scene = fake.uploaded[0]
    assert scene.size[2] == 0 and scene.grid.num_cells[2] == 1
    assert isinstance(scene.boundary_spec.z.plus, Periodic)
    assert scene.structures[0].geometry.slab_bounds == (-np.inf, np.inf)
    assert scene.sources[0].size[2] == scene.monitors[0].size[2] == np.inf
    assert s._version_key() != Tidy3DFDTDSolver(res=20)._version_key()
    fields = s.section_mode_fields(_strip(), 1.55, -1, 1, 1, [-0.1, 0, 0.1], [-0.25, 0, 0.25])
    assert fields["neff"][0] > 2.8
    assert np.any(np.abs(fields["Ez"][..., 1]) > 0)
    np.testing.assert_allclose(fields["Ez"][..., 0], fields["Ez"][..., 1])
    np.testing.assert_allclose(fields["Ez"][..., 2], fields["Ez"][..., 1])


def test_dispersive_layered_scene():
    import tidy3d as td
    from beef import MaterialStack

    class LayeredStack(MaterialStack):
        def fdtdx_layers(self, w):
            return {"background": [(-np.inf, -0.5, 1.0)],
                    "extrusions": [((2, 0), -0.08, 0.08, self.core_index(w) ** 2)]}

    stack = LayeredStack()
    with pytest.raises(NotImplementedError, match="layered material stacks"):
        Tidy3DFDTDSolver(material_stack=stack, three_d=False)
    s = Tidy3DFDTDSolver(res=20, material_stack=stack, dispersive=True, output_monitor_centers=[0])
    scene = s.build_solve(_strip(), WL)
    assert isinstance(scene.medium, td.PoleResidue)
    assert isinstance(scene.structures[0].medium, td.Medium)
    assert isinstance(scene.structures[1].medium, td.PoleResidue)
    wls = np.linspace(WL[0], WL[-1], 9)
    for medium, index_at in ((scene.medium, stack.clad_index), (scene.structures[1].medium, stack.core_index)):
        indices = np.asarray([index_at(wl) for wl in wls])
        np.testing.assert_allclose(np.sqrt(medium.eps_model(td.C_0 / wls)), indices, atol=5e-4)
    assert s._effective_material_index(WL, WL[0], "si") == pytest.approx(stack.core_index(WL[0]), abs=5e-4)


def test_check_tidy3d_never_returns_the_key(monkeypatch, capsys):
    monkeypatch.setattr(tidy3d_solver, "_web", lambda: SimpleNamespace(
        account=lambda verbose=False: SimpleNamespace(credit=12.5, daily_free_simulation_counts=0)))
    out = tidy3d_solver.check_tidy3d(verbose=True)
    assert out["credit"] == 12.5 and "tidy3d_version" in out
    assert all("key" not in k or k == "api_key_found" for k in out)


@pytest.mark.slow
@pytest.mark.skipif(not os.environ.get("BEEF_TIDY3D"), reason="real tidy3d run: set BEEF_TIDY3D=1 (costs credits)")
def test_straight_strip_real_run():
    """Straight 0.5 x 0.16 um strip, res 20 (about 0.03 FlexCredits): |T| ~ 1, phase +beta L."""
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0, max_credits_per_run=0.5)
    T = s.solve_section(_strip(), WL, -1.0, 1.0, n_modes_in=1, n_modes_out=1)[:, 0, 0]
    assert np.all(np.abs(T) > 0.98)
    neff = s.section_mode_neff(_strip(), WL, -1.0, 1.0, 1)[:, 0]
    phase_expected = np.angle(np.exp(1j * 2 * np.pi * neff * 1.75 / WL))   # norm -> measure: 1.75 um
    assert np.max(np.abs(np.angle(T * np.exp(-1j * phase_expected)))) < 0.3


def test_solve_full_device_smatrix(fake):
    from beef import MMI, SOI_220
    geo = MMI(n_inputs=2, n_outputs=2, mm_length=6.0, mm_width=2.8, waveguide_width=0.45,
              taper_length=1.0, taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22)
    s = Tidy3DFDTDSolver(res=10, sim_width=5.0, sim_height=1.5, output_monitor_centers=[1.25, -1.25],
                         output_monitor_widths=[2.5, 2.5], material_stack=SOI_220)
    sim = s.build_solve(geo, WL, port="top")
    assert [m.name for m in sim.monitors] == ["norm", "out0", "out1"]
    assert sim.sources[0].center[1] == pytest.approx(geo.input_ys[-1])      # "top" input
    a_in = np.full((3, 1), 2.0 + 0j)
    fake.data = {"device_in1_m1": {"norm": _mode_data(a_in), "out0": _mode_data(np.full((3, 1), 1.0 + 0j)),
                                   "out1": _mode_data(np.full((3, 1), -1.0j), sign=-1.0)}}
    sm = s.solve(geo, WL, port="top")
    np.testing.assert_allclose(sm.coeff("out_0", in_mode=1, out_mode=1), 0.5)
    np.testing.assert_allclose(sm.coeff("out_1", in_mode=1, out_mode=1), 0.5j)   # gauge -1 undone
    assert s.tasks[0]["task_name"] == "device_in1_m1"


def _mode_data_dirs(plus, minus, sign=1.0):
    """Fake ModeData with separate "+" and "-" amplitudes [n_f, n_modes]."""
    md = _mode_data(plus, sign)
    md.amps = xr.DataArray(np.stack([np.asarray(plus, complex), np.asarray(minus, complex)]),
                           dims=("direction", "f", "mode_index"), coords={"direction": ["+", "-"]})
    return md


def test_multi_length_one_run_per_excited_mode(fake):
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0)
    g = _strip()
    norm = _mode_data(np.full((3, 1), 2.0 + 0j))
    m0 = _mode_data(np.full((3, 1), 1.0 + 1.0j))
    m1 = _mode_data(np.full((3, 1), -1.0j), sign=-1.0)          # gauge flips it back to +1j
    fake.data = {"multi_exc1": {"norm": norm, "mea0": m0, "mea1": m1}}
    T = s.solve_section_multi_length(g, WL, 0.0, [1.0, 1.5], n_modes=1)
    assert T.shape == (2, 3, 1, 1) and len(fake.started) == 1
    np.testing.assert_allclose(T[0, :, 0, 0], 0.5 + 0.5j)
    np.testing.assert_allclose(T[1, :, 0, 0], 0.5j)
    sim = fake.uploaded[0][2]
    xs = sorted(m.center[0] for m in sim.monitors if m.name.startswith("mea"))
    assert len(xs) == 2 and xs[1] - xs[0] == pytest.approx(0.5, abs=s.d)


def test_reflection_is_b_over_a_of_one_monitor(fake):
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0)
    g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=0.16)
    a = np.full((3, 1), 2.0 + 0j)
    b = np.full((3, 1), 0.2j)
    fake.data = {"reflection": {"refl": _mode_data_dirs(a, b)}}
    sm = s.solve_reflection(g, WL, extend_input_waveguide=True)
    np.testing.assert_allclose(sm.coeff("in", in_mode=1, out_mode=1), 0.1j)
    sim = fake.uploaded[0][2]
    assert [m.name for m in sim.monitors] == ["refl"] and sim.sources[0].direction == "+"


def test_section_mode_beta_uses_the_merged_run(fake, monkeypatch):
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0)
    g = _strip()
    neff = 2.2
    monkeypatch.setattr(Tidy3DFDTDSolver, "section_mode_neff",
                        lambda self, geo, wl, x0, x1, n, **kw: np.full((len(np.atleast_1d(wl)), n), neff))
    k0 = 2 * np.pi / np.asarray(WL)

    def multi(self, geo, wl, mid, lengths, n_modes, **kw):
        return np.stack([np.exp(1j * neff * k0 * L)[:, None, None] * np.ones((1, n_modes, n_modes))
                         for L in lengths])
    monkeypatch.setattr(Tidy3DFDTDSolver, "solve_section_multi_length", multi)
    beta = s.section_mode_beta(g, WL, -2.0, 2.0, 1)
    np.testing.assert_allclose(beta[:, 0], neff * k0, rtol=1e-6)


def test_mode_methods_cut_at_the_section_ends():
    """A mode window next to a taper (a hybrid chain's body interface) must not draw geometry past
    the window (it used to reach into the taper and fail, skipping the interface check)."""
    from beef import MMI, LumericalFDTDSolver, SOI_220
    geo = MMI(n_inputs=2, n_outputs=2, mm_length=28.0, mm_width=2.8, waveguide_width=0.45, taper_length=4.0,
              taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22, use_neighbor_aperture=True)
    for cls in (Tidy3DFDTDSolver, LumericalFDTDSolver):
        s = cls(res=20, sim_width=5.0, sim_height=1.5, material_stack=SOI_220)
        polys = s._cut_polygons(geo, -13.75, -13.25, {})
        xs = [x for p in polys[(2, 0)] for x, _ in p]
        assert min(xs) < -13.75 - s.dpml and max(xs) > -13.25 + s.dpml      # extruded through the PML
        ys = sorted({round(y, 6) for p in polys[(2, 0)] for _, y in p})
        assert ys == [-1.4, 1.4]                                            # the body's cross-section only


def _mode_data_y(amps_plus, sign=1.0):
    """Fake ModeData on a y-normal plane: dominant Ex (fields [x, 1, z, f, mode])."""
    a = np.asarray(amps_plus, complex)
    n_f, n_m = a.shape
    amps = xr.DataArray(np.stack([a, a]), dims=("direction", "f", "mode_index"), coords={"direction": ["+", "-"]})
    x = np.linspace(-1, 1, 9)
    z = np.linspace(-0.5, 0.5, 5)
    bump = np.exp(-(x[:, None] ** 2) / 0.1 - (z[None, :] ** 2) / 0.05)
    Ex = np.broadcast_to(sign * bump[:, None, :, None, None], (9, 1, 5, n_f, n_m)).astype(complex)
    dims = ("x", "y", "z", "f", "mode_index")
    return SimpleNamespace(amps=amps, Ex=xr.DataArray(Ex, dims=dims), Ez=xr.DataArray(0.01 * Ex, dims=dims),
                           Ey=xr.DataArray(np.zeros_like(Ex), dims=dims))


def test_y_normal_measure_port(fake):
    from beef.solvers.fdtd import PortSpec
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0)
    norm = _mode_data(np.full((3, 1), 2.0 + 0j))
    mea = _mode_data_y(np.full((3, 1), -0.6j), sign=-1.0)          # sign-flipped mode: gauge undoes it
    fake.data = {"ports_exc1": {"norm": norm, "mea": mea}}
    T = s.solve_section(_strip(), WL, -1.0, 1.0, n_modes_in=1, n_modes_out=1, y0=-1.5, y1=1.5,
                        measure_port=PortSpec(axis="y", sign=1, center=0.0, width=1.0))
    np.testing.assert_allclose(T[:, 0, 0], 0.3j)
    sim = fake.uploaded[0][2]
    mon = [m for m in sim.monitors if m.name == "mea"][0]
    assert mon.size[1] == 0 and mon.size[0] == pytest.approx(1.0)              # y-normal, 1 um wide
    assert mon.center[1] == pytest.approx(1.5 - s.monitor_margin)             # monitor_margin inside y1
    assert sim.size[1] == pytest.approx(3.0) and sim.center[1] == pytest.approx(0.0)


def test_y_ports_need_y_bounds():
    from beef.solvers.fdtd import PortSpec
    with pytest.raises(ValueError, match="y0 and y1"):
        Tidy3DFDTDSolver().solve_section(_strip(), WL, -1.0, 1.0,
                                         measure_port=PortSpec(axis="y", sign=1, center=0.0, width=1.0))


def test_symmetry_planes_on_the_simulation():
    s = Tidy3DFDTDSolver(res=20, sim_width=3.0, sim_height=2.0, y_symmetry="anti-symmetric", z_symmetry="symmetric")
    lay = s._port_layout(s.section_layout(_strip(), -1.0, 1.0, 1, 1), None, [], 1, 1)
    sim, _ = s._build(_strip(), WL, -1.0, 1.0, 0.0, 0.0, lay, [], 1, lay.n_measure, {})
    assert tuple(sim.symmetry) == (0, -1, 1)
    with pytest.raises(ValueError, match="centred on y = 0"):
        s._symmetry(y_bounds=(-1.0, 2.0))


def test_mode_subpixel_sets_tidy3d_config_explicitly(monkeypatch):
    from tidy3d.config import config
    seen = []
    for flag in (False, True):
        s = Tidy3DFDTDSolver(res=20, mode_subpixel=flag)
        if flag:
            monkeypatch.setitem(__import__("sys").modules, "tidy3d_extras", SimpleNamespace())
        prev = config.simulation.use_local_subpixel
        with s._local_subpixel():
            seen.append(config.simulation.use_local_subpixel)
        assert config.simulation.use_local_subpixel == prev                     # restored
    assert seen == [False, True]
