"""LumericalFDTDSolver: scene construction and T assembly against a fake lumapi (no license
needed), plus a real straight-waveguide check that runs only where Lumerical is licensed
(BEEF_LUMERICAL=1, with --runslow)."""
import os

import numpy as np
import pytest

from beef.geometry.uniform import UniformCrossSection
from beef.materials.stack import SOI_160
from beef.solvers import lumerical_solver as L
from beef.solvers.lumerical_solver import LumericalFDTDSolver

UM = 1e-6


class FakeFDTD:
    """Records every scene call; returns expansion results for the monitors it was asked for."""

    instances = []

    def __init__(self, hide=True):
        self.calls, self.named, self.objects, self.resources, self.global_mon = [], {}, {}, {}, {}
        self.materials, self.closed, self.runs = {}, False, 0
        FakeFDTD.instances.append(self)

    def __getattr__(self, name):            # add* objects
        if name.startswith("add"):
            def add(*args, **kw):
                self.calls.append((name, args, kw))
                key = kw.get("name", "FDTD" if name == "addfdtd" else None)
                if key:
                    self.objects[key] = (name, kw)
                if name == "addmaterial":
                    return f"mat{len(self.materials)}"
                return None
            return add
        raise AttributeError(name)

    def setnamed(self, obj, prop, val):
        # 2025 R1: the mode source has only the singular property (LAB_PC probe)
        if obj == "source" and prop == "selected mode numbers":
            raise RuntimeError("in setnamed, the requested property 'selected mode numbers'  was not found")
        self.named[(obj, prop)] = val

    def getnamed(self, obj, prop):
        return self.named.get((obj, prop))

    def setmaterial(self, m, prop, val):
        if prop == "name":
            # as Lumerical: names are unique in the session's material database, which deleteall()
            # does not clear
            if val in self.materials:
                raise RuntimeError(f"The material name, {val}, already exists.")
            self.materials[val] = {}
        else:
            self.materials.setdefault(m, {})[prop] = val     # database materials pre-exist

    def materialexists(self, name):
        return name in self.materials

    def copymaterial(self, name):
        new = f"{name}_1"
        self.materials[new] = {}
        return new

    def deletematerial(self, name):
        del self.materials[name]

    def setresource(self, *a):
        self.resources[a[:-1]] = a[-1]

    def getresource(self, *a):
        return self.resources.get(a, "GPU")         # LAB_PC's per-user default

    def setglobalmonitor(self, prop, val):
        self.global_mon[prop] = val

    def setglobalsource(self, prop, val):
        self.global_src = getattr(self, "global_src", {})
        self.global_src[prop] = val

    def load(self, path):              # run_mode="engine": the engine ran, results come back
        self.loaded = path
        self.runs += 1

    def setexpansion(self, label, dft):
        self.calls.append(("setexpansion", (label, dft), {}))

    def switchtolayout(self):
        pass

    def deleteall(self):
        self.objects = {}

    def save(self, path):
        self.saved = path

    def run(self):
        self.runs += 1

    def updatesourcemode(self, m):
        self.mode = int(m)

    def getresult(self, name, what):
        if name == "source":
            if what == "neff":
                return {"neff": np.array([[2.3 if self.mode == 1 else 1.8]])}
            y = np.linspace(-1.0, 1.0, 21) * UM
            z = np.linspace(-0.5, 0.5, 11) * UM
            Y, Z = np.meshgrid(y / UM, z / UM, indexing="ij")
            prof = np.exp(-(Y / 0.3) ** 2 - (Z / 0.1) ** 2) * (Y if self.mode == 2 else 1.0)
            E = np.zeros((1, 21, 11, 1, 3), complex)
            E[0, :, :, 0, 1] = prof
            return {"x": np.array([0.0]), "y": y, "z": z, "E": E, "H": 0.5 * E}
        # wavelengths descending (Lumerical samples in frequency); a = per-monitor phase ramp
        wmin, wmax = self.global_mon["minimum wavelength"], self.global_mon["maximum wavelength"]
        n = self.global_mon["frequency points"]
        lam = np.linspace(wmax, wmin, n)
        modes = np.atleast_1d(self.named.get((name, "selected mode numbers"), [1])).astype(int)
        x = self.objects[name][1]["x"]
        amp = np.array([[1.0 if m == 1 else 0.1 * m for m in modes]])
        k = 2 * np.pi * 2.3 / lam[:, None]
        a = np.exp(1j * k * x) * amp                   # forward wave: phase grows along +x
        b = 0.5 * np.exp(-1j * k * x) * amp            # backward wave: phase grows along -x
        # as Lumerical: a / b are relative to the source mode's normalization; N = the mode's
        # power for unit a; T = |a|^2 N / sourcepower; the result's P is the NET monitor power
        # (T_total x sourcepower), here deliberately != sourcepower
        N = np.array([[getattr(self, "mode_norm", {}).get(m, 1.0) for m in modes]]) * self.SOURCE_POWER
        res = {"a": a, "b": b, "lambda": lam[:, None],
               "T_forward": np.abs(a) ** 2 * N / self.SOURCE_POWER,
               "T_backward": -np.abs(b) ** 2 * N / self.SOURCE_POWER}
        if not getattr(self, "old_results", False):
            res.update(N=N * np.ones(a.shape), P=np.full(a.shape, 0.7 * self.SOURCE_POWER))
        return res

    SOURCE_POWER = 2e-16

    def sourcepower(self, freq):
        return np.full(np.size(freq), self.SOURCE_POWER)

    def close(self):
        self.closed = True


@pytest.fixture
def fake(monkeypatch):
    """Fake lumapi. The engine subprocess is stubbed too: run_mode="auto" resolves to "engine"
    for CPU on Windows, which must never launch a real engine on a file the fake never wrote."""
    import subprocess
    FakeFDTD.instances = []
    mod = type("lumapi", (), {"FDTD": FakeFDTD, "MODE": FakeFDTD})
    monkeypatch.setattr(L, "load_lumapi", lambda d=None: mod)
    monkeypatch.setattr(L, "find_engine", lambda d=None: "/fake/bin/fdtd-engine")
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0, "", ""))
    return FakeFDTD


def _strip(length=2.0):
    return UniformCrossSection([(0.0, 0.5)], length=length, waveguide_height=0.16)


def test_rejects_unsupported_options():
    for kw in (dict(three_d=False, backend="gpu"), dict(dispersion_samples=1), dict(mesh="x"), dict(backend="tpu"),
               dict(source_margin=0.0)):
        with pytest.raises((ValueError, NotImplementedError)):
            LumericalFDTDSolver(**kw)


@pytest.mark.parametrize("varfdtd", [False, True])
def test_planar_multi_length_scene(fake, varfdtd):
    ref = (0., 0.) if varfdtd else None
    s = LumericalFDTDSolver(three_d=False, varfdtd_reference=ref, run_mode="api")
    t = s.solve_section_multi_length(_strip(4.0), [1.5, 1.55, 1.6], 0., [1., 2.], 1)
    f = fake.instances[0]
    assert t.shape == (2, 3, 1, 1) and f.runs == 1
    assert f.objects["norm_dft"][1]["monitor_type"] == "Linear Y"
    assert "z_span" not in f.objects["source"][1]
    if varfdtd:
        assert f.objects["source"][0] == "addmodesource"
        assert f.named[("varFDTD", "x0")] == pytest.approx(0.)
        assert f.named[("source", "mode selection")] == "fundamental mode"
        assert f.named[("norm", "mode selection")] == "fundamental mode"
        assert f.saved.endswith(".lms")
    else:
        assert f.objects["FDTD"][1]["dimension"] == "2D"
        assert f.objects["norm"][1]["monitor_type"] == "2D X-normal"
        assert f.saved.endswith(".fsp")


def test_varfdtd_section_mode_queries_require_propagation():
    s = LumericalFDTDSolver(three_d=False, varfdtd_reference=(0., 0.))
    strip = _strip()
    with pytest.raises(NotImplementedError, match="solve_section_multi_length"):
        s.section_mode_neff(strip, [1.55], -1., 1., 1)
    with pytest.raises(NotImplementedError, match="solve_section_multi_length"):
        s.section_mode_beta(strip, [1.55], -1., 1., 1)
    with pytest.raises(NotImplementedError, match="mode fields"):
        s.section_mode_fields(strip, 1.55, -1., 1., 1, [0.], [0.])


def test_varfdtd_rebuilds_monitor_band_in_one_session(fake):
    class ReusedMODE(fake):
        def setglobalmonitor(self, prop, val):
            if prop in ("minimum wavelength", "maximum wavelength") and self.global_mon.get("frequency points") == 1:
                raise RuntimeError(f"inactive property: {prop}")
            super().setglobalmonitor(prop, val)

    solver = LumericalFDTDSolver(three_d=False, varfdtd_reference=(0., 0.), run_mode="api")
    geometry = _strip(4.)
    layout = solver.section_layout(geometry, -1., 1.)
    session = ReusedMODE()
    for wavelengths in ([1.55], [1.57], [1.50, 1.55, 1.60], [1.53]):
        session.switchtolayout()
        session.deleteall()
        solver._build(session, geometry, wavelengths, -1., 1., 0., 0., layout, [], 1, 1, {})
        actual = session.getresult("norm", "expansion for norm")["lambda"].ravel()
        np.testing.assert_allclose(actual[::-1] / UM, wavelengths)


def test_varfdtd_rejects_staircase_mesh_request():
    with pytest.raises(ValueError, match="conformal=False"):
        LumericalFDTDSolver(three_d=False, varfdtd_reference=(0., 0.), conformal=False)


def test_local_mesh_override(fake):
    box = L.LumericalMeshOverride((-1, -.3, -.2), (0, .3, .2), (.015, None, .01))
    with pytest.raises(ValueError, match="mesh='auto'"):
        LumericalFDTDSolver(mesh_overrides=[box])
    s = LumericalFDTDSolver(mesh="auto", mesh_overrides=[box])
    s.solve_section(_strip(), [1.55], -1., 1.)
    f = fake.instances[0]
    assert f.objects["beef_mesh0"][1]["x"] == pytest.approx(-.5 * UM)
    assert f.named[("beef_mesh0", "dx")] == pytest.approx(.015 * UM)
    assert f.named[("beef_mesh0", "override y mesh")] is False
    assert f.named[("beef_mesh0", "dz")] == pytest.approx(.01 * UM)
    assert s._version_key() != LumericalFDTDSolver(mesh="auto")._version_key()


def test_scene_uniform_mesh_materials_ports(fake):
    s = LumericalFDTDSolver(res=40, sim_width=3.0, sim_height=2.0, dpml=0.5, material_stack=SOI_160,
                            license="1055@server")
    wl = np.linspace(1.50, 1.60, 5)
    T = s.solve_section(_strip(), wl, -1.0, 1.0, n_modes_in=1, n_modes_out=2, stub_left=0.5, stub_right=0.5)
    f = fake.instances[0]
    assert f.closed and f.runs == 1 and T.shape == (5, 2, 1)
    # uniform cubic mesh at 1/res, conformal edges, PML layers from dpml
    assert f.named[("FDTD", "mesh type")] == "uniform"
    for a in ("dx", "dy", "dz"):
        assert f.named[("FDTD", a)] == pytest.approx(UM / 40)
    assert f.named[("FDTD", "mesh refinement")] == "conformal variant 0"
    assert f.named[("FDTD", "pml layers")] == 20
    # frozen band-mean indices: core polygon material and the background index
    n_core = SOI_160.core_index(1.55)
    assert any(abs(m["Refractive Index"] - n_core) < 1e-9 for m in f.materials.values())
    assert f.objects["FDTD"][1]["background_index"] == pytest.approx(SOI_160.clad_index(1.55))
    wg = f.objects["wg0"][1]
    assert wg["z_span"] == pytest.approx(0.16 * UM) and wg["z"] == pytest.approx(0)
    # planes from the shared layout (excited from the left, n_in < n_out)
    lay = s.section_layout(_strip(), -1.0, 1.0, 1, 2, 0.5, 0.5)
    lo = -1.5
    assert f.objects["norm"][1]["x"] == pytest.approx((lo + lay.norm_x) * UM)
    assert f.objects["mea"][1]["x"] == pytest.approx((lo + lay.mea_x) * UM)
    assert f.objects["source"][1]["x"] < f.objects["norm"][1]["x"]
    assert f.named[("source", "mode selection")] == "user select"
    assert f.named[("source", "selected mode number")] == 1
    np.testing.assert_array_equal(f.named[("mea", "selected mode numbers")], [1, 2])
    assert os.environ.get("LM_LICENSE_FILE")


def test_T_is_ratio_in_callers_wavelength_order(fake):
    """T = a_mea / a_norm per mode, in the caller's (ascending) order although the monitor
    returns descending wavelengths."""
    s = LumericalFDTDSolver(res=25)
    wl = np.linspace(1.50, 1.60, 3)
    T = s.solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5)
    f = fake.instances[0]
    xn, xm = f.objects["norm"][1]["x"], f.objects["mea"][1]["x"]
    expect = np.exp(1j * 2 * np.pi * 2.3 * (xm - xn) / (wl * UM))
    np.testing.assert_allclose(T[:, 0, 0], expect, rtol=1e-9)
    np.testing.assert_allclose(T[:, 1, 0], 0.2 * expect, rtol=1e-9)


def test_gpu_backend_and_staircase(fake):
    s = LumericalFDTDSolver(res=25, backend="gpu", conformal=False)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    f = fake.instances[0]
    assert ("FDTD", "express mode") not in f.named           # obsolete in 2025 R1
    assert f.named[("FDTD", "mesh refinement")] == "staircase"
    assert f.named[("source", "override global source settings")] is False
    lo, hi = f.global_src["wavelength start"], f.global_src["wavelength stop"]
    assert lo < 1.55 * UM < hi                              # the band covers the wavelength


def test_cpu_sets_device_and_restores_user_default(fake, monkeypatch):
    """CPU is set explicitly (a user default may be GPU), and the previous device type is
    restored when the session ends."""
    seen = []
    orig = FakeFDTD.setresource
    monkeypatch.setattr(FakeFDTD, "setresource", lambda self, *a: (seen.append(a), orig(self, *a)))
    LumericalFDTDSolver(res=25, run_mode="api").solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    devs = [a[-1] for a in seen if a[2] == "device type"]
    assert devs == ["CPU", "GPU"]


@pytest.mark.parametrize("varfdtd", [False, True])
def test_engine_run_mode_runs_subprocess_and_loads(fake, monkeypatch, tmp_path, varfdtd):
    import subprocess
    cmds = []
    monkeypatch.setattr(L, "find_engine",
                        lambda d=None, *, varfdtd=False: "/x/bin/varfdtd-engine" if varfdtd else "/x/bin/fdtd-engine")
    monkeypatch.setattr(subprocess, "run",
                        lambda cmd, **kw: (cmds.append(cmd), subprocess.CompletedProcess(cmd, 0, "", ""))[1])
    s = LumericalFDTDSolver(res=25, run_mode="engine", threads=6, keep_fsp=str(tmp_path),
                            three_d=not varfdtd, varfdtd_reference=(0., 0.) if varfdtd else None)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1 if varfdtd else 2, 0.5, 0.5)
    f = fake.instances[0]
    extension, engine = ("lms", "varfdtd-engine") if varfdtd else ("fsp", "fdtd-engine")
    assert f.runs == 1 and f.loaded == str(tmp_path / f"section_exc1.{extension}")
    assert cmds == [[f"/x/bin/{engine}", "-t", "6", f.loaded]]


def test_reverse_section_fills_transposed_entries(fake):
    """n_in = n_out: excited from the right, read backward (b), stored T[:, k, m]."""
    s = LumericalFDTDSolver(res=25)
    T = s.solve_section(_strip(), [1.55], -1.0, 1.0, 2, 2, 0.5, 0.5)
    f = fake.instances[0]
    assert f.runs == 2 and f.objects["source"][1]["direction"] == "Backward"
    assert T.shape == (1, 2, 2) and np.all(np.isfinite(T))


def test_layered_stack_draws_each_layer_at_its_height(fake):
    class TwoLayer(type(SOI_160)):
        def __init__(self):
            super().__init__(wg_height=0.16, sz=2.0, dispersive=False)

        def fdtdx_layers(self, wl):
            e = self.core_index(wl) ** 2
            return {"background": [], "extrusions": [((2, 0), -0.08, 0.08, e), ((7, 0), 0.08, 0.155, e)]}

    class Geo:
        def __init__(self):
            self.base = _strip()

        def __getattr__(self, k):
            return getattr(self.base, k)

        def section_gds(self, *a, **kw):
            g = self.base.section_gds(*a, **kw)
            return {**g, (7, 0): g[(2, 0)]}

    s = LumericalFDTDSolver(res=25, material_stack=TwoLayer())
    s.solve_section(Geo(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    f = fake.instances[0]
    spans = sorted((round(o[1]["z"] / UM, 4), round(o[1]["z_span"] / UM, 4))
                   for k, o in f.objects.items() if k.startswith("wg"))
    assert spans == [(0.0, 0.16), (0.1175, 0.075)]


def test_cache_config_has_no_license_or_paths(fake, tmp_path):
    """Per-user settings (license server, install path, fsp folder, threads) stay out of the
    cache config and do not split the cache."""
    import json
    wl = [1.55]
    a = LumericalFDTDSolver(res=25, license="1055@private.host", lumerical_dir="/secret/v251/Lumerical",
                            threads=4, keep_fsp=str(tmp_path / "f"))
    a.solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5, save_dir=str(tmp_path / "c"))
    text = "".join(p.read_text() for p in (tmp_path / "c").rglob("*.json"))
    assert text and "private.host" not in text and "secret" not in text and "threads" not in text
    b = LumericalFDTDSolver(res=25)                          # other user, own license setup
    T = b.solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5, save_dir=str(tmp_path / "c"),
                        cache_only=True)
    assert T.shape == (1, 2, 1)
    assert len(fake.instances) == 1                          # served from the cache


def test_uneven_wavelengths_rejected(fake):
    with pytest.raises(ValueError, match="evenly spaced"):
        LumericalFDTDSolver(res=25).solve_section(_strip(), [1.50, 1.52, 1.60], -1.0, 1.0, 1, 2)


@pytest.mark.slow
@pytest.mark.skipif(os.environ.get("BEEF_LUMERICAL") != "1", reason="needs a Lumerical install + license")
def test_straight_waveguide_against_mode_index():
    """Real run: |T| ~ 1, and the phase grows as +beta L (BEEF's convention) between two
    section lengths 5 cells apart (a phase step well under pi, so the sign is unambiguous);
    the slope n_eff must be close to a Si strip's ~2.1-2.2."""
    s = LumericalFDTDSolver(res=25, sim_width=2.5, sim_height=1.6,
                            license=os.environ.get("BEEF_LUMERICAL_LICENSE"))
    wl = np.array([1.55])
    T = []
    for length in (2.0, 2.2):                            # 50 and 55 cells at res 25
        T.append(s.solve_section(_strip(length), wl, -length / 2, length / 2, 1, 2, 0.5, 0.5)[0, 0, 0])
    assert abs(T[0]) == pytest.approx(1.0, abs=0.02) and abs(T[1]) == pytest.approx(1.0, abs=0.02)
    n = np.angle(T[1] / T[0]) / (2 * np.pi * 0.2) * 1.55
    assert n > 0, "Lumerical ratio follows exp(-i beta L): set CONJUGATE = True"
    assert 1.9 < n < 2.5


@pytest.mark.slow
@pytest.mark.skipif(os.environ.get("BEEF_LUMERICAL") != "1", reason="needs a Lumerical install + license")
@pytest.mark.parametrize("varfdtd", [False, True])
def test_real_planar_strip(varfdtd):
    from beef.materials.stack import SOI_220

    if varfdtd and os.environ.get("BEEF_VARFDTD") != "1":
        pytest.skip("needs a MODE license")
    reference = (0.0, 0.0) if varfdtd else None
    s = LumericalFDTDSolver(res=40, three_d=False, varfdtd_reference=reference, material_stack=SOI_220,
                            output_monitor_centers=[0.],
                            license=os.environ.get("BEEF_LUMERICAL_LICENSE"))
    g = UniformCrossSection([(0., .5)], length=4., waveguide_height=.22)
    t = s.solve_section_multi_length(g, [1.55], 0., [.8, 1.0], 1, monitor_size=3.0)[:, 0, 0, 0]
    np.testing.assert_allclose(abs(t) ** 2, 1.0, atol=.02)
    assert np.angle(t[1] / t[0]) > 0
    np.testing.assert_allclose(s.solve(g, [1.55]).total_power(), 1.0, atol=.02)
    reflected = s.solve_reflection(g, [1.55], extend_input_waveguide=True)
    assert np.max(reflected.total_power()) < .001


def test_dispersive_sampled_materials(fake):
    """dispersive=True: core and cladding become "Sampled 3D data" materials holding eps at the
    padded sample wavelengths, and the cladding is an explicit block drawn first."""
    s = LumericalFDTDSolver(res=25, dispersive=True, dispersion_samples=5)
    wl = np.linspace(1.50, 1.60, 3)
    s.solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5)
    f = fake.instances[0]
    adds = [c for c in f.calls if c[0] == "addmaterial"]
    assert [a[1][0] for a in adds] == ["Sampled 3D data", "Sampled 3D data"]
    lam = s._sample_wavelengths(wl)
    assert lam[0] == pytest.approx(1.49) and lam[-1] == pytest.approx(1.61) and len(lam) == 5
    core = SOI_160.core_index
    data = [m["sampled 3d data"] for m in f.materials.values()]
    want = np.array([core(w) ** 2 for w in lam])
    assert any(np.allclose(np.real(d[:, 1]), want) for d in data)
    assert all(np.allclose(np.real(d[:, 0]), 299792458.0 / (lam * UM)) for d in data)
    names = [c[2].get("name") for c in f.calls if c[0] in ("addrect", "addpoly")]
    assert names[0] == "clad" and "wg0" in names


def test_dispersive_changes_cache_key(fake, tmp_path):
    wl = [1.55]
    LumericalFDTDSolver(res=25).solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5, save_dir=str(tmp_path))
    with pytest.raises(Exception):
        LumericalFDTDSolver(res=25, dispersive=True).solve_section(
            _strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5, save_dir=str(tmp_path), cache_only=True)


def test_section_mode_neff_and_fields(fake):
    s = LumericalFDTDSolver(res=25)
    n = s.section_mode_neff(_strip(), [1.50, 1.55], -1.0, 1.0, 2)
    np.testing.assert_allclose(n, [[2.3, 1.8], [2.3, 1.8]])
    f = fake.instances[0]
    assert f.objects["source"][1]["x"] == pytest.approx(0.0)
    assert f.named[("source", "override global source settings")] is True
    yg, zg = np.linspace(-0.5, 0.5, 5), np.array([0.0])
    out = s.section_mode_fields(_strip(), 1.55, -1.0, 1.0, 2, yg, zg)
    assert out["neff"].tolist() == [2.3, 1.8] and out["Ey"].shape == (2, 5, 1)
    np.testing.assert_allclose(out["Ey"][0, :, 0].real, np.exp(-(yg / 0.3) ** 2), rtol=0.05, atol=0.01)
    assert abs(out["Ey"][1, 2, 0]) < 1e-9                 # mode 2 odd in y
    np.testing.assert_allclose(out["Hy"], 0.5 * out["Ey"])
    assert not np.any(out["Ex"])


def test_section_mode_beta_from_length_fit(fake):
    """beta from the phase-vs-length fit of solve_section, seeded by the mode solver: the fake
    monitors carry exp(i 2 pi 2.3 x / lambda), so beta = 2 pi 2.3 / lambda."""
    s = LumericalFDTDSolver(res=25)
    wl = np.array([1.50, 1.55, 1.60])
    beta = s.section_mode_beta(_strip(8.0), wl, -4.0, 4.0, 1)
    np.testing.assert_allclose(beta[:, 0], 2 * np.pi * 2.3 / wl, rtol=1e-6)


@pytest.mark.parametrize("platform,display,expect", [("win32", None, None), ("linux", None, "offscreen"),
                                                     ("linux", ":0", None), ("darwin", None, None)])
def test_qt_offscreen_only_on_headless_linux(fake, monkeypatch, platform, display, expect):
    """offscreen breaks lumapi's messaging on Windows ("appOpen error: Failed to start
    messaging"); it is only for Linux nodes without a display."""
    monkeypatch.setattr(L.sys, "platform", platform)
    monkeypatch.delenv("QT_QPA_PLATFORM", raising=False)
    monkeypatch.delenv("DISPLAY", raising=False)
    if display:
        monkeypatch.setenv("DISPLAY", display)
    LumericalFDTDSolver(res=25, run_mode="api").solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    assert os.environ.get("QT_QPA_PLATFORM") == expect


def test_session_restores_threads_too(fake, monkeypatch):
    seen = []
    orig = FakeFDTD.setresource
    monkeypatch.setattr(FakeFDTD, "setresource", lambda self, *a: (seen.append(a), orig(self, *a)))
    monkeypatch.setattr(FakeFDTD, "getresource", lambda self, *a: {"device type": "GPU", "threads": 1}[a[2]])
    LumericalFDTDSolver(res=25, threads=6, run_mode="api").solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    th = [a[-1] for a in seen if a[2] == "threads"]
    assert th == [6, 1]


def test_multi_length_one_run_per_mode_planes_at_merged_positions(fake):
    from beef.solvers.fdtd import merged_mea_positions
    s = LumericalFDTDSolver(res=25)
    wl = np.array([1.50, 1.55, 1.60])
    lengths = [1.0, 2.0, 3.0]
    T = s.solve_section_multi_length(_strip(4.0), wl, 0.0, lengths, 1)
    f = fake.instances[0]
    assert T.shape == (3, 3, 1, 1) and f.runs == 1
    xn = f.objects["norm"][1]["x"]
    lay = s.section_layout(_strip(4.0), -1.5, 1.5, 1, 1, 0.0, 0.0)
    pos = merged_mea_positions(lay, lengths)
    for i in range(3):
        xm = f.objects[f"mea{i}"][1]["x"]
        assert xm == pytest.approx((-1.5 + pos[i]) * UM)
        np.testing.assert_allclose(T[i, :, 0, 0], np.exp(1j * 2 * np.pi * 2.3 * abs(xm - xn) / (wl * UM)),
                                   rtol=1e-9)


def test_beta_merged_path_single_run(fake):
    s = LumericalFDTDSolver(res=25)
    wl = np.array([1.50, 1.55, 1.60])
    beta = s.section_mode_beta(_strip(8.0), wl, -4.0, 4.0, 1)
    np.testing.assert_allclose(beta[:, 0], 2 * np.pi * 2.3 / wl, rtol=1e-6)
    assert sum(i.runs for i in fake.instances) == 1          # one merged run (+ a mode-solve session)


def test_solve_reflection(fake):
    """r = b / a at the monitor, downstream of the forward source; the fake's b carries
    0.5 exp(-i k x) against a's exp(+i k x), so r = 0.5 exp(-2 i k x_mon)."""
    s = LumericalFDTDSolver(res=25)
    wl = np.array([1.50, 1.55, 1.60])
    sm = s.solve_reflection(_strip(2.0), wl, extend_input_waveguide=True)
    f = fake.instances[0]
    assert f.runs == 1 and f.objects["source"][1]["direction"] == "Forward"
    xm = f.objects["refl"][1]["x"]
    assert xm > f.objects["source"][1]["x"]
    r = sm._data[("in", 1, 1)]
    np.testing.assert_allclose(r, 0.5 * np.exp(-2j * 2 * np.pi * 2.3 * xm / (wl * UM)), rtol=1e-9)


def test_beta_lengths_are_whole_cells_and_source_gap(fake, monkeypatch):
    """Monitors may snap to the mesh, so section_mode_beta's lengths are whole cells (exact
    plane spacing), and the source sits SOURCE_GAP_CELLS upstream of the norm plane."""
    s = LumericalFDTDSolver(res=25)
    seen = {}
    orig = s.solve_section_multi_length

    def spy(geometry, wavelengths, mid, lengths, *a, **kw):
        seen["lengths"] = list(lengths)
        return orig(geometry, wavelengths, mid, lengths, *a, **kw)
    monkeypatch.setattr(s, "solve_section_multi_length", spy)
    s.section_mode_beta(_strip(8.0), np.array([1.50, 1.55, 1.60]), -4.0, 4.0, 1)
    cells = np.array(seen["lengths"]) / s.d
    np.testing.assert_allclose(cells, np.round(cells), atol=1e-9)
    f = fake.instances[-1]
    gap = abs(f.objects["source"][1]["x"] - f.objects["norm"][1]["x"]) / UM
    assert gap == pytest.approx(LumericalFDTDSolver.SOURCE_GAP_CELLS * s.d)
    # the region is a whole number of cells from the section start, so whole-cell lengths put
    # every measure plane on a mesh line
    fx = f.objects["FDTD"][1]
    x_min = fx["x_min"] / UM
    for k in ("mea0", "mea1", "mea2"):
        off = (f.objects[k][1]["x"] / UM - x_min) / s.d
        assert off == pytest.approx(round(off), abs=1e-6)
    span = (fx["x_max"] - fx["x_min"]) / UM / s.d
    assert span == pytest.approx(round(span), abs=1e-6)
    assert fx["y_span"] / UM / s.d == pytest.approx(round(fx["y_span"] / UM / s.d), abs=1e-6)


def test_angled_slices_join_abutting_polygons(fake):
    pytest.importorskip("gdstk")
    from shapely import Point, Polygon, box, union_all
    from beef.materials.stack import MaterialStack

    s = LumericalFDTDSolver(material_stack=MaterialStack(.22, 2., sidewall_angle=65))
    guide = box(2., -.25, 3., .25)

    def slices(*pieces):
        f = fake()
        polygons = [list(piece.exterior.coords) for piece in (*pieces, guide)]
        s._scene(f, None, [1.55], -1., 3., 0., 0., {}, polys={(2, 0): polygons})
        by_height = {}
        for kind, props in f.objects.values():
            if kind == "addpoly":
                by_height.setdefault(props["z"], []).append(Polygon(props["vertices"] / UM))
        return {z: union_all(outlines) for z, outlines in by_height.items()}

    split = slices(box(-1., -.25, 0., .25), box(0., -.25, 1., .25))
    joined = slices(box(-1., -.25, 1., .25))
    assert len(split) > 1 and split.keys() == joined.keys()
    for z, section in split.items():
        assert section.covers(Point(0., 0.))
        assert len(section.geoms) == 2
        assert section.symmetric_difference(joined[z]).area < 1e-10
    assert "sidewall_geometry" in s._version_key()
    assert "sidewall_geometry" not in LumericalFDTDSolver()._version_key()


def test_angled_mmi_taper_joins(fake):
    pytest.importorskip("gdstk")
    from shapely import Point, Polygon, union_all
    from beef import MMI
    from beef.materials.stack import MaterialStack

    mmi = MMI(2, 2, mm_length=28., mm_width=2.8, waveguide_width=.45, taper_length=4.,
              taper_width=1.3, waveguide_offset=1.5, waveguide_height=.22, use_neighbor_aperture=True)
    s = LumericalFDTDSolver(res=20, sim_width=5., sim_height=1.5, run_mode="api",
                            material_stack=MaterialStack(.22, 2., sidewall_angle=65),
                            output_monitor_centers=list(mmi.output_ys))
    s.solve(mmi, [1.55])
    by_height = {}
    for kind, props in fake.instances[0].objects.values():
        if kind == "addpoly":
            by_height.setdefault(props["z"], []).append(Polygon(props["vertices"] / UM).buffer(0))
    assert len(by_height) > 1
    for polygons in by_height.values():
        section = union_all(polygons)
        assert all(section.covers(Point(x, y)) for x in (-18, -14, 14, 18) for y in (-.75, .75))


def test_solve_full_device_mmi(fake):
    """solve(): source + norm at the input port, one expansion plane per output port at
    +half - monitor_margin; entries a_out / a_norm per (port, mode)."""
    from beef import MMI
    mmi = MMI(n_inputs=1, n_outputs=2, mm_length=4.5, mm_width=2.0, waveguide_width=0.35,
              taper_length=1.0, taper_width=0.8, waveguide_offset=1.0, waveguide_height=0.16)
    s = LumericalFDTDSolver(res=25, sim_width=5.0, sim_height=1.5, num_output_modes=2,
                            output_monitor_centers=list(mmi.output_ys))
    wl = np.array([1.26, 1.31, 1.36])
    sm = s.solve(mmi, wl)
    f = fake.instances[0]
    half = mmi.total_length / 2 + s.waveguide_length
    xn, x0 = f.objects["norm"][1]["x"] / UM, f.objects["out0"][1]["x"] / UM
    assert xn == pytest.approx(-half + s.monitor_margin) and x0 == pytest.approx(half - s.monitor_margin)
    assert f.objects["source"][1]["x"] / UM == pytest.approx(xn - LumericalFDTDSolver.SOURCE_GAP_CELLS * s.d)
    assert f.objects["out1"][1]["y"] / UM == pytest.approx(mmi.output_ys[1])
    fx = f.objects["FDTD"][1]
    assert fx["x_min"] / UM == pytest.approx(-half)
    assert half - 1e-9 <= fx["x_max"] / UM < half + s.d                 # rounded up to whole cells
    n = (fx["x_max"] - fx["x_min"]) / UM / s.d
    assert n == pytest.approx(round(n), abs=1e-6)
    expect = np.exp(1j * 2 * np.pi * 2.3 * (x0 - xn) / wl)
    np.testing.assert_allclose(sm._data[("out_0", 1, 1)], expect, rtol=1e-9)
    np.testing.assert_allclose(sm._data[("out_1", 1, 2)], 0.2 * expect, rtol=1e-9)
    assert f.runs == 1


def test_solve_needs_output_ports(fake):
    with pytest.raises(ValueError, match="output_monitor_centers"):
        LumericalFDTDSolver(res=25).solve(_strip(), [1.55])


def test_solve_cache_keeps_license_out(fake, tmp_path):
    from beef import MMI
    mmi = MMI(n_inputs=1, n_outputs=2, mm_length=4.5, mm_width=2.0, waveguide_width=0.35,
              taper_length=1.0, taper_width=0.8, waveguide_offset=1.0, waveguide_height=0.16)
    kw = dict(res=25, sim_width=5.0, sim_height=1.5, output_monitor_centers=list(mmi.output_ys))
    LumericalFDTDSolver(license="1055@private.host", lumerical_dir="/secret/v251/Lumerical", **kw).solve(
        mmi, [1.31], save_dir=str(tmp_path))
    text = "".join(p.read_text() for p in tmp_path.rglob("*.json"))
    assert text and "private.host" not in text and "secret" not in text
    sm = LumericalFDTDSolver(**kw).solve(mmi, [1.31], save_dir=str(tmp_path), cache_only=True)
    assert ("out_0", 1, 1) in sm._data and len(fake.instances) == 1


def test_engine_gpu_flag(fake, monkeypatch, tmp_path):
    import subprocess
    cmds = []
    monkeypatch.setattr(subprocess, "run",
                        lambda cmd, **kw: (cmds.append(cmd), subprocess.CompletedProcess(cmd, 0, "", ""))[1])
    LumericalFDTDSolver(res=25, backend="gpu", run_mode="engine", threads=6).solve_section(
        _strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    assert cmds[0][1] == "-gpu" and "-t" not in cmds[0]


def test_single_mode_measure_window_is_not_the_bare_waveguide(fake):
    """n_in = n_out = 1 (reverse layout): the measured side gets the launch window rule
    (sim_width - 2|yc| or the geometry's aperture), not the 0.5 um strip width."""
    s = LumericalFDTDSolver(res=25, sim_width=2.5, sim_height=1.6)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
    f = fake.instances[0]
    assert f.objects["mea"][1]["y_span"] / UM == pytest.approx(2.5)
    assert f.objects["source"][1]["direction"] == "Backward"


@pytest.mark.parametrize("osname,backend,expect", [("nt", "gpu", "api"), ("nt", "cpu", "engine"),
                                                   ("posix", "gpu", "engine"), ("posix", "cpu", "engine")])
def test_run_mode_auto(monkeypatch, osname, backend, expect):
    monkeypatch.setattr(L.os, "name", osname)
    assert LumericalFDTDSolver(backend=backend).run_mode == expect


def test_find_engine_prefers_plain_engine_on_linux(tmp_path):
    b = tmp_path / "api" / "python"
    b.mkdir(parents=True)
    (b / "lumapi.py").write_text("")
    (tmp_path / "bin").mkdir()
    for e in ("fdtd-engine-ompi-lcl", "fdtd-engine", "fdtd-engine-impi-lcl"):
        (tmp_path / "bin" / e).write_text("")
    assert os.path.basename(L.find_engine(str(tmp_path))) == "fdtd-engine"


def test_y_normal_measure_port(fake):
    """PortSpec(axis="y"): y-bounded domain, a 2D Y-normal measure plane monitor_margin inside
    the high-y edge (sign +1), the excited side an x-normal port at the low-x edge."""
    from beef.solvers.fdtd import PortSpec
    s = LumericalFDTDSolver(res=25, sim_height=1.6)
    mp_ = PortSpec(axis="y", sign=1, center=0.3, width=1.0)
    T = s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5, measure_port=mp_, y0=-1.5, y1=1.5)
    f = fake.instances[0]
    assert T.shape == (1, 2, 1) and f.runs == 1
    fx = f.objects["FDTD"][1]
    assert fx["y"] / UM == pytest.approx(0.0) and fx["y_span"] / UM == pytest.approx(3.0)
    mea = f.objects["mea"][1]
    assert mea["monitor_type"] == "2D Y-normal"
    assert mea["y"] / UM == pytest.approx(1.5 - s.monitor_margin)
    assert mea["x"] / UM == pytest.approx(0.3) and mea["x_span"] / UM == pytest.approx(1.0)
    src, norm = f.objects["source"][1], f.objects["norm"][1]
    assert src["injection_axis"] == "x-axis" and src["direction"] == "Forward"
    assert norm["x"] / UM == pytest.approx(-1.5 + s.monitor_margin)
    assert src["x"] / UM == pytest.approx(norm["x"] / UM - LumericalFDTDSolver.SOURCE_GAP_CELLS * s.d)


def test_y_normal_excite_port_backward(fake):
    from beef.solvers.fdtd import PortSpec
    s = LumericalFDTDSolver(res=25)
    ex = PortSpec(axis="y", sign=-1, center=0.0, width=0.8)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 2, 1, 0.5, 0.5, excite_port=ex, y0=-1.0, y1=2.0)
    f = fake.instances[0]
    assert f.runs == 2                                    # one run per excited mode (n_in = 2)
    src, norm = f.objects["source"][1], f.objects["norm"][1]
    assert src["injection_axis"] == "y-axis" and src["direction"] == "Backward"
    assert norm["y"] / UM == pytest.approx(2.0 - s.monitor_margin)
    assert src["y"] / UM > norm["y"] / UM                 # upstream of a backward launch
    assert f.objects["mea"][1]["monitor_type"] == "2D X-normal"


def test_y_port_requires_bounds(fake):
    from beef.solvers.fdtd import PortSpec
    with pytest.raises(ValueError, match="y0 and y1"):
        LumericalFDTDSolver(res=25).solve_section(
            _strip(), [1.55], -1.0, 1.0, 1, 1, measure_port=PortSpec(axis="y", sign=1, center=0, width=1))


def test_symmetry_boundaries(fake):
    s = LumericalFDTDSolver(res=25, y_symmetry="anti-symmetric", z_symmetry="symmetric")
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    f = fake.instances[0]
    assert f.named[("FDTD", "y min bc")] == "Anti-Symmetric"
    assert f.named[("FDTD", "z min bc")] == "Symmetric"
    with pytest.raises(ValueError):
        LumericalFDTDSolver(y_symmetry="even")


def test_symmetry_default_keeps_cache_keys(fake, tmp_path):
    """New settings at their defaults leave existing cache keys unchanged."""
    import json
    LumericalFDTDSolver(res=25).solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5,
                                              save_dir=str(tmp_path))
    text = "".join(p.read_text() for p in tmp_path.rglob("*.json"))
    assert "symmetry" not in text


def test_source_band_at_least_ten_percent(fake):
    """A narrow requested band (1.530-1.565 um) still gets a source spanning >= 10% of the centre
    frequency, so the pulse is as short as the run time assumes; monitors keep the request."""
    s = LumericalFDTDSolver(res=25, run_mode="api")
    wl = np.linspace(1.530, 1.565, 3)
    s.solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5)
    f = fake.instances[0]
    lo, hi = f.global_src["wavelength start"], f.global_src["wavelength stop"]
    c = 299792458.0
    assert (c / lo - c / hi) / (0.5 * (c / lo + c / hi)) == pytest.approx(0.1, rel=1e-6)
    assert lo < 1.530 * UM and hi > 1.565 * UM
    assert f.global_mon["minimum wavelength"] == pytest.approx(1.530 * UM)
    assert f.global_mon["maximum wavelength"] == pytest.approx(1.565 * UM)


def test_amplitudes_power_normalized(fake, monkeypatch):
    """Lumerical's a is relative to the source mode's normalization: a measured mode whose
    normalization differs (N = 4 vs the source's 1) has power |a|^2 N, so T scales by sqrt(N)
    with the phase unchanged (2x2 MMI taper section: raw a x0.466 low, LAB_PC)."""
    wl = np.linspace(1.50, 1.60, 3)
    T1 = LumericalFDTDSolver(res=25, run_mode="api").solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5)
    monkeypatch.setattr(FakeFDTD, "mode_norm", {2: 4.0}, raising=False)
    T4 = LumericalFDTDSolver(res=25, run_mode="api").solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5)
    np.testing.assert_allclose(T4[:, 0, 0], T1[:, 0, 0])
    np.testing.assert_allclose(T4[:, 1, 0], 2.0 * T1[:, 1, 0])


def test_power_normalization_changes_cache_key(fake):
    assert LumericalFDTDSolver(res=25)._grid_key()["power_normalized"] is True


def test_amplitudes_power_normalized_from_T_without_N(fake, monkeypatch):
    """Results without N / P: the same sqrt(N / P) factor from T_forward / |a|^2."""
    wl = np.linspace(1.50, 1.60, 3)
    monkeypatch.setattr(FakeFDTD, "mode_norm", {2: 4.0}, raising=False)
    T_n = LumericalFDTDSolver(res=25, run_mode="api").solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5)
    monkeypatch.setattr(FakeFDTD, "old_results", True, raising=False)
    T_t = LumericalFDTDSolver(res=25, run_mode="api").solve_section(_strip(), wl, -1.0, 1.0, 1, 2, 0.5, 0.5)
    np.testing.assert_allclose(T_t, T_n)


def test_amplitudes_scale_cache_reuses_first_normalization():
    """With a scale_cache, the first read's sqrt(N / P) is reused for later runs of the scene."""
    lam = np.array([[1.55e-6]])

    class F:
        N = 4.0

        def getresult(self, name, what):
            return {"a": np.array([[1.0 + 0j]]), "lambda": lam, "N": np.array([[self.N]]),
                    "P": np.array([[0.5]])}         # net monitor power: must not be used

        def sourcepower(self, freq):
            return np.ones(np.size(freq))

    s, f, cache = LumericalFDTDSolver(res=25), F(), {}
    assert s._amplitudes(f, "mea", "Forward", [1.55], scale_cache=cache)[0, 0] == pytest.approx(2.0)
    f.N = 9.0
    assert s._amplitudes(f, "mea", "Forward", [1.55], scale_cache=cache)[0, 0] == pytest.approx(2.0)
    assert s._amplitudes(f, "mea", "Forward", [1.55])[0, 0] == pytest.approx(3.0)


def test_solve_y_symmetry_reads_mirror_ports(fake):
    """y_symmetry keeps y >= 0: an output port at -y is read from its mirror port at +y (one
    expansion plane fewer); a port without a mirror raises."""
    from beef import MMI
    mmi = MMI(n_inputs=1, n_outputs=2, mm_length=4.5, mm_width=2.0, waveguide_width=0.35,
              taper_length=1.0, taper_width=0.8, waveguide_offset=1.0, waveguide_height=0.16)
    ys = list(mmi.output_ys)
    s = LumericalFDTDSolver(res=25, sim_width=5.0, sim_height=1.5, y_symmetry="anti-symmetric",
                            output_monitor_centers=ys)
    sm = s.solve(mmi, np.array([1.26, 1.31, 1.36]))
    f = fake.instances[0]
    upper = [i for i, y in enumerate(ys) if y > 0]
    assert sorted(k for k in f.objects if k.startswith("out") and not k.endswith("_dft")) == [f"out{i}" for i in upper]
    np.testing.assert_allclose(sm._data[("out_0", 1, 1)], sm._data[("out_1", 1, 1)])
    full = LumericalFDTDSolver(res=25, sim_width=5.0, sim_height=1.5, output_monitor_centers=ys)
    ref = full.solve(mmi, np.array([1.26, 1.31, 1.36]))
    # the real engine sees half of the centred norm-plane mode (amplitude / sqrt(2)); the fake
    # does not, so the sqrt(2) correction of the norm amplitude shows up as ref / sqrt(2) here
    np.testing.assert_allclose(sm._data[("out_0", 1, 1)], ref._data[("out_0", 1, 1)] / np.sqrt(2))
    with pytest.raises(ValueError, match="no mirror port"):
        LumericalFDTDSolver(res=25, sim_width=5.0, sim_height=1.5, y_symmetry="anti-symmetric",
                            output_monitor_centers=[0.9, -0.5]).solve(mmi, np.array([1.31]))


def test_boundaries_and_pml(fake):
    with pytest.raises(ValueError, match="pml_profile"):
        LumericalFDTDSolver(pml_profile="thick")
    with pytest.raises(ValueError, match="y_symmetry"):
        LumericalFDTDSolver(y_boundary="metal", y_symmetry="symmetric")
    with pytest.raises(ValueError, match="bloch"):
        LumericalFDTDSolver(bloch_k={"y": 1.0})
    with pytest.raises(ValueError, match="3-D"):
        LumericalFDTDSolver(three_d=False, z_boundary="metal")
    s = LumericalFDTDSolver(pml_profile="steep angle", pml_layers=32, y_boundary="bloch",
                            bloch_k={"y": 0.5}, z_boundary="metal")
    s.solve_section(_strip(), [1.55], -1., 1.)
    f = fake.instances[0]
    assert f.named[("FDTD", "pml layers")] == 32 and f.named[("FDTD", "pml profile")] == 3.0
    assert f.named[("FDTD", "y min bc")] == f.named[("FDTD", "y max bc")] == "Bloch"
    assert f.named[("FDTD", "ky")] == pytest.approx(0.5 / UM)
    assert f.named[("FDTD", "z max bc")] == "Metal"
    base = LumericalFDTDSolver()._version_key()
    assert "y_boundary" not in base and "pml_profile" not in base
    assert s._version_key()["y_boundary"] == "bloch"

def test_auto_mesh_controls_and_refinement(fake):
    with pytest.raises(ValueError, match="mesh='auto'"):
        LumericalFDTDSolver(mesh_min_step=0.002)
    with pytest.raises(ValueError, match="grading factor"):
        LumericalFDTDSolver(mesh="auto", mesh_grading=0.5)
    with pytest.raises(ValueError, match="mesh_refinement"):
        LumericalFDTDSolver(mesh_refinement="subpixel")
    s = LumericalFDTDSolver(mesh="auto", mesh_accuracy=3, mesh_min_step=0.002, mesh_grading=1.2,
                            mesh_refinement="conformal variant 1")
    s.solve_section(_strip(), [1.55], -1., 1.)
    f = fake.instances[0]
    assert f.named[("FDTD", "mesh refinement")] == "conformal variant 1"
    assert f.named[("FDTD", "min mesh step")] == pytest.approx(0.002 * UM)
    assert f.named[("FDTD", "grading factor")] == pytest.approx(1.2)
    assert all(f.named[("FDTD", f"allow grading in {a}")] is True for a in "xyz")
    LumericalFDTDSolver(mesh="auto", mesh_grading=False).solve_section(_strip(), [1.55], -1., 1.)
    g = fake.instances[1]
    assert g.named[("FDTD", "allow grading in x")] is False and ("FDTD", "grading factor") not in g.named
    # defaults keep the old cache key; each new control changes it
    base = LumericalFDTDSolver(mesh="auto")._version_key()
    assert "mesh_min_step" not in base and "mesh_refinement" not in base
    assert s._version_key() != base


def test_builtin_materials_and_fit(fake):
    from beef.materials.stack import MaterialStack
    st = MaterialStack(wg_height=0.22, sz=2.0, core_kind="si", clad_kind="sio2")
    with pytest.raises(ValueError, match="dispersive=True"):
        LumericalFDTDSolver(material_stack=st, lumerical_materials={"si": "Si (Silicon) - Palik"})
    with pytest.raises(ValueError, match="not in the stack"):
        LumericalFDTDSolver(material_stack=st, dispersive=True, lumerical_materials={"ln_e": "x"})
    with pytest.raises(ValueError, match="material_fit"):
        LumericalFDTDSolver(material_fit={"tol": 1e-3})
    s = LumericalFDTDSolver(material_stack=st, dispersive=True,
                            lumerical_materials={"si": "Si (Silicon) - Palik"},
                            material_fit={"tolerance": 1e-3, "max_coefficients": 6})
    s.solve_section(_strip(), np.linspace(1.5, 1.6, 3), -1., 1.)
    f = fake.instances[0]
    core = f.objects["wg0"][1]["material"]
    assert core == "Si (Silicon) - Palik_1"          # fitted copy: database entries are write protected
    clad = f.objects["clad"][1]["material"]
    assert clad.startswith("beef_n") and f.materials[clad]["max coefficients"] == 6.0
    assert f.materials[core]["tolerance"] == pytest.approx(1e-3)
    assert "Si (Silicon) - Palik" not in f.materials
    assert s._version_key()["lumerical_materials"] == {"si": "Si (Silicon) - Palik"}


def test_mesh_info(fake):
    def getresult(self, name, what, _orig=FakeFDTD.getresult):
        if name == "FDTD":
            n = {"x": 11, "y": 6, "z": 4}[what]
            return {what: np.linspace(0, 1, n) * UM}
        return _orig(self, name, what)
    old = FakeFDTD.getresult
    FakeFDTD.getresult = getresult
    try:
        info = LumericalFDTDSolver(mesh="auto").mesh_info(_strip(), [1.55], -1., 1.)
    finally:
        FakeFDTD.getresult = old
    assert fake.instances[0].runs == 0 and info["cells"] == 11 * 6 * 4
    assert info["dx_min"] == pytest.approx(0.1) and info["nz"] == 4



def test_solve_native_ports_loops_source_ports(fake):
    """BEEF #34: one Lumerical port per input / output, one engine run per input port, each
    port's S read in the caller's wavelength order."""
    from beef import MMI
    mmi = MMI(n_inputs=2, n_outputs=2, mm_length=4.5, mm_width=2.0, waveguide_width=0.35,
              taper_length=1.0, taper_width=0.6, waveguide_offset=0.5, waveguide_height=0.16)
    wl = np.array([1.50, 1.55, 1.60])
    runs = []

    def getresult(self, name, what, _orig=FakeFDTD.getresult):
        if name.startswith("FDTD::ports::"):
            k = int(name.rsplit(" ", 1)[1])
            src = int(self.named[("FDTD::ports", "source port")].rsplit(" ", 1)[1])
            f = 299792458.0 / (wl[::-1] * UM)                 # Lumerical: ascending frequency
            return {"f": f[:, None], "S": (0.1 * k + 0.01 * src + 1j * f / 1e15)[:, None]}
        return _orig(self, name, what)

    def save(self, path):
        runs.append(self.named[("FDTD::ports", "source port")])
    old_get, old_save = FakeFDTD.getresult, FakeFDTD.save
    FakeFDTD.getresult, FakeFDTD.save = getresult, save
    try:
        s = LumericalFDTDSolver(res=20, sim_width=3.0, sim_height=1.5, output_monitor_centers=list(mmi.output_ys))
        out = s.solve_native_ports(mmi, wl)
    finally:
        FakeFDTD.getresult, FakeFDTD.save = old_get, old_save
    f = fake.instances[0]
    assert runs == ["port 1", "port 2"] and f.runs == 2
    assert out["ports"] == ["in_0", "in_1", "out_0", "out_1"]
    assert f.named[("FDTD::ports::port 3", "direction")] == "Backward"
    assert f.named[("FDTD::ports::port 1", "x")] < f.named[("FDTD::ports::port 3", "x")]
    expect = 0.1 * 3 + 0.01 * 2 + 1j * (299792458.0 / (wl * UM)) / 1e15
    np.testing.assert_allclose(out["S"][("out_0", "in_1")], expect)
    assert len(out["S"]) == 8


def test_anisotropic_core_is_a_diagonal_material(fake):
    """An anisotropic core (BEEF #29) is an (n,k) material with diagonal anisotropy and the
    per-axis indices; dispersive anisotropic media refuse."""
    from beef.materials.stack import MaterialStack, lithium_niobate_axes
    st = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
    s = LumericalFDTDSolver(res=20, sim_width=3.0, sim_height=2.0, material_stack=st)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
    mats = fake.instances[0].materials
    aniso = [m for m in mats.values() if m.get("Anisotropy") == 1]
    assert len(aniso) == 1
    np.testing.assert_allclose(np.asarray(aniso[0]["Refractive Index"]), st.core_indices(1.55), rtol=1e-12)
    with pytest.raises(NotImplementedError):
        LumericalFDTDSolver(res=20, material_stack=st, dispersive=True).solve_section(
            _strip(), [1.5, 1.55, 1.6], -1.0, 1.0, 1, 1, 0.5, 0.5)


def test_anisotropic_rib_slab_and_ridge_share_the_diagonal_material(fake):
    """An x-cut LN RibStack (BEEF #29): slab and ridge (every 65 deg wall slice) are one diagonal
    material, BOX and cover isotropic; dispersive runs refuse."""
    from beef import RibStack
    from beef.materials.stack import lithium_niobate_axes
    st = RibStack(core_kind=lithium_niobate_axes("x", "y"), sidewall_angle=65)
    s = LumericalFDTDSolver(res=20, sim_width=3.0, sim_height=2.0, material_stack=st)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
    f = fake.instances[0]
    aniso = [k for k, m in f.materials.items() if m.get("Anisotropy") == 1]
    assert len(aniso) == 1
    np.testing.assert_allclose(np.asarray(f.materials[aniso[0]]["Refractive Index"]), st.core_indices(1.55),
                               rtol=1e-12)
    mat = {k: o[1]["material"] for k, o in f.objects.items() if k.startswith(("bg", "wg"))}
    assert mat["bg1"] == aniso[0] and mat["bg0"] != aniso[0] and mat["bg2"] != aniso[0]
    walls = [m for k, m in mat.items() if k.startswith("wg")]
    assert len(walls) > 2 and set(walls) == {aniso[0]}
    with pytest.raises(NotImplementedError, match="anisotropic"):
        LumericalFDTDSolver(res=20, material_stack=st, dispersive=True).solve_section(
            _strip(), [1.5, 1.55, 1.6], -1.0, 1.0, 1, 1, 0.5, 0.5)


def test_full_tensor_core_is_a_rotated_diagonal_material(fake):
    """A rotated crystal (BEEF #30): the principal indices as a diagonal (n,k) material plus a
    matrix transform grid attribute U with U^T diag(n^2) U = the device-frame tensor, named by every
    structure in that material; a y symmetry plane (broken by the xy term) and dispersion refuse."""
    from beef import RibStack
    from beef.materials.stack import MaterialStack, lithium_niobate_tensor
    st = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_tensor("x", 30.0), dispersive=False)
    for stack in (st, RibStack(core_kind=lithium_niobate_tensor("x", 30.0), sidewall_angle=65)):
        FakeFDTD.instances = []
        s = LumericalFDTDSolver(res=20, sim_width=3.0, sim_height=2.0, material_stack=stack)
        s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
        f = fake.instances[0]
        aniso = [k for k, m in f.materials.items() if m.get("Anisotropy") == 1]
        assert len(aniso) == 1
        attrs = [kw["name"] for name, a, kw in f.calls if name == "addgridattribute"]
        assert len(attrs) == 1 and [c[1] for c in f.calls if c[0] == "addgridattribute"][0] == ("matrix transform",)
        u = np.asarray(f.named[(attrs[0], "U")])
        n = np.asarray(f.materials[aniso[0]]["Refractive Index"])
        # Lumerical realizes U^T eps_p U (measured, see _materials)
        np.testing.assert_allclose(u.T @ np.diag(n ** 2) @ u, stack.core_eps(1.55).matrix(), atol=1e-12)
        tagged = {o for (o, p), v in f.named.items() if p == "grid attribute name" and v == attrs[0]}
        in_core = {k for k, o in f.objects.items() if o[1].get("material") == aniso[0]}
        assert tagged == in_core and any(k.startswith("wg") for k in in_core)
    with pytest.raises(ValueError, match="y symmetry"):
        LumericalFDTDSolver(res=20, material_stack=st, y_symmetry="anti-symmetric")
    LumericalFDTDSolver(res=20, material_stack=st, z_symmetry="symmetric")
    with pytest.raises(NotImplementedError, match="anisotropic"):
        LumericalFDTDSolver(res=20, material_stack=st, dispersive=True).solve_section(
            _strip(), [1.5, 1.55, 1.6], -1.0, 1.0, 1, 1, 0.5, 0.5)


def test_mpi_engine_command(fake, monkeypatch, tmp_path):
    """BEEF #35: mpi_processes runs the install's MPI engine build through the launcher."""
    import subprocess
    cmds = []
    monkeypatch.setattr(L, "find_engine", lambda d=None, *, varfdtd=False: str(tmp_path / "fdtd-engine"))
    (tmp_path / "fdtd-engine-ompi-lcl").write_text("")
    monkeypatch.setattr(subprocess, "run",
                        lambda cmd, **kw: (cmds.append(cmd), subprocess.CompletedProcess(cmd, 0, "", ""))[1])
    with pytest.raises(ValueError, match="run_mode='engine'"):
        LumericalFDTDSolver(mpi_processes=4, run_mode="api")
    with pytest.raises(ValueError, match="CPU"):
        LumericalFDTDSolver(mpi_processes=4, backend="gpu")
    s = LumericalFDTDSolver(res=25, run_mode="engine", threads=2, mpi_processes=4,
                            mpi_launcher="srun --mpi=pmi2", keep_fsp=str(tmp_path))
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 2, 0.5, 0.5)
    assert cmds[0][:5] == ["srun", "--mpi=pmi2", "-n", "4", str(tmp_path / "fdtd-engine-ompi-lcl")]
    assert cmds[0][5:7] == ["-t", "2"]
    assert "mpi_processes" not in s._version_key()          # same results: not part of the cache key


@pytest.mark.parametrize("pol", ["te", "TM"])
def test_mode_polarization_selects_fundamental_te_tm(fake, pol):
    s = LumericalFDTDSolver(res=40, sim_width=3.0, sim_height=2.0, dpml=0.5, material_stack=SOI_160,
                            mode_polarization=pol)
    s.solve_section(_strip(), np.linspace(1.50, 1.60, 5), -1.0, 1.0, n_modes_in=1, n_modes_out=1,
                    stub_left=0.5, stub_right=0.5)
    f = fake.instances[0]
    sel = f"fundamental {pol.upper()} mode"
    assert f.named[("source", "mode selection")] == sel
    assert f.named[("norm", "mode selection")] == sel and f.named[("mea", "mode selection")] == sel
    assert ("source", "selected mode number") not in f.named
    assert ("mea", "selected mode numbers") not in f.named


def test_mode_polarization_needs_single_mode_ports(fake):
    s = LumericalFDTDSolver(res=40, sim_width=3.0, sim_height=2.0, dpml=0.5, material_stack=SOI_160,
                            mode_polarization="te")
    with pytest.raises(ValueError, match="single-mode"):
        s.solve_section(_strip(), np.linspace(1.50, 1.60, 5), -1.0, 1.0, n_modes_in=1, n_modes_out=2,
                        stub_left=0.5, stub_right=0.5)
    with pytest.raises(ValueError, match="mode_polarization"):
        LumericalFDTDSolver(mode_polarization="x")


def test_mode_polarization_cache_key():
    from beef.cache.config import _solver_config
    base = LumericalFDTDSolver(res=40, material_stack=SOI_160)
    te = LumericalFDTDSolver(res=40, material_stack=SOI_160, mode_polarization="te")
    k0 = _solver_config(base, "solve_section")
    assert "mode_polarization" not in k0                     # default: existing keys unchanged
    assert _solver_config(te, "solve_section")["mode_polarization"] == "te"


def test_port_z_window(fake):
    with pytest.raises(ValueError, match="3-D"):
        LumericalFDTDSolver(three_d=False, port_z_window=(-0.5, 0.5))
    with pytest.raises(ValueError, match="z_min < z_max"):
        LumericalFDTDSolver(port_z_window=(0.5, -0.5))
    with pytest.raises(ValueError, match="outside"):
        LumericalFDTDSolver(sim_height=2.0, port_z_window=(-1.5, 0.5))
    s = LumericalFDTDSolver(sim_height=2.0, port_z_window=(-0.6, 0.8))
    s.solve_section(_strip(), [1.55], -1., 1.)
    f = fake.instances[0]
    for name in ("source", "norm", "norm_dft", "mea", "mea_dft"):
        kw = f.objects[name][1]
        assert kw["z"] == pytest.approx(0.1 * UM) and kw["z_span"] == pytest.approx(1.4 * UM)
    assert f.objects["FDTD"][1]["z_span"] == pytest.approx(2.0 * UM)      # the region is unchanged
    assert "port_z_window" not in LumericalFDTDSolver()._version_key()
    assert s._version_key()["port_z_window"] == (-0.6, 0.8)
