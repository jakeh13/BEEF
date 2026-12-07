"""LumericalEMESolver against a fake lumapi.MODE (no license): scene, S-matrix block,
neff_override, cache."""
import numpy as np
import pytest

from beef.geometry.uniform import UniformCrossSection
from beef.materials.stack import SOI_160
from beef.solvers import lumerical_solver as L
from beef.solvers.lumerical_eme import LumericalEMESolver

UM = 1e-6


class FakeMODE:
    instances = []

    def __init__(self, hide=True):
        self.calls, self.named, self.objects, self.materials = [], {}, {}, {}
        self.runs, self.closed = 0, False
        FakeMODE.instances.append(self)

    def __getattr__(self, name):
        if name.startswith("add"):
            def add(*a, **kw):
                self.calls.append((name, a, kw))
                key = kw.get("name", {"addeme": "EME", "addfde": "FDE"}.get(name))
                if key:
                    self.objects[key] = (name, kw)
                return f"mat{len(self.materials)}" if name == "addmaterial" else None
            return add
        raise AttributeError(name)

    def setnamed(self, obj, prop, val):
        self.named[(obj, prop)] = val

    def setmaterial(self, m, prop, val):
        if prop == "name":
            self.materials[val] = {}
        else:
            self.materials[m][prop] = val

    def switchtolayout(self):
        pass

    def save(self, path):
        self.saved = path

    def run(self):
        assert getattr(self, "saved", None), "MODE run on an unsaved project opens a save dialog"
        self.runs += 1

    def emepropagate(self):
        pass

    def getresult(self, name, what):
        if name.startswith("FDE::data::"):
            return self._profile(name)
        assert what == "internal s matrix"      # 2025 R1: the user s matrix keeps mode 1 only
        # internal S-matrix [port1 modes, port2 modes]; S21 block = diag(t_m), with t_m encoding
        # the wavelength so the test sees which run each block came from
        n = int(self.named[("EME", "number of modes for all cell groups")])
        wl = self.named[("EME", "wavelength")] / UM
        S = np.zeros((2 * n, 2 * n), complex)
        for m in range(n):
            S[n + m, m] = S[m, n + m] = (m + 1) * wl * np.exp(1j * m)
        return S

    def setanalysis(self, prop, val):
        self.named[("analysis", prop)] = val

    def findmodes(self):
        self.found = True

    def getdata(self, name, what):
        assert self.found and what == "neff"
        k = int(name.rsplit("mode", 1)[1])
        return np.array([[2.4 - 0.6 * (k - 1)]])

    def _profile(self, name):
        k = int(name.rsplit("mode", 1)[1])
        y = np.linspace(-1.5, 1.5, 31) * UM
        z = np.linspace(-1.0, 1.0, 21) * UM
        Y, Z = np.meshgrid(y / UM, z / UM, indexing="ij")
        prof = np.exp(-(Y / 0.3) ** 2 - (Z / 0.1) ** 2) * (Y if k == 2 else 1.0)
        E = np.zeros((1, 31, 21, 1, 3), complex)
        E[0, :, :, 0, 1] = prof
        return {"x": np.array([0.0]), "y": y, "z": z, "E": E, "H": 2 * E}

    def close(self):
        self.closed = True


@pytest.fixture
def fake(monkeypatch):
    FakeMODE.instances = []
    monkeypatch.setattr(L, "load_lumapi", lambda d=None: type("lumapi", (), {"MODE": FakeMODE}))
    return FakeMODE


def _strip(length=4.0):
    return UniformCrossSection([(0.0, 0.5)], length=length, waveguide_height=0.16)


def test_solve_section_reads_s21_block_per_wavelength(fake):
    s = LumericalEMESolver(oxide_width=3.0, oxide_height=2.0, res=40)
    wl = np.array([1.50, 1.55, 1.60])
    T = s.solve_section(_strip(), wl, -2.0, 2.0, n_modes_in=2, n_modes_out=3)
    f = fake.instances[0]
    assert T.shape == (3, 3, 2) and f.runs == 3 and f.closed
    for i, w in enumerate(wl):
        np.testing.assert_allclose(np.diag(T[i, :2, :2]), [w, 2 * w * np.exp(1j)])
        assert T[i, 2, 0] == 0 and T[i, 0, 1] == 0
    eme = f.objects["EME"][1]
    assert eme["x_min"] == pytest.approx(-2.0 * UM) and eme["y_span"] == pytest.approx(3.0 * UM)
    assert f.named[("EME", "cells")].tolist() == [[1]]
    assert f.named[("EME", "group spans")].tolist() == [[pytest.approx(4.0 * UM)]]
    assert f.named[("EME", "number of modes for all cell groups")] == 3
    assert f.named[("EME", "dy")] == pytest.approx(UM / 40)
    np.testing.assert_array_equal(f.named[("EME::Ports::port_1", "selected mode numbers")], [1, 2, 3])


def test_multicell_uses_cvcs(fake):
    LumericalEMESolver(num_cells=10).solve_section(_strip(), [1.55], -2.0, 2.0, 1, 1)
    f = fake.instances[0]
    assert f.named[("EME", "cells")].tolist() == [[10]] and f.named[("EME", "subcell method")].tolist() == [[1]]


def test_neff_override_needs_no_session(fake):
    s = LumericalEMESolver()
    wl = np.array([1.50, 1.60])
    neff = np.array([[2.2, 1.6], [2.1, 1.5]])
    T = s.solve_section(_strip(), wl, -2.0, 2.0, 2, 2, stub_left=0.25, neff_override=neff)
    assert not fake.instances
    np.testing.assert_allclose(np.diagonal(T, axis1=1, axis2=2), np.exp(2j * np.pi * neff * 4.25 / wl[:, None]))
    with pytest.raises(ValueError):
        s.solve_section(_strip(), wl, -2.0, 2.0, 2, 2, neff_override=neff[:, :1])


def test_cache_and_no_license_in_config(fake, tmp_path):
    s = LumericalEMESolver(license="1055@private.host", lumerical_dir="/secret/v251/Lumerical")
    s.solve_section(_strip(), [1.55], -2.0, 2.0, 1, 1, save_dir=str(tmp_path))
    text = "".join(p.read_text() for p in tmp_path.rglob("*.json"))
    assert text and "private.host" not in text and "secret" not in text
    T = LumericalEMESolver().solve_section(_strip(), [1.55], -2.0, 2.0, 1, 1, save_dir=str(tmp_path),
                                           cache_only=True)
    assert T.shape == (1, 1, 1) and len(fake.instances) == 1


def test_not_an_fdtd_solver_to_hybrid():
    """HybridSolver picks calibration sources and EME-style sections by method presence."""
    s = LumericalEMESolver()
    assert not hasattr(s, "section_mode_beta") and not hasattr(s, "waveguide_length")


def test_section_mode_fields_via_fde(fake):
    """MODE FDE on the mid cross-section, the EME window and mesh; fields sampled on the
    caller's grid (HybridSolver's mode-correspondence hook)."""
    s = LumericalEMESolver(oxide_width=3.0, oxide_height=2.0, res=40)
    yg, zg = np.linspace(-0.6, 0.6, 7), np.array([0.0])
    out = s.section_mode_fields(_strip(), 1.55, -2.0, 2.0, 2, yg, zg)
    f = fake.instances[0]
    fde = f.objects["FDE"][1]
    assert fde["solver_type"] == "2D X normal" and fde["x"] == pytest.approx(0.0)
    assert fde["y_span"] == pytest.approx(3.0 * UM) and fde["z_span"] == pytest.approx(2.0 * UM)
    assert f.named[("FDE", "dy")] == pytest.approx(UM / 40)
    assert f.named[("analysis", "number of trial modes")] == 2
    assert f.named[("analysis", "wavelength")] == pytest.approx(1.55 * UM)
    np.testing.assert_allclose(out["neff"], [2.4, 1.8])
    assert out["Ey"].shape == (2, 7, 1)
    np.testing.assert_allclose(out["Ey"][0, :, 0].real, np.exp(-(yg / 0.3) ** 2), atol=0.02)
    assert abs(out["Ey"][1, 3, 0]) < 1e-9                 # mode 2 odd in y
    np.testing.assert_allclose(out["Hy"], 2 * out["Ey"])
    assert "EME" not in f.objects                         # mode solve only, no EME region


def test_section_mode_neff_per_wavelength(fake):
    n = LumericalEMESolver().section_mode_neff(_strip(), [1.50, 1.60], -2.0, 2.0, 2)
    np.testing.assert_allclose(n, [[2.4, 1.8], [2.4, 1.8]])
    assert len(fake.instances) == 2


def test_hybrid_sees_mode_hook():
    s = LumericalEMESolver()
    assert hasattr(s, "section_mode_fields") and not hasattr(s, "section_mode_beta")


def test_body_next_to_tapers_is_cut_at_its_ends(fake):
    """An MMI body with tapers right outside: the geometry is cut at the body faces (the
    FDTD helper's pad + PML extension cut inside the tapers and raised), and the cross-section
    at each end is extruded END_EXTRUSION past the EME region."""
    from beef.geometry.mmi import MMI
    g = MMI(2, 2, mm_length=10.0, mm_width=3.0, taper_length=2.0, taper_width=1.0)
    s = LumericalEMESolver(oxide_width=5.0, oxide_height=2.0, res=40)
    x0, x1 = -5.0, 5.0
    polys = s._section_polygons(g, x0, x1, 0.0, 0.0, {})
    xs = np.array([x for ps in polys.values() for p in ps for x, _ in p])
    e = s.END_EXTRUSION
    assert xs.min() == pytest.approx(x0 - e) and xs.max() == pytest.approx(x1 + e)
    s.solve_section(g, np.array([1.55]), x0, x1, n_modes_in=2, n_modes_out=2)
    eme = fake.instances[0].objects["EME"][1]
    assert eme["x_min"] == pytest.approx(x0 * UM)
