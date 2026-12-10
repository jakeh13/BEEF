"""LumericalFDTDSolver.solve_source (Gaussian beam / dipole / TFSF, BEEF #34) against the fake
lumapi of test_lumerical_solver (no license needed)."""
import dataclasses

import numpy as np
import pytest

from beef import DipoleSource, GaussianBeam, TFSFSource
from beef.geometry.uniform import UniformCrossSection
from beef.solvers.lumerical_solver import LumericalFDTDSolver
from tests.test_lumerical_solver import FakeFDTD, fake  # noqa: F401  (fixture)

UM = 1e-6


def _strip(length=4.0):
    return UniformCrossSection([(0.0, 0.5)], length=length, waveguide_height=0.16)


@pytest.fixture
def results(monkeypatch):
    """Power-monitor "T" results (flux planes, port windows) and dipolepower on the fake."""
    orig = FakeFDTD.getresult

    def getresult(self, name, what):
        if what == "T":
            lam = np.linspace(self.global_mon["maximum wavelength"], self.global_mon["minimum wavelength"],
                              self.global_mon["frequency points"])
            val = 0.9 if name.startswith("flux_") else 0.4
            return {"T": val + 0.01 * lam / UM, "lambda": lam[:, None]}
        return orig(self, name, what)

    monkeypatch.setattr(FakeFDTD, "getresult", getresult)
    monkeypatch.setattr(FakeFDTD, "dipolepower", lambda self, fr: np.full(np.size(fr), 3 * self.SOURCE_POWER),
                        raising=False)


def test_source_validation():
    with pytest.raises(ValueError, match="waist_radius"):
        GaussianBeam(center=(0, 0, 1), waist_radius=0)
    with pytest.raises(ValueError, match="angle_theta"):
        GaussianBeam(center=(0, 0, 1), waist_radius=2, angle_theta=95)
    with pytest.raises(ValueError, match="injection_axis"):
        GaussianBeam(center=(0, 0, 1), waist_radius=2, injection_axis="w")
    with pytest.raises(ValueError, match="direction"):
        TFSFSource(center=(0, 0, 0), size=(1, 1, 1), direction="down")
    with pytest.raises(ValueError, match="size"):
        TFSFSource(center=(0, 0, 0), size=(1, 1))
    with pytest.raises(ValueError, match="dipole_type"):
        DipoleSource(center=(0, 0, 0), dipole_type="quadrupole")
    with pytest.raises(ValueError, match="center"):
        DipoleSource(center=(0, 0))
    g = GaussianBeam(center=(1, 0, 0.8), waist_radius=2.5, angle_theta=8)
    assert g.cache_key()["kind"] == "gaussian" and g.cache_key()["angle_theta"] == 8
    with pytest.raises(dataclasses.FrozenInstanceError):
        g.angle_theta = 10


def test_gaussian_scene_and_results(fake, results):
    s = LumericalFDTDSolver(res=20, sim_width=6.0, sim_height=3.0, num_output_modes=2,
                            output_monitor_centers=[0.0])
    g = GaussianBeam(center=(0.5, 0.0, 1.0), waist_radius=1.5, angle_theta=10, angle_phi=0,
                     polarization_angle=90, distance_from_waist=0.2)
    wl = np.array([1.5, 1.55, 1.6])
    r = s.solve_source(_strip(), wl, g, flux_planes={"down": ("z", -1.2), "up": ("z", 1.3)})
    f = fake.instances[0]
    assert f.objects["source"][0] == "addgaussian"
    n = f.named
    assert n[("source", "injection axis")] == "z-axis" and n[("source", "direction")] == "Backward"
    assert n[("source", "angle theta")] == 10 and n[("source", "polarization angle")] == 90
    assert n[("source", "waist radius w0")] == pytest.approx(1.5 * UM)
    assert n[("source", "distance from waist")] == pytest.approx(0.2 * UM)
    assert n[("source", "z")] == pytest.approx(1.0 * UM) and n[("source", "x")] == pytest.approx(0.5 * UM)
    assert n[("source", "override global source settings")] is False
    assert n[("source", "frequency dependent profile")] is True
    # default plane: the widest one centred on the beam inside the region (y: whole width)
    assert n[("source", "y span")] == pytest.approx(6.0 * UM)
    half = _strip().total_length / 2 + s.waveguide_length
    assert n[("source", "x span")] == pytest.approx(2 * (half - 0.5) * UM)
    assert ("source", "z span") not in n
    assert f.global_src["wavelength start"] < 1.5 * UM < 1.6 * UM < f.global_src["wavelength stop"]
    assert f.objects["flux_down"][1]["monitor_type"] == "2D Z-normal"
    assert f.objects["flux_down"][1]["z"] == pytest.approx(-1.2 * UM)
    assert r["ports"] == ["out_0"] and r["T"]["out_0"].shape == (3, 2)
    np.testing.assert_allclose(r["T"]["out_0"], np.abs(r["amplitudes"]["out_0"]) ** 2)
    np.testing.assert_allclose(r["T"]["out_0"][:, 0], 1.0, rtol=1e-12)   # fake: |a| = 1, N = P_src
    np.testing.assert_allclose(r["flux"]["down"], 0.9 + 0.01 * wl)       # caller's wavelength order
    np.testing.assert_allclose(r["port_flux"]["out_0"], 0.4 + 0.01 * wl)
    np.testing.assert_allclose(r["source_power"], FakeFDTD.SOURCE_POWER)
    assert "purcell" not in r and f.runs == 1


def test_gaussian_measure_inputs_and_explicit_span(fake, results):
    s = LumericalFDTDSolver(res=20, sim_width=6.0, sim_height=3.0)
    g = GaussianBeam(center=(0, 0, 1.0), waist_radius=1.0, span=(4.0, 5.0))
    r = s.solve_source(_strip(), [1.55], g, measure_inputs=True)
    f = fake.instances[0]
    assert r["ports"] == ["in_0"]
    assert f.objects["in_0"][1]["x"] / UM == pytest.approx(-(_strip().total_length / 2 + s.waveguide_length)
                                                          + s.monitor_margin)
    assert f.named[("source", "x span")] == pytest.approx(4 * UM)
    assert f.named[("source", "y span")] == pytest.approx(5 * UM)
    with pytest.raises(ValueError, match="span needs 2"):
        s.solve_source(_strip(), [1.55], GaussianBeam(center=(0, 0, 1.0), waist_radius=1.0, span=(4.0,)),
                       measure_inputs=True)


def test_source_must_be_inside_region(fake, results):
    s = LumericalFDTDSolver(res=20, sim_width=6.0, sim_height=3.0, output_monitor_centers=[0.0])
    with pytest.raises(ValueError, match="outside the simulation region"):
        s.solve_source(_strip(), [1.55], GaussianBeam(center=(0, 0, 1.6), waist_radius=1.0))
    with pytest.raises(ValueError, match="outside the simulation region"):
        s.solve_source(_strip(), [1.55], GaussianBeam(center=(0, 0, 1.0), waist_radius=1.0, span=(4, 7)))
    with pytest.raises(ValueError, match="flux plane"):
        s.solve_source(_strip(), [1.55], DipoleSource(center=(0, 0, 0)), flux_planes={"a": ("z", 5.0)})
    with pytest.raises(ValueError, match="measures nothing"):
        LumericalFDTDSolver().solve_source(_strip(), [1.55], DipoleSource(center=(0, 0, 0)))
    with pytest.raises(TypeError, match="GaussianBeam"):
        s.solve_source(_strip(), [1.55], "gaussian")
    with pytest.raises(ValueError, match="symmetry"):
        LumericalFDTDSolver(y_symmetry="anti-symmetric", output_monitor_centers=[0.0]).solve_source(
            _strip(), [1.55], DipoleSource(center=(0, 0, 0)))


def test_dipole_and_purcell(fake, results):
    s = LumericalFDTDSolver(res=20, sim_width=6.0, sim_height=3.0, output_monitor_centers=[0.0])
    r = s.solve_source(_strip(), [1.5, 1.55], DipoleSource(center=(0.2, 0.0, 0.0), dipole_type="magnetic",
                                                           theta=90, phi=90))
    f = fake.instances[0]
    assert f.objects["source"][0] == "adddipole"
    assert f.named[("source", "dipole type")] == "Magnetic dipole"
    assert f.named[("source", "theta")] == 90 and f.named[("source", "phi")] == 90
    np.testing.assert_allclose(r["purcell"], 3.0)


def test_tfsf_scene(fake, results):
    s = LumericalFDTDSolver(res=20, sim_width=6.0, sim_height=3.0, output_monitor_centers=[0.0])
    t = TFSFSource(center=(0, 0, 0), size=(2.0, 2.0, 1.0), angle_theta=20, injection_axis="z",
                   direction="forward", polarization_angle=45)
    s.solve_source(_strip(), [1.55], t, flux_planes={"side": ("y", 2.0)})
    f = fake.instances[0]
    assert f.objects["source"][0] == "addtfsf"
    n = f.named
    assert n[("source", "injection axis")] == "z-axis" and n[("source", "direction")] == "Forward"
    assert n[("source", "z span")] == pytest.approx(1 * UM) and n[("source", "angle theta")] == 20
    assert f.objects["flux_side"][1]["monitor_type"] == "2D Y-normal"
    with pytest.raises(ValueError, match="outside"):
        s.solve_source(_strip(), [1.55], TFSFSource(center=(0, 0, 0), size=(2, 2, 3.5)), flux_planes={"a": ("y", 2)})


def test_planar_run_rejects_z_injection(fake, results):
    s = LumericalFDTDSolver(res=20, sim_width=6.0, three_d=False, output_monitor_centers=[0.0])
    with pytest.raises(ValueError, match="x-y plane"):
        s.solve_source(_strip(), [1.55], GaussianBeam(center=(0, 0, 0), waist_radius=1.0))
    s.solve_source(_strip(), [1.55], GaussianBeam(center=(-2.0, 0, 0), waist_radius=1.0, injection_axis="x",
                                                  direction="forward"), flux_planes={"t": ("x", 2.0)})
    f = fake.instances[-1]
    assert f.named[("source", "y span")] == pytest.approx(6 * UM) and ("source", "x span") not in f.named
    assert f.objects["flux_t"][1]["monitor_type"] == "Linear Y"


def test_source_cache_key(fake, results, tmp_path):
    s = LumericalFDTDSolver(res=20, sim_width=6.0, sim_height=3.0, output_monitor_centers=[0.0],
                            license="1055@private.host")
    g = GaussianBeam(center=(0.5, 0.0, 1.0), waist_radius=1.5, angle_theta=10)
    s.solve_source(_strip(), [1.55], g, save_dir=str(tmp_path))
    text = "".join(p.read_text() for p in tmp_path.rglob("config.json"))
    assert "angle_theta" in text and "private.host" not in text
    r = s.solve_source(_strip(), [1.55], g, save_dir=str(tmp_path), cache_only=True)
    assert "out_0" in r["T"] and len(fake.instances) == 1
    from beef.cache import CacheMissError
    with pytest.raises(CacheMissError):        # every source field is in the key
        s.solve_source(_strip(), [1.55], dataclasses.replace(g, angle_theta=12), save_dir=str(tmp_path),
                       cache_only=True)
