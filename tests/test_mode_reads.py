"""Shared monitor-plane mode reads (beef.solvers._mode_reads.ModeReadBatch).

solve_section() / solve_section_multi_length() evaluate every eigenmode amplitude
with one MPB solve per distinct (plane class, band, direction, frequency) and
meep's own overlap routines. The result must equal the legacy one
get_eigenmode_coefficients() call per read, with fewer solves.
"""
from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("meep")

WL = np.array([1.5, 1.55, 1.6])


def _solver(flag, **kw):
    from beef import FDTDSolver, SOI_220
    base = dict(res=20, sim_width=3.0, material_stack=SOI_220, decay_tol=1e-6,
                shared_mode_reads=flag)
    base.update(kw)
    return FDTDSolver(**base)


def _solves(n0, suffix):
    from beef import timing
    return sum(r.get("counts", {}).get("mpb_solves", 0)
               for r in timing.since(n0) if r["stage"].endswith(suffix))


def _both(run, suffix):
    from beef import timing
    out, solves = {}, {}
    for flag in (False, True):
        n0 = len(timing.records())
        out[flag] = np.asarray(run(flag))
        solves[flag] = _solves(n0, suffix)
    return out, solves


def _assert_same(out, rtol=1e-7):
    ref = out[False]
    d = np.nanmax(np.abs(out[True] - ref))
    assert np.array_equal(np.isnan(out[True]), np.isnan(ref))
    assert d <= rtol * np.nanmax(np.abs(ref)), f"max|dT| {d:.3e}"


def test_available_on_this_meep():
    from beef.solvers import _mode_reads
    assert _mode_reads.overlap_functions() is not None


@pytest.mark.parametrize("n_in,n_out", [(2, 3), (3, 2)])  # (3, 2): output side excited
def test_section_matches_legacy(n_in, n_out):
    from beef.geometry.taper import Taper
    g = Taper(4.0, 0.6, 1.4, waveguide_height=0.22)
    out, solves = _both(lambda f: _solver(f).solve_section(g, WL, -1.5, 1.5, n_in, n_out),
                        "solve_section")
    _assert_same(out)
    assert solves[True] < solves[False]


@pytest.mark.parametrize("sign", [1, -1])  # -1: every read is a reversed-k backward read
def test_ports_and_margins_match_legacy(tmp_path, sign):
    gdstk = pytest.importorskip("gdstk")
    from beef.geometry.gds_import import GdsGeometry
    from beef.solvers.fdtd import PortSpec
    lib = gdstk.Library()
    lib.new_cell("WG").add(gdstk.rectangle((-4.0, -0.4), (4.0, 0.4), layer=2))
    path = tmp_path / "wg.gds"
    lib.write_gds(str(path))
    geom = GdsGeometry(path, [(2, 0)], [8.0], access_extension=True)

    def run(flag):
        port = PortSpec("x", sign, 0.0, 2.5)
        # 0.25/0.3/0.5 on grid lines at res 20, 0.275 half a pixel off: one plane
        # class, read through the translation phase
        return _solver(flag, sim_width=4.0).solve_section(
            geom, WL, -3.0, 3.0, 2, 2, excite_port=port, measure_port=port,
            y0=-2.0, y1=2.0, y_pml=0.5, measure_margins=[0.25, 0.275, 0.3, 0.5])

    out, solves = _both(run, "solve_section")
    _assert_same(out)
    # 2 bands x 3 wavelengths, once, instead of per (run, plane, band)
    assert solves[True] == 6 and solves[False] == 54


def test_multi_length_matches_legacy():
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=6.0, waveguide_height=0.22)
    out, solves = _both(
        lambda f: _solver(f).solve_section_multi_length(g, WL, 0.0, [0.5, 1.0, 1.5, 2.0], 3),
        "multi_length")
    _assert_same(out)
    # normalization plane and all four length monitors are one plane class
    assert solves[True] == 3 * len(WL)


def test_flag_not_in_cache_key():
    from beef.cache.config import build_run_config
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=6.0, waveguide_height=0.22)
    call = dict(x0=-1.0, x1=1.0, wavelengths=[1.55])
    a = build_run_config(_solver(True), "solve_section", call, g)
    b = build_run_config(_solver(False), "solve_section", call, g)
    assert a == b


def test_run_until_is_an_exact_fixed_stop_and_keyed():
    from beef import timing
    from beef.cache.config import build_run_config
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=6.0, waveguide_height=0.22)
    s = _solver(True, run_until=12.5)
    n0 = len(timing.records())
    s.solve_section(g, WL, -1.0, 1.0, 1, 1)
    rec = [r for r in timing.since(n0) if r["stage"].endswith("solve_section")][-1]
    run = rec["meep_runs"][0]
    assert run["meep_time"] == pytest.approx(12.5, abs=0.5 / s.res)
    call = dict(x0=-1.0, x1=1.0, wavelengths=[1.55])
    assert build_run_config(s, "solve_section", call, g) != \
        build_run_config(_solver(True), "solve_section", call, g)


def _meep_times(n0, suffix):
    from beef import timing
    rec = [r for r in timing.since(n0) if r["stage"].endswith(suffix)][-1]
    return [run["meep_time"] for run in rec["meep_runs"]]


def test_per_band_run_until_replays_a_decay_run():
    """A {method: {band: t}} run_until taken from a decay-stopped run steps each
    excited band exactly as far and reproduces its transfer matrix."""
    from beef import timing
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=6.0, waveguide_height=0.22)
    args = (g, WL, 0.0, [0.5, 1.5], 2)
    n0 = len(timing.records())
    ref = np.asarray(_solver(True).solve_section_multi_length(*args))
    t_ref = _meep_times(n0, "multi_length")
    assert len(t_ref) == 2
    # meep's run(until=t) takes one more step when t falls exactly on a step:
    # replay at half a time step (dt = 0.5/res) earlier
    half_dt = 0.25 / 20
    plan = {"solve_section_multi_length": {k + 1: t - half_dt for k, t in enumerate(t_ref)}}
    n0 = len(timing.records())
    out = np.asarray(_solver(True, run_until=plan).solve_section_multi_length(*args))
    assert _meep_times(n0, "multi_length") == pytest.approx(t_ref, abs=1e-9)
    assert np.nanmax(np.abs(out - ref)) <= 1e-9 * np.nanmax(np.abs(ref))


def test_per_band_run_until_missing_band_raises_and_keys():
    from beef.cache.config import build_run_config
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 1.2)], length=6.0, waveguide_height=0.22)
    s = _solver(True, run_until={"solve_section_multi_length": {1: 5.0}})
    with pytest.raises(KeyError, match="band 2"):
        s.solve_section_multi_length(g, WL, 0.0, [0.5], 2)
    # key order and int/str band keys do not matter; the map is in the cache key
    a = _solver(True, run_until={"solve_section": 3.0, "solve_section_multi_length": {2: 6.0, 1: 5.0}})
    b = _solver(True, run_until={"solve_section_multi_length": {"1": 5, "2": 6}, "solve_section": 3})
    call = dict(x0=-1.0, x1=1.0, wavelengths=[1.55])
    assert build_run_config(a, "solve_section", call, g) == build_run_config(b, "solve_section", call, g)
    assert build_run_config(a, "solve_section", call, g) != \
        build_run_config(_solver(True), "solve_section", call, g)
    # a method the map does not name keeps the decay test
    assert "until_after_sources" in a._run_kwargs("solve")
    assert a._run_kwargs("solve_section") == {"until": 3.0}
