"""One mode-solver resolver for EMESolver(mode_solver="auto") and reference_mode_solver="auto",
and calibration_target="mode_solver" without normal-resolution body solves: a uniform body
propagates on the reference beta (no body solve), a tapered body runs the multi-cell EME on
reference modes resampled onto its mesh, and reference modes are ordered by field overlap."""
from __future__ import annotations

import hashlib
import logging

import numpy as np
import pytest

from beef import SOI_220, EMESolver, FDTDSolver, HybridSolver
from beef.solvers import eme as eme_mod
from beef.solvers.hybrid import BodyCalibration

from tests.test_calibration_target import BETA_R, WL, FakeFDTD, UniformGeom, _beta


# Engine stand-ins: the resolver keys on the class name (through the MRO).
class LumericalFDTDSolver(FakeFDTD):
    pass


class Tidy3DFDTDSolver(FakeFDTD):
    pass


class FDTDXSolver(FakeFDTD):
    pass


def _eme(**kw):
    kw = {"material_stack": SOI_220, **kw}
    return EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], **kw)


def _hyb(left, body, right, **kw):
    return HybridSolver([left, body, right], [-3.0, -1.0, 1.0, 3.0], [2, 2],
                        material_consistency_action="ignore", **kw)


def _meep():
    return FDTDSolver(res=10, material_stack=SOI_220)


class TestResolver:
    @pytest.mark.parametrize("engine, expect", [
        (_meep, "meep"), (LumericalFDTDSolver, "lumerical"),
        (Tidy3DFDTDSolver, "tidy3d"), (FDTDXSolver, "tidy3d")])
    def test_engine_mapping(self, engine, expect):
        e = _eme()
        h = _hyb(engine(), e, engine(), calibration_target="mode_solver")
        assert e.mode_solver == expect
        assert h.reference_mode_solver == expect      # the same resolver

    def test_standalone_is_tidy3d(self):
        e = _eme()
        h = _hyb(FakeFDTD(), e, FakeFDTD(), calibration_target="mode_solver")
        assert e.mode_solver == "tidy3d" and h.reference_mode_solver == "tidy3d"

    def test_meep_engine_averaged_and_off(self):
        on, off = _eme(), _eme(eps_averaging=False)
        _hyb(_meep(), on, _meep())
        _hyb(_meep(), off, _meep())
        assert on.mode_solver == off.mode_solver == "meep"
        assert on._mpb_averaging() and not off._mpb_averaging()
        # the off path is today's behaviour: same mode solver and no extra cache entry,
        # so the hashes pinned in test_mpb_averaging (auto_claimed/*) apply
        assert off._cache_config_extra("solve_section") == {}

    def test_unaveraged_mpb_reference_refused(self):
        with pytest.raises(ValueError, match="not a converged reference"):
            _hyb(_meep(), _eme(eps_averaging=False), _meep(), calibration_target="mode_solver")
        # explicit choices still go through
        for ref in ("tidy3d", "lumerical", "meep"):
            h = _hyb(_meep(), _eme(eps_averaging=False), _meep(),
                     calibration_target="mode_solver", reference_mode_solver=ref)
            assert h.reference_mode_solver == ref

    def test_mixed_engines_raise(self):
        with pytest.raises(ValueError, match="mixes FDTD engines"):
            _hyb(_meep(), _eme(), Tidy3DFDTDSolver())
        with pytest.raises(ValueError, match="mixes FDTD engines"):
            _hyb(_meep(), _eme(mode_solver="tidy3d"), LumericalFDTDSolver(),
                 calibration_target="mode_solver")

    def test_explicit_choices_override_auto(self):
        e = _eme(mode_solver="tidy3d")
        h = _hyb(_meep(), e, _meep(), calibration_target="mode_solver",
                 reference_mode_solver="tidy3d")
        assert e.mode_solver == "tidy3d" and h.reference_mode_solver == "tidy3d"
        # mixed engines are fine when nothing is "auto"
        _hyb(_meep(), _eme(mode_solver="tidy3d"), Tidy3DFDTDSolver())


class TestCacheKeys:
    """In-memory section-cache fingerprints of the fake mode_solver chain, computed with the
    code before this redesign (revision-comphy d0ae514). Explicit "tidy3d" keeps them, and
    "auto" resolving to tidy3d (no FDTD engine in the chain) hashes identically."""

    FP = {
        "tidy3d": "d5c15c7ef4d1972b0db9575ddf75c25be14dddbdfe62af8e967841c1b7893a66",
        "tidy3d_r80": "7c301195407945488385b15fb48e3071cdd67700dc1328b268488257a44b5087",
        "tidy3d_nostub": "0bd62c4833e5e7633038de1fb1bc5867bb85b60af49e567766f191f4dddc3ff4",
    }

    @staticmethod
    def _fp(monkeypatch, **kw):
        from tests.test_calibration_target import _chain
        monkeypatch.setattr(HybridSolver, "_reference_beta",
                            lambda self, g, wl, k, n, kw: _beta(BETA_R[:n]))
        h = _chain((1, 5), calibration_target="mode_solver", **kw)
        cache = {}
        h.solve(UniformGeom(), WL, cache=cache)
        ids = {id(s): i for i, s in enumerate(h.solvers)}
        keys = sorted(repr((ids[k[0]],) + tuple(k[1:])) for k in cache)
        return hashlib.sha256("\n".join(keys).encode()).hexdigest()

    def test_pinned(self, monkeypatch):
        assert self._fp(monkeypatch, reference_mode_solver="tidy3d") == self.FP["tidy3d"]
        assert self._fp(monkeypatch) == self.FP["tidy3d"]           # auto -> tidy3d
        assert self._fp(monkeypatch, reference_mode_solver="tidy3d",
                        reference_resolution=80) == self.FP["tidy3d_r80"]
        assert self._fp(monkeypatch, reference_mode_solver="tidy3d",
                        stub_correction=False) == self.FP["tidy3d_nostub"]


def _record_solves(monkeypatch):
    """Record the resolution of every raw mode solve any EMESolver runs."""
    seen = []
    orig = EMESolver._solve_modes_raw

    def spy(self, cs, n):
        seen.append(float(self.res))
        return orig(self, cs, n)
    monkeypatch.setattr(EMESolver, "_solve_modes_raw", spy)
    return seen


class TestUniformBody:
    def test_no_body_resolution_solve(self, monkeypatch):
        """Option 3 on a uniform body: only the reference (and the FDTD phase fit) run."""
        seen = _record_solves(monkeypatch)
        calls = []
        monkeypatch.setattr(HybridSolver, "_reference_beta",
                            lambda self, g, wl, k, n, kw: calls.append(k) or _beta(BETA_R[:n]))
        body = _eme(res=20.0, mode_solver="tidy3d")
        h = _hyb(FakeFDTD(), body, FakeFDTD(), calibration_target="mode_solver",
                 reference_mode_solver="tidy3d")
        h.solve(UniformGeom(), WL)
        assert calls == [1]
        assert seen == []                     # no mode solve at all, at any resolution
        cal = h.last_calibrations[1]
        assert isinstance(cal, BodyCalibration) and cal.reference_order is None

    def test_equal_resolution_allowed_and_logged(self, monkeypatch, caplog):
        monkeypatch.setattr(HybridSolver, "_reference_beta",
                            lambda self, g, wl, k, n, kw: _beta(BETA_R[:n]))
        h = _hyb(FakeFDTD(), _eme(res=40.0, mode_solver="tidy3d"), FakeFDTD(),
                 calibration_target="mode_solver", reference_resolution=40.0)
        with caplog.at_level(logging.INFO, logger="beef"):
            h.solve(UniformGeom(), WL)
        assert "not a converged one" in caplog.text


def _strip():
    from beef.geometry.uniform import UniformCrossSection
    return UniformCrossSection([(0.0, 0.45)], length=6.0, waveguide_height=0.22)


class _ModesNeighbour:
    """A neighbour that samples its port modes with an EMESolver, optionally permuted."""

    def __init__(self, perm=None):
        self.e = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=3.0,
                           oxide_height=1.5, res=10.0, material_stack=SOI_220,
                           mode_solver="tidy3d")
        self.perm = perm

    def solve_section(self, *a, **k):
        raise NotImplementedError

    def section_modes(self, geometry, wl, x0, x1, n, mesh=None, **kw):
        modes, m = self.e.section_modes(geometry, wl, x0, x1, n, mesh=mesh, **kw)
        return ([modes[i] for i in self.perm] if self.perm else modes), m


class TestReferenceOrder:
    def _order(self, perm):
        body = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=3.0,
                         oxide_height=1.5, res=10.0, material_stack=SOI_220,
                         mode_solver="tidy3d")
        h = _hyb(_ModesNeighbour(perm), body, _ModesNeighbour(perm),
                 calibration_target="mode_solver", reference_mode_solver="tidy3d",
                 reference_resolution=20.0)
        return h._reference_order(_strip(), np.array([1.53, 1.55, 1.57]), 1, 2, {})

    def test_identity(self):
        order, eta = self._order(None)
        assert order == [0, 1] and eta.min() > 0.9

    def test_permuted_neighbour(self):
        order, eta = self._order([1, 0])
        assert order == [1, 0] and eta.min() > 0.9

    def test_ambiguous_raises(self):
        with pytest.raises(ValueError, match="ambiguous reference-mode assignment"):
            self._order([0, 0])


class TestTaperedBody:
    def test_reference_modes_in_every_cell(self, monkeypatch):
        from beef.geometry.taper import Taper
        seen = _record_solves(monkeypatch)
        g = Taper(length=2.0, width_start=0.45, width_end=1.0, waveguide_height=0.22)
        body = EMESolver(num_modes=[2], num_cells=[3], lengths=[1.0], oxide_width=3.0,
                         oxide_height=1.5, res=10.0, material_stack=SOI_220,
                         mode_solver="tidy3d")
        h = HybridSolver([FakeFDTD(), body, FakeFDTD()], [-2.0, -1.0, 1.0, 2.0], [2, 2],
                         material_consistency_action="ignore",
                         calibration_target="mode_solver", reference_mode_solver="tidy3d",
                         reference_resolution=20.0)
        h.solve(g, WL)
        assert seen and set(seen) == {20.0}          # every cell, reference resolution only
        assert h.last_calibrations[1].tapered is True
        assert body._mode_reference is None          # restored after the solve
        T = h.last_section_matrices[1]
        assert np.all(np.isfinite(T)) and abs(T[0, 0, 0]) > 0.5

    def test_resample_mode_keeps_neff_and_norm(self):
        from meow.mode import inner_product
        fine = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=3.0,
                         oxide_height=1.5, res=20.0, material_stack=SOI_220,
                         mode_solver="tidy3d")
        coarse = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], oxide_width=3.0,
                           oxide_height=1.5, res=10.0, material_stack=SOI_220,
                           mode_solver="tidy3d")
        modes, _ = fine.section_modes(_strip(), 1.55, -0.5, 0.5, 1)
        cs = eme_mod.remesh_cross_section(modes[0].cs, coarse._build_mesh())
        r = eme_mod.resample_mode(modes[0], cs)
        assert r.neff == modes[0].neff
        assert np.asarray(r.Ex).shape == (30, 15)
        assert abs(inner_product(r, r) - 1) < 1e-9
