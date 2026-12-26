"""HybridSolver(calibration_target=...), the stub phase correction, FDTDSolver's
material_correction and beef.calibration.platform (reviewer comment 2)."""
from __future__ import annotations

import json

import numpy as np
import pytest

from beef import HybridSolver
from beef.solvers.hybrid import BodyCalibration

WL = np.array([1.53, 1.55, 1.565])
BETA_F = np.array([9.633, 9.20])      # what the fake FDTD grid accumulates (rad/µm)
BETA_E = np.array([9.423, 9.00])      # the body solver's own modes
BETA_R = np.array([9.560, 9.10])      # the converged reference


class UniformGeom:
    def width_at(self, x, **kw):
        return 0.5

    def center_at(self, x, **kw):
        return 0.0


class TaperGeom(UniformGeom):
    def width_at(self, x, **kw):
        return 0.5 + 0.1 * x


def _beta(b):
    return np.tile(b, (len(WL), 1))


class FakeCal:
    def __init__(self, beta):
        self.beta = beta


class FakeFDTD:
    """A uniform straight in FDTD: diag exp(i beta_F (x1 - x0))."""

    def __init__(self):
        self.material_correction = None

    def section_mode_beta(self, geom, wl, x0, x1, n, **kw):
        return _beta(BETA_F[:n])

    def section_mode_beta_details(self, geom, wl, x0, x1, n, **kw):
        return FakeCal(_beta(BETA_F[:n]))

    def solve_section(self, geom, wl, x0, x1, n_modes_in=1, n_modes_out=1, **kw):
        n = max(n_modes_in, n_modes_out)
        ph = np.exp(1j * _beta(BETA_F[:n]) * (x1 - x0))
        out = np.zeros((len(wl), n_modes_out, n_modes_in), complex)
        for m in range(min(n_modes_in, n_modes_out)):
            out[:, m, m] = ph[:, m]
        return out


class FakeEME:
    """A uniform straight in EME: diag exp(2j pi neff L / wl), neff from neff_override if
    given, else the solver's own modes (meow's sign convention)."""

    material_stack = None

    def solve_section(self, geom, wl, x0, x1, n_modes_in=1, n_modes_out=1,
                      neff_override=None, cell_neff_override=None, **kw):
        n = n_modes_in
        neff = (neff_override if neff_override is not None
                else _beta(BETA_E[:n]) * np.asarray(wl)[:, None] / (2 * np.pi))
        d = np.exp(2j * np.pi * neff * (x1 - x0) / np.asarray(wl)[:, None])
        return np.einsum("wi,ij->wij", d, np.eye(n))


def _chain(cuts, L=6.0, **kw):
    a, b = cuts
    return HybridSolver([FakeFDTD(), FakeEME(), FakeFDTD()], [0.0, a, b, L], [2, 2],
                        material_consistency_action="ignore", **kw)


def _ref(monkeypatch):
    monkeypatch.setattr(HybridSolver, "_reference_beta",
                        lambda self, g, wl, k, n, kw: _beta(BETA_R[:n]))


class TestDeprecatedCalibrateBodyNeff:
    """`calibrate_body_neff` is a deprecated alias of calibration_target='fdtd' / 'none'.
    It must keep working (same mapping, same conflict check) while warning, and the
    section cache fingerprint must stay byte-identical so existing caches still hit."""

    # sha256 of the in-memory section-cache keys of a fixed chain (solver ids replaced by
    # section index), computed with the code BEFORE the deprecation (revision-comphy
    # 5f9c6ac). The key still carries the historical bool for "none"/"fdtd".
    FP_FDTD = "31f6732a92fa0288a3d983bbfaffd9e469b9d14851ace77537278ebeae174055"
    FP_NONE = "2f8ce52bc15654604d7e3069c636da053dd3e52560e8a1a442c0341817794766"

    @staticmethod
    def _fingerprint(h):
        import hashlib
        cache = {}
        h.solve(UniformGeom(), WL, cache=cache)
        ids = {id(s): i for i, s in enumerate(h.solvers)}
        keys = sorted(repr((ids[k[0]],) + tuple(k[1:])) for k in cache)
        return hashlib.sha256("\n".join(keys).encode()).hexdigest()

    @pytest.mark.parametrize("flag, target", [(True, "fdtd"), (False, "none")])
    def test_constructor_maps_and_warns(self, flag, target):
        with pytest.warns(DeprecationWarning, match="calibration_target='fdtd' / 'none'") as rec:
            h = _chain((1, 5), calibrate_body_neff=flag)
        assert h.calibration_target == target
        assert h.calibrate_body_neff is flag
        assert rec[0].filename == __file__      # stacklevel points at the caller

    def test_unset_and_new_api_do_not_warn(self):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("error", DeprecationWarning)
            for kw in ({}, {"calibration_target": "fdtd"}, {"calibration_target": "none"}):
                h = _chain((1, 5), **kw)
                h.calibrate_body_neff             # the getter is silent
                h.solve(UniformGeom(), WL, cache={})   # internal reads are silent

    def test_setter_maps_and_warns(self):
        h = _chain((1, 5))
        with pytest.warns(DeprecationWarning) as rec:
            h.calibrate_body_neff = True
        assert rec[0].filename == __file__
        assert h.calibration_target == "fdtd" and h.stub_correction is False
        with pytest.warns(DeprecationWarning):
            h.calibrate_body_neff = False
        assert h.calibration_target == "none"
        m = _chain((1, 5), calibration_target="mode_solver")
        with pytest.warns(DeprecationWarning):
            m.calibrate_body_neff = False           # leaves "mode_solver" alone
        assert m.calibration_target == "mode_solver"

    def test_conflict_still_raises(self):
        with pytest.raises(ValueError, match="alias"), pytest.warns(DeprecationWarning):
            _chain((1, 5), calibrate_body_neff=True, calibration_target="none")

    def test_cache_fingerprint_unchanged(self):
        assert self._fingerprint(_chain((1, 5), calibration_target="fdtd")) == self.FP_FDTD
        assert self._fingerprint(_chain((1, 5))) == self.FP_NONE
        with pytest.warns(DeprecationWarning):
            assert self._fingerprint(_chain((1, 5), calibrate_body_neff=True)) == self.FP_FDTD
        assert _chain((1, 5), calibration_target="fdtd")._calibration_key() is True
        assert _chain((1, 5))._calibration_key() is False


class TestTargetOption:
    def test_bool_is_an_alias_of_fdtd(self):
        with pytest.warns(DeprecationWarning):
            a = _chain((1, 5), calibrate_body_neff=True)
        b = _chain((1, 5), calibration_target="fdtd")
        assert a.calibration_target == b.calibration_target == "fdtd"
        assert a.calibrate_body_neff and b.calibrate_body_neff
        assert _chain((1, 5)).calibration_target == "none"
        ra = a.solve(UniformGeom(), WL).coeff(port="out", in_mode=1, out_mode=1)
        rb = b.solve(UniformGeom(), WL).coeff(port="out", in_mode=1, out_mode=1)
        assert np.array_equal(ra, rb)

    def test_none_and_fdtd_are_unchanged(self):
        """'none' keeps the body's own beta; 'fdtd' puts the whole chain on beta_F."""
        L = 6.0
        none = _chain((1, 5)).solve(UniformGeom(), WL).coeff(port="out", in_mode=1, out_mode=1)
        assert np.allclose(none, np.exp(1j * (BETA_F[0] * 2 + BETA_E[0] * 4)))
        fd = _chain((1, 5), calibration_target="fdtd").solve(UniformGeom(), WL)
        assert np.allclose(fd.coeff(port="out", in_mode=1, out_mode=1),
                           np.exp(1j * BETA_F[0] * L))

    def test_bad_combinations_raise(self):
        with pytest.raises(ValueError, match="alias"), \
                pytest.warns(DeprecationWarning):
            _chain((1, 5), calibrate_body_neff=True, calibration_target="mode_solver")
        with pytest.raises(ValueError, match="calibration_target must be"):
            _chain((1, 5), calibration_target="mpb")
        with pytest.raises(ValueError, match="reference_mode_solver must be"):
            _chain((1, 5), calibration_target="mode_solver", reference_mode_solver="mpb")
        # "meep" is now the averaged MPB path and accepted (tests/test_reference_redesign.py
        # covers the unaveraged-MPB refusal under "auto").
        _chain((1, 5), calibration_target="mode_solver", reference_mode_solver="meep")
        with pytest.raises(ValueError, match="stub_correction"):
            _chain((1, 5), calibration_target="fdtd", stub_correction=True)

    def test_cache_key_differs_by_option(self):
        keys = {_chain((1, 5), **kw)._calibration_key() for kw in (
            {}, {"calibration_target": "fdtd"}, {"calibration_target": "mode_solver"},
            {"calibration_target": "mode_solver", "stub_correction": False},
            {"calibration_target": "mode_solver", "reference_resolution": 80})}
        assert len(keys) == 5
        # the historical bool for the two old targets
        assert _chain((1, 5))._calibration_key() is False
        assert _chain((1, 5), calibration_target="fdtd")._calibration_key() is True


class TestModeSolverTarget:
    @pytest.mark.parametrize("cuts", [(1.0, 5.0), (0.3, 4.1), (2.25, 2.75)])
    def test_uniform_chain_is_cut_invariant_on_beta_ref(self, monkeypatch, cuts):
        _ref(monkeypatch)
        h = _chain(cuts, calibration_target="mode_solver")
        r = h.solve(UniformGeom(), WL).coeff(port="out", in_mode=1, out_mode=1)
        assert np.allclose(r, np.exp(1j * BETA_R[0] * 6.0), atol=1e-9)
        cal = h.last_calibrations[1]
        assert isinstance(cal, BodyCalibration)
        assert np.allclose(cal.beta_ref, _beta(BETA_R))
        assert np.allclose(cal.beta_fdtd, _beta(BETA_F))
        assert np.allclose(cal.stub_dbeta, _beta(BETA_R - BETA_F))
        assert cal.stub_lengths[0] == pytest.approx(cuts[0], abs=1e-6)
        assert cal.stub_lengths[2] == pytest.approx(6.0 - cuts[1], abs=1e-6)

    def test_every_mode_is_corrected(self, monkeypatch):
        _ref(monkeypatch)
        h = _chain((1.0, 5.0), calibration_target="mode_solver")
        r = h.solve(UniformGeom(), WL, in_modes=2, out_modes=2)
        for m in range(2):
            assert np.allclose(r.coeff(port="out", in_mode=m + 1, out_mode=m + 1),
                               np.exp(1j * BETA_R[m] * 6.0))

    def test_without_stub_correction_the_stubs_keep_the_grid_beta(self, monkeypatch):
        _ref(monkeypatch)
        h = _chain((1.0, 5.0), calibration_target="mode_solver", stub_correction=False)
        r = h.solve(UniformGeom(), WL).coeff(port="out", in_mode=1, out_mode=1)
        assert np.allclose(r, np.exp(1j * (BETA_F[0] * 2 + BETA_R[0] * 4)))
        assert h.last_calibrations[1].beta_fdtd is None

    def test_mirrored_section_is_corrected_once(self, monkeypatch):
        _ref(monkeypatch)
        h = HybridSolver([FakeFDTD(), FakeEME(), FakeFDTD()], [-3.0, -2.0, 2.0, 3.0], [2, 2],
                         mirror_pairs={2: 0}, mirror_axis=0.0,
                         material_consistency_action="ignore",
                         calibration_target="mode_solver")
        r = h.solve(UniformGeom(), WL).coeff(port="out", in_mode=1, out_mode=1)
        assert np.allclose(r, np.exp(1j * BETA_R[0] * 6.0))

    def test_tapered_body_without_cell_neff_fn_raises(self, monkeypatch):
        _ref(monkeypatch)
        h = _chain((1.0, 5.0), calibration_target="mode_solver")
        with pytest.raises(ValueError, match="not uniform"):
            h.solve(TaperGeom(), WL)

    def test_tapered_body_with_cell_neff_fn_defers_to_it(self, monkeypatch):
        _ref(monkeypatch)
        seen = {}

        def cell_fn(k, geom, wl, n, x0, x1):
            seen[k] = (x0, x1)
            return np.ones((len(wl), 1, n)) * 2.5

        h = _chain((1.0, 5.0), calibration_target="mode_solver", cell_neff_fn=cell_fn)
        h.solve(TaperGeom(), WL)
        assert 1 in seen and 1 not in h.last_calibrations


class TestMaterialCorrection:
    def test_zero_is_off_and_keyed_like_default(self):
        from beef import FDTDSolver
        from beef.cache.config import _solver_config
        base = FDTDSolver(res=20)
        zero = FDTDSolver(res=20, material_correction={"dn_core": 0.0, "deps_core": (0, 0, 0)})
        assert zero.material_correction is None
        for m in ("solve", "solve_section", "section_mode_neff", "solve_section_multi_length",
                  "solve_reflection"):
            assert _solver_config(base, m) == _solver_config(zero, m)
        a, b = base._media(WL), zero._media(WL)
        for x, y in zip(a, b):
            assert x.epsilon_diag == y.epsilon_diag

    def test_nonzero_changes_media_and_key(self):
        from beef import FDTDSolver, SOI_220
        from beef.cache.config import _solver_config
        base = FDTDSolver(res=20, material_stack=SOI_220)
        mc = FDTDSolver(res=20, material_stack=SOI_220,
                        material_correction={"dn_core": -0.01, "dn_clad": 0.002,
                                             "deps_core": (0.0, 0.0, 0.05)})
        for m in ("solve", "solve_section", "section_mode_neff", "solve_section_multi_length",
                  "solve_reflection"):
            assert _solver_config(base, m) != _solver_config(mc, m)
        (c0, o0), (c1, o1) = base._media(WL), mc._media(WL)
        n = SOI_220.core_index(float(np.mean(WL)))
        d = (n - 0.01) ** 2 - n ** 2
        assert c1.epsilon_diag.x - c0.epsilon_diag.x == pytest.approx(d)
        assert c1.epsilon_diag.z - c0.epsilon_diag.z == pytest.approx(d + 0.05)
        assert o1.epsilon_diag.x > o0.epsilon_diag.x
        assert FDTDSolver(res=20, material_correction={"dn_core": -0.01}).material_correction \
            != FDTDSolver(res=20, material_correction={"dn_core": -0.02}).material_correction

    def test_width_bias_grows_prisms(self):
        import meep as mp
        from beef import FDTDSolver, SOI_220
        s = FDTDSolver(res=20, material_stack=SOI_220, material_correction={"width_bias": 0.02})
        p = mp.Prism(vertices=[mp.Vector3(-1, -0.25, -0.11), mp.Vector3(1, -0.25, -0.11),
                               mp.Vector3(1, 0.25, -0.11), mp.Vector3(-1, 0.25, -0.11)],
                     height=0.22, material=mp.Medium(index=3.5))
        (q,) = s._place_prisms([p])
        ys = sorted(v.y for v in q.vertices)
        assert ys[0] == pytest.approx(-0.26) and ys[-1] == pytest.approx(0.26)
        assert all(v.z == pytest.approx(-0.11) for v in q.vertices)

    def test_unknown_key_and_platform_record(self):
        from beef import FDTDSolver
        from beef.calibration import PlatformCorrection
        with pytest.raises(ValueError, match="unknown material_correction"):
            FDTDSolver(material_correction={"dn": 0.1})
        pc = PlatformCorrection("P", 40, (1.53, 1.565), ("dn_core", "width_bias"),
                                [0.01, -0.002], [-0.01, 0.002], ["a"])
        assert FDTDSolver(material_correction=pc).material_correction == {
            "dn_core": -0.01, "width_bias": 0.002}


class TestPlatformFit:
    def _data(self, rng, dp, names=("strip", "pair", "mmi"), noise=0.0):
        from beef.calibration import CrossSectionData, mode_targets
        out = []
        for name, kind, n in zip(names, ("strip", "coupler", "mmi"), (1, 2, 5)):
            wl = np.linspace(1.53, 1.565, 7)
            beta_ref = 2 * np.pi * (2.5 - 0.1 * np.arange(n))[None, :] / wl[:, None]
            jac = rng.normal(size=(len(wl), n, len(dp))) * np.array([10.0, 3.0, 1.5])[:len(dp)]
            beta_fdtd = beta_ref + jac @ dp + noise * rng.normal(size=beta_ref.shape)
            out.append(CrossSectionData(name, wl, beta_ref, beta_fdtd, jac,
                                        mode_targets(kind, wl, n)))
        return out

    def test_fit_recovers_known_dp(self):
        from beef.calibration import fit_platform_correction
        rng = np.random.default_rng(0)
        dp = np.array([0.012, -0.004, 0.006])
        fit = fit_platform_correction(self._data(rng, dp), platform="T", resolution=40,
                                      band=(1.53, 1.565))
        assert np.allclose(fit.dp_equiv, dp, rtol=1e-8, atol=1e-12)
        assert np.allclose(fit.correction, -dp)
        assert all(v["targets_rms_after"] < 1e-10 for v in fit.leftover.values())

    def test_held_out_and_round_trip(self, tmp_path):
        from beef.calibration import PlatformCorrection, fit_platform_correction, held_out_report
        rng = np.random.default_rng(1)
        dp = np.array([0.01, 0.003, -0.005])
        data = self._data(rng, dp)
        rep = held_out_report(data, platform="T", resolution=40, band=(1.53, 1.565))
        assert set(rep) == {"strip", "pair", "mmi"}
        assert all(v["ratio"] < 1e-6 for v in rep.values())
        fit = fit_platform_correction(data, platform="T", resolution=40, band=(1.53, 1.565))
        fit.save(str(tmp_path / "c.json"))
        back = PlatformCorrection.load(str(tmp_path / "c.json"))
        assert back.material_correction() == fit.material_correction()
        json.dumps(back.to_dict())

    def test_refine_with_fdtd_converges_on_a_linear_grid(self):
        from beef.calibration import fit_platform_correction, refine_with_fdtd
        rng = np.random.default_rng(2)
        dp = np.array([0.01, 0.003, -0.005])
        data = self._data(rng, dp)
        fit = fit_platform_correction(data, platform="T", resolution=40, band=(1.53, 1.565))
        fit = fit.__class__(**{**fit.__dict__, "correction": [0.0, 0.0, 0.0]})

        def measure(mc):
            c = np.array([mc[p] for p in fit.params])
            return {d.name: d.beta_ref + d.jac @ (dp + c) for d in data}

        out = refine_with_fdtd(fit, data, measure, max_iter=2)
        assert np.allclose(out.correction, -dp)
        assert out.iterations[0]["targets_rms"] > 1e-3

    def test_group_index_target_matches_analytic(self):
        from beef.calibration import group_index
        wl = np.linspace(1.5, 1.6, 9)
        n0, d1, d2 = 2.4, -1.1, 0.3
        x = wl - 1.55
        neff = n0 + d1 * x + d2 * x ** 2
        beta = (2 * np.pi * neff / wl)[:, None]
        ng = group_index(beta, wl, degree=4)[:, 0]
        assert np.allclose(ng, neff - wl * (d1 + 2 * d2 * x), atol=1e-6)

    def test_perturbed_reference_moves_neff(self):
        from beef import SOI_160
        from beef.calibration import reference_modes
        from beef.geometry.uniform import UniformCrossSection
        g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=0.16)
        kw = dict(material_stack=SOI_160, oxide_width=2.0, oxide_height=1.0, res=10)
        base = reference_modes(g, -1, 1, [1.55], 1, **kw)["neff"].real
        up = reference_modes(g, -1, 1, [1.55], 1, dn_core=0.02, **kw)["neff"].real
        wide = reference_modes(g, -1, 1, [1.55], 1, width_bias=0.1, **kw)["neff"].real
        assert up[0, 0] > base[0, 0] and wide[0, 0] > base[0, 0]


class TestExciteBands:
    def test_subset_matches_full_run_and_is_keyed(self, tmp_path):
        import glob
        from beef import FDTDSolver, SOI_220
        from beef.geometry.uniform import UniformCrossSection
        g = UniformCrossSection([(0.0, 1.0)], length=6.0, waveguide_height=0.22)
        s = FDTDSolver(res=10, sim_width=3.0, material_stack=SOI_220, decay_tol=1e-4)
        wl = np.array([1.5, 1.6])
        full = s.solve_section_multi_length(g, wl, 0.0, [0.5, 1.0], 2,
                                            measure_diagonal_only=True,
                                            save_dir=str(tmp_path))
        sub = s.solve_section_multi_length(g, wl, 0.0, [0.5, 1.0], 2,
                                           measure_diagonal_only=True,
                                           save_dir=str(tmp_path), excite_bands=[2])
        assert np.allclose(sub[:, :, 1, 1], full[:, :, 1, 1])
        assert np.all(np.isnan(sub[:, :, 0, 0]))
        assert len(glob.glob(str(tmp_path / "*multi_length*"))) == 2
        with pytest.raises(ValueError, match="excite_bands"):
            s.solve_section_multi_length(g, wl, 0.0, [0.5, 1.0], 2, excite_bands=[3])


class TestStubHelpers:
    def test_straight_stub_length_on_a_coupler(self):
        from beef.geometry.coupler import DirectionalCoupler
        from beef.solvers.hybrid import straight_stub_length
        dc = DirectionalCoupler(waveguide_width=0.5, gap=0.25, coupling_length=3.0,
                                bend_length=10.0, waveguide_offset=4.0, bend_type="euler",
                                waveguide_height=0.16)
        x_out, x_body = -dc.total_length / 2, -1.25
        assert straight_stub_length(dc, x_body, x_out) == pytest.approx(0.25, abs=1e-5)
        assert straight_stub_length(UniformGeom(), 0.0, -2.0) == pytest.approx(2.0)
        assert straight_stub_length(UniformGeom(), 1.0, 1.0) == 0.0

    @pytest.mark.parametrize("d", [0.2, 0.582, 1.5])
    def test_fp_round_trip_is_cut_invariant(self, d):
        """Mirror measured in FDTD over d um of straight guide (round trip at beta_F),
        arm of L - d on beta_ref: with the stub correction the round trip is
        r0 exp(2i beta_ref L) wherever the mirror's reference plane sits."""
        from beef.calibration import stub_phase
        L, r0 = 53.08, 0.95 * np.exp(0.3j)
        bf, br = _beta(BETA_F[:1])[:, 0], _beta(BETA_R[:1])[:, 0]
        r_fdtd = r0 * np.exp(2j * bf * d)
        arm = np.exp(1j * br * (L - d))
        rho_corr = r_fdtd * stub_phase(br, bf, 2 * d) * arm ** 2
        assert np.allclose(rho_corr, r0 * np.exp(2j * br * L))
        rho_old = r_fdtd * arm ** 2          # without the correction it depends on d
        assert not np.allclose(rho_old, r0 * np.exp(2j * br * L))


class TestConstrainedFit:
    """fit_constrained_correction: absolute-beta targets, differential constraints."""

    def _pair(self, dp_true, diff_extra=0.0):
        from beef.calibration import CrossSectionData, mode_targets
        wl = np.linspace(1.53, 1.565, 7)
        beta_ref = 2 * np.pi * np.array([2.50, 2.45])[None, :] / wl[:, None]
        # core shifts both modes nearly equally; clad shifts mode 1 more (moves the
        # differential), width does both
        jac = np.broadcast_to(np.array([[0.62, 0.25, 1.0], [0.60, 0.29, 1.1]]),
                              (len(wl), 2, 3)) * 4.0
        beta_fdtd = beta_ref + jac @ dp_true
        beta_fdtd[:, 1] += diff_extra       # a part no parameter can explain
        return CrossSectionData("pair", wl, beta_ref, beta_fdtd, np.array(jac),
                                mode_targets("absolute", wl, 2))

    def test_constraint_binds_and_costs_absolute_fit(self):
        from beef.calibration import (CrossSectionData, differential_targets,
                                      differential_tolerance, fit_constrained_correction,
                                      mode_targets)
        # an absolute error common to both modes that dn_core (which also moves the
        # differential) is the only free parameter to absorb
        d0 = self._pair(np.zeros(3))
        jac = np.array(d0.jac)
        jac[:, :, 0] = np.array([2.48, 1.60])
        d = CrossSectionData("pair", d0.wavelengths, d0.beta_ref, d0.beta_ref + 0.004, jac,
                             mode_targets("absolute", d0.wavelengths, 2))
        kw = dict(platform="T", resolution=80, band=(1.53, 1.565), ridge=0.0,
                  fit_params=("dn_core",))
        t = differential_targets("coupler", d.wavelengths, 2)
        free = fit_constrained_correction([d], None, **kw)
        after_free = max(abs(x(d.beta_fdtd - d.beta_ref - d.jac @ np.asarray(free.dp_equiv)))
                         for x in t)
        tol = differential_tolerance(d, t, factor=2.0, noise=5e-4)
        assert tol == pytest.approx(5e-4)         # before is 0, so the noise floor sets it
        assert after_free > 2 * tol               # unconstrained breaks the differential
        con = fit_constrained_correction([d], {"pair": (t, tol)}, **kw)
        lo = con.leftover["pair"]
        assert lo["diff_max_before"] == pytest.approx(0.0, abs=1e-15)
        assert lo["diff_max_after"] <= tol * (1 + 1e-6)
        assert free.leftover["pair"]["targets_rms_after"] < lo["targets_rms_after"]
        assert con.correction[1:] == [0.0, 0.0]   # clad and width not fitted

    def test_exact_model_is_recovered_within_constraint(self):
        from beef.calibration import differential_targets, fit_constrained_correction
        dp = np.array([0.003, -0.002, 0.0])
        d = self._pair(dp)
        t = differential_targets("coupler", d.wavelengths, 2)
        c = fit_constrained_correction([d], {"pair": (t, 1e-6)}, platform="T", resolution=80,
                                       band=(1.53, 1.565), fit_params=("dn_core", "dn_clad"),
                                       ridge=0.0)
        assert np.allclose(c.correction[:2], -dp[:2], atol=2e-5)
        assert c.leftover["pair"]["targets_rms_after"] < 1e-4

    def test_implausible_flag(self):
        from beef.calibration import PlatformCorrection, is_plausible
        rec = PlatformCorrection("T", 40, (1.53, 1.565), ("dn_core", "dn_clad", "width_bias"),
                                 [0, 0, 0], [-0.01, 0.02, 0.0], [])
        assert not is_plausible(rec)              # dn_clad beyond 0.5% of n_SiO2
        rec.correction = [-0.014, 0.003, 0.0008]
        assert is_plausible(rec)
