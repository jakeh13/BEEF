"""EMESolver(eps_averaging=...): MPB ModeSolver with subpixel averaging for mode_solver="meep"
(BEEF #39), and the cache keys of the unaveraged path (unchanged)."""
from __future__ import annotations

import tempfile

import numpy as np
import pytest

import beef.solvers.eme as E
from beef import MMI, SOI_220, EMESolver, FDTDSolver, HybridSolver
from beef.cache.store import _hash_config

# EME cache-config hashes computed with the code BEFORE eps_averaging existed (revision-comphy
# d0ae514, detached worktree) for the fixed solver/geometry/call set in _hashes(). The
# unaveraged "meep" path and every tidy3d/auto path must keep them byte-identical so existing
# caches still hit.
OLD_HASHES = {
    "meep/solve_section": "6b9ce2bf39c49d78",
    "meep/solve_section_length_sweep": "553bcf3d88e5cbad",
    "meep/solve": "125a5133ae3c52ad",
    "meep/solve_length_sweep": "570f1a5bd0f5011f",
    "tidy3d/solve_section": "38b740d19baa37e6",
    "tidy3d/solve_section_length_sweep": "1b272be423cdcf47",
    "tidy3d/solve": "1b18e5997929e9ac",
    "tidy3d/solve_length_sweep": "b41b6e336ae9dabd",
    "auto/solve_section": "38b740d19baa37e6",
    "auto/solve_section_length_sweep": "1b272be423cdcf47",
    "auto/solve": "1b18e5997929e9ac",
    "auto/solve_length_sweep": "b41b6e336ae9dabd",
    "auto_claimed/solve_section": "6b9ce2bf39c49d78",
    "auto_claimed/solve_section_length_sweep": "553bcf3d88e5cbad",
    "auto_claimed/solve": "125a5133ae3c52ad",
    "auto_claimed/solve_length_sweep": "570f1a5bd0f5011f",
}


class _Stop(Exception):
    pass


def _hashes(monkeypatch, eps):
    rec = []

    def fake_lookup(save_dir, config, *a, **k):
        rec.append(config)
        raise _Stop
    monkeypatch.setattr(E, "lookup", fake_lookup)
    g = MMI(n_inputs=1, n_outputs=2, mm_length=10.0, mm_width=2.0, waveguide_width=0.45,
            taper_length=2.0, taper_width=0.8, waveguide_offset=0.5, waveguide_height=0.22)
    wl = np.array([1.54, 1.55, 1.56])
    out = {}
    for name, ms, claim in [("meep", "meep", False), ("tidy3d", "tidy3d", False),
                            ("auto", "auto", False), ("auto_claimed", "auto", True)]:
        for meth in ["solve_section", "solve_section_length_sweep", "solve",
                     "solve_length_sweep"]:
            kw = {} if eps is None else {"eps_averaging": eps}
            s = EMESolver(num_modes=[1, 6, 1], num_cells=[1, 1, 1], lengths=[2.0, 10.0, 2.0],
                          oxide_width=4.0, oxide_height=1.5, res=20.0, material_stack=SOI_220,
                          mode_solver=ms, **kw)
            if claim:
                s._use_meep_modes()
            rec.clear()
            d = tempfile.mkdtemp()
            with pytest.raises(_Stop):
                if meth == "solve_section":
                    s.solve_section(g, wl, -1.0, 1.0, 2, 2, save_dir=d)
                elif meth == "solve_section_length_sweep":
                    s.solve_section_length_sweep(g, wl, -1.0, 1.0, np.array([1.0, 2.0]), 2, 2,
                                                 save_dir=d)
                elif meth == "solve":
                    s.solve(g, wl, save_dir=d)
                else:
                    s.solve_length_sweep(g, wl, np.array([9.0, 10.0]), sweep_region=1,
                                         save_dir=d)
            out[f"{name}/{meth}"] = _hash_config(rec[0])
    return out


class TestCacheKeys:
    def test_off_path_hashes_unchanged(self, monkeypatch):
        assert _hashes(monkeypatch, False) == OLD_HASHES

    def test_averaged_path_rekeys_only_meep(self, monkeypatch):
        new = _hashes(monkeypatch, None)          # default: eps_averaging=True
        for k, old in OLD_HASHES.items():
            if k.startswith(("meep/", "auto_claimed/")):
                assert new[k] != old, k
            else:
                assert new[k] == old, k           # tidy3d / unresolved auto: untouched


def _eme(**kw):
    return EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], material_stack=SOI_220, **kw)


class TestDispatch:
    def test_default_is_averaged(self):
        assert _eme().eps_averaging is True
        assert _eme(mode_solver="meep")._mpb_averaging()
        assert not _eme(mode_solver="meep", eps_averaging=False)._mpb_averaging()
        assert not _eme(mode_solver="tidy3d")._mpb_averaging()

    @pytest.mark.parametrize("eps, expect", [(True, "mpb"), (False, "meep")])
    def test_routes(self, monkeypatch, eps, expect):
        import meow
        from beef.solvers import _mpb_modes
        called = []
        monkeypatch.setattr(_mpb_modes, "compute_modes_mpb",
                            lambda cs, num_modes: called.append("mpb") or [])
        monkeypatch.setattr(meow, "compute_modes_meep",
                            lambda cs, num_modes: called.append("meep") or [])
        _eme(mode_solver="meep", eps_averaging=eps)._solve_modes_raw("cs", 2)
        assert called == [expect]

    def test_hybrid_auto_picks_averaged_path(self):
        e = _eme()
        f = lambda: FDTDSolver(res=10, material_stack=SOI_220)  # noqa: E731
        HybridSolver(solvers=[f(), e, f()], boundaries=[-3, -1, 1, 3], interface_modes=[2, 2])
        assert e.mode_solver == "meep" and e._mpb_averaging()


def _strip_modes(eps, res=20.0, n=2):
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, 0.45)], length=2.0, waveguide_height=0.22)
    s = EMESolver(num_modes=[n], num_cells=[1], lengths=[1.0], oxide_width=3.0,
                  oxide_height=1.5, res=res, material_stack=SOI_220, mode_solver="meep",
                  eps_averaging=eps)
    modes, _ = s.section_modes(g, 1.55, -0.5, 0.5, n)
    return modes


class TestPhysics:
    """220x450 nm SOI strip at res 20 (seconds). Reference: meow-Tidy3D local, res 200,
    TE0 n_eff 2.3549 at 1.55 um on this window (res 100: 2.3547). Measured at res 20:
    averaged 2.3259, get_eigenmode 2.2291."""

    def test_averaged_is_closer_and_same_basis(self):
        from meow.mode import inner_product
        avg, raw = _strip_modes(True), _strip_modes(False)
        assert avg[0].Ex.shape == raw[0].Ex.shape
        n_ref = 2.3549
        assert abs(avg[0].neff.real - n_ref) < 0.5 * abs(raw[0].neff.real - n_ref)
        assert abs(avg[0].neff.real - n_ref) < 0.03
        # Same field grid, same conventions: the TE0 fields agree with get_eigenmode's.
        eta = abs(inner_product(avg[0], raw[0])) / np.sqrt(
            abs(inner_product(avg[0], avg[0])) * abs(inner_product(raw[0], raw[0])))
        assert eta > 0.98


def _body_modes(width, n=8, res=20.0):
    """Multimode 2x2-MMI-like body (symmetric about its axis) at res 20, fixed window."""
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(0.0, width)], length=2.0, waveguide_height=0.22)
    s = EMESolver(num_modes=[n], num_cells=[1], lengths=[1.0], oxide_width=5.0,
                  oxide_height=1.5, res=res, material_stack=SOI_220, mode_solver="meep",
                  eps_averaging=True)
    return s.section_modes(g, 1.55, -0.5, 0.5, n)[0]


def _max_field_diff(a, b):
    return max(float(np.max(np.abs(np.asarray(getattr(x, c)) - np.asarray(getattr(y, c)))))
               for x, y in zip(a, b) for c in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz"))


class TestDeterministicGauge:
    """Phase B (tapered 2x2, 1d3e4d0): MPB's clock-seeded start fields gave every solve its
    own per-mode signs, so a re-solved cross-section (interface gauge alignment, per-cell
    reference fields, mode memos) no longer matched the body's basis. Measured on this body
    before the fix: a repeat solve flipped mode 5 (fields off by 8.9), and 6 of 10 modes
    flipped sign between widths 3.00 and 3.02 um."""

    def test_repeat_solves_identical(self):
        a = _body_modes(3.0)
        _body_modes(3.3, n=4)        # unrelated solve in between: no state carried over
        b = _body_modes(3.0)
        assert [complex(m.neff) for m in a] == [complex(m.neff) for m in b]
        assert _max_field_diff(a, b) <= 1e-12

    def test_gauge_convention(self):
        from beef.solvers._mpb_modes import fix_mode_gauge
        for m in _body_modes(3.0):
            s2 = complex(np.sum(np.asarray(m.Ex) ** 2 + np.asarray(m.Ey) ** 2))
            assert s2.real > 0 and abs(s2.imag) < 1e-9 * abs(s2)    # E_t real
            assert _max_field_diff([m], [fix_mode_gauge(m)]) < 1e-12  # idempotent

    def test_smooth_taper_overlaps_positive(self):
        from meow.mode import inner_product
        cells = [_body_modes(w) for w in (3.00, 3.02, 3.04)]
        for left, right in zip(cells, cells[1:]):
            for a, b in zip(left, right):
                assert inner_product(a, b).real > 0.99

    def test_cache_tag_marks_gauge_fix(self, monkeypatch):
        """Entries written by the clock-seeded solve (tag "mpb") are never reused."""
        e = _eme(mode_solver="meep")
        assert e._cache_config_extra("solve_section") == {"mode_eps_averaging": "mpb-real-parity"}


def _twin_modes(deterministic=True):
    """Twin 0.556 um guides 1.5 um apart (the narrow end of the 2x2's twin input tapers):
    the even/odd pair is 9e-6 apart in n_eff."""
    from meep import mpb
    from beef.geometry.uniform import UniformCrossSection
    g = UniformCrossSection([(-0.75, 0.556), (0.75, 0.556)], length=2.0, waveguide_height=0.22)
    s = EMESolver(num_modes=[4], num_cells=[1], lengths=[1.0], oxide_width=5.0,
                  oxide_height=1.5, res=20.0, material_stack=SOI_220, mode_solver="meep",
                  eps_averaging=True)
    orig = mpb.ModeSolver.__init__

    def init(self, *a, **k):
        orig(self, *a, **{**k, "deterministic": deterministic})
    mpb.ModeSolver.__init__ = init
    try:
        return s.section_modes(g, 1.53, -0.5, 0.5, 4)[0]
    finally:
        mpb.ModeSolver.__init__ = orig


class TestNearDegeneratePair:
    """Root-finding band b with the eigensolver block ending at b left b mixed with a
    near-degenerate partner b+1 (6 % on the 2x2 taper, start-vector dependent; up to 11 pp
    in T). Guard bands put the partner in the block; the modes no longer depend on the
    start vector."""

    def test_start_vector_independent(self):
        import time
        from meow.mode import inner_product
        a = _twin_modes(True)
        time.sleep(1.05)                      # MPB seeds rand() from time(NULL) otherwise
        b = _twin_modes(False)
        assert [abs(complex(inner_product(x, y))) for x, y in zip(a, b)] == pytest.approx(
            [1.0] * len(a), abs=1e-5)


def _mix(modes, i, j, U):
    """Modes i, j replaced by U-combinations of themselves (all six components)."""
    from meow.mode import Mode
    out = list(modes)
    a, b = modes[i], modes[j]
    for k, (ca, cb) in zip((i, j), U):
        out[k] = Mode(neff=modes[k].neff, cs=a.cs,
                      **{c: ca * np.asarray(getattr(a, c)) + cb * np.asarray(getattr(b, c))
                         for c in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz")})
    return out


def _parity(m):
    ex, ey = np.asarray(m.Ex), np.asarray(m.Ey)
    return float(np.sum(np.conj(ex) * (-ex[::-1, :]) + np.conj(ey) * ey[::-1, :]).real
                 / np.sum(np.abs(ex) ** 2 + np.abs(ey) ** 2))


class TestMixedClusters:
    """realify_mixed_clusters: MPB returned near-degenerate pairs as complex mixes (twin tapers
    of the waisted 2x2, realness 0.65-0.95) or, on mirror-symmetric sections, as small real
    rotations of opposite-parity modes (parity 0.9997). meow's unconjugated interface overlaps
    are invariant to neither (T 0.07 instead of 0.44 per port, +-5.3 deg mirror split)."""

    def test_returned_modes_real_and_parity_pure(self):
        from beef.solvers._mpb_modes import _realness
        for m in _twin_modes():
            assert _realness(m) > 0.998          # unmixed modes sit at 0.999+ (discretization)
            assert abs(_parity(m)) > 0.9999

    @pytest.mark.parametrize("U", [
        np.array([[np.sqrt(0.6), 1j * np.sqrt(0.4)], [1j * np.sqrt(0.4), np.sqrt(0.6)]]),
        np.array([[np.cos(0.1), np.sin(0.1)], [-np.sin(0.1), np.cos(0.1)]]),
        np.array([[0.9, 0.3 + 0.3j], [-0.3 + 0.3j, 0.9]]) / np.sqrt(0.81 + 0.18),
    ], ids=["complex", "real-rotation", "general"])
    def test_mixed_pair_restored(self, U):
        from meow.mode import inner_product
        from beef.solvers._mpb_modes import _realness, realify_mixed_clusters
        ref = _twin_modes()
        fixed = realify_mixed_clusters(_mix(ref, 0, 1, U))
        for k in (0, 1):
            assert _realness(fixed[k]) > 0.9999
            assert abs(_parity(fixed[k])) > 0.999
            assert abs(complex(inner_product(fixed[k], ref[k]))) == pytest.approx(1.0, abs=2e-3)
            assert complex(fixed[k].neff) == complex(ref[k].neff)
        G = np.array([[complex(inner_product(a, b)) for b in fixed[:2]] for a in fixed[:2]])
        assert np.allclose(G, np.eye(2), atol=1e-9)

    def test_clean_modes_unchanged(self):
        from beef.solvers._mpb_modes import realify_mixed_clusters
        ref = _body_modes(3.0)
        assert _max_field_diff(ref, realify_mixed_clusters(ref)) < 1e-9

    def test_asymmetric_section_keeps_basis(self):
        """No mirror symmetry: the parity step must not touch an off-axis guide's modes."""
        from beef.geometry.uniform import UniformCrossSection
        from beef.solvers._mpb_modes import _parity_projected
        g = UniformCrossSection([(0.75, 1.0)], length=2.0, waveguide_height=0.22)
        s = EMESolver(num_modes=[4], num_cells=[1], lengths=[1.0], oxide_width=5.0,
                      oxide_height=1.5, res=20.0, material_stack=SOI_220, mode_solver="meep",
                      eps_averaging=True)
        modes = s.section_modes(g, 1.55, -0.5, 0.5, 4)[0]
        assert _parity_projected(modes[:2]) is None

    @pytest.mark.slow
    def test_waisted_2x2_mirror_symmetric(self):
        """Full-device EME of the waisted 2x2 at res 20 (reduced cells): mirror-image bar
        responses equal, bar/cross phase -90 deg (before: T 0.07, mirror pair 98 deg apart)."""
        mmi = MMI(n_inputs=2, n_outputs=2, mm_length=22.0, mm_width=2.8, body_waist_width=2.24,
                  body_waist_length=6.0, body_transition_length=5.0, waveguide_width=0.45,
                  taper_length=4.0, taper_width=1.3, waveguide_offset=1.5, waveguide_height=0.22)
        s = EMESolver(num_modes=[1, 7, 15, 15, 15, 15, 15, 7, 1],
                      num_cells=[1, 5, 1, 4, 1, 4, 1, 5, 1],
                      lengths=[0.5, 4, 3, 5, 6, 5, 3, 4, 0.5], oxide_width=5.0, oxide_height=1.5,
                      res=20.0, material_stack=SOI_220, mode_solver="meep", eps_averaging=True)
        wl = np.array([1.5475])
        c = {io: complex(np.asarray(s.solve(mmi, wl, ports=["p"], input_idx=io[0],
                                            output_idx=io[1]).coeff("p"))[0])
             for io in ((1, 1), (1, 0), (0, 0))}
        assert abs(c[(1, 1)]) ** 2 == pytest.approx(0.439, abs=0.01)
        assert abs(c[(1, 0)]) ** 2 == pytest.approx(0.443, abs=0.01)
        assert abs(c[(1, 1)] / c[(0, 0)] - 1) < 1e-3
        assert np.degrees(np.angle(c[(1, 0)] / c[(1, 1)])) == pytest.approx(-89.5, abs=0.5)

    @pytest.mark.slow
    def test_off_axis_taper_does_not_stall(self):
        """An off-axis 15-cell taper: cell 6's root finder jumped from k = 0.32 to the bracket
        end 2.36 warm-started and the eigensolver stalled (> 20 min). Restarting from random
        fields on large jumps solves it in seconds; on- and off-axis give the same T."""
        import time
        from beef.geometry.taper import Taper
        T = {}
        for y in (0.0, 0.75):
            g = Taper(length=4.0, width_start=0.45, width_end=1.3, waveguide_height=0.22,
                      y_start=y, y_end=y)
            s = EMESolver(num_modes=[1, 7, 1], num_cells=[1, 15, 1], lengths=[0.5, 4.0, 0.5],
                          oxide_width=5.0, oxide_height=1.5, res=20.0, material_stack=SOI_220,
                          mode_solver="meep", eps_averaging=True)
            t0 = time.time()
            T[y] = abs(complex(np.asarray(s.solve(g, np.array([1.5475]), ports=["p"]).coeff("p"))[0])) ** 2
            assert time.time() - t0 < 600
        assert T[0.75] == pytest.approx(T[0.0], abs=1e-4)   # parity step acts on-axis only
