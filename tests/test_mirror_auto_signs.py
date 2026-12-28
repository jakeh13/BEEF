"""MirrorSpec(mode_signs="auto"): the parity vector from interface-mode symmetry.

Reviewer comment 4b asked why the per-mode parity vector of the cross-path
mirror reuse is measured from a two-arm FDTD run rather than read off the
eigenmode symmetry. It can be read off: for a cross-section mirror-symmetric
about y = a, each interface eigenmode is even or odd, and the coefficient a
mode picks up when the launch moves to the mirror arm keeps or flips sign
with it. These tests pin

  * the parity formula itself on synthetic fields (TE-like even/odd modes,
    a TM-like mode, a mixed pair that must be refused, a non-symmetric grid);
  * the HybridSolver wiring: "auto" resolves to the same vector the explicit
    form takes, from the PARTNER section's output interface, once per device;
  * (slow, real meep) the directional coupler's supermodes -> [+1, -1].

The 2x2 MMI's 14-mode vector and the coupler/FP vectors against cached
two-arm FDTD are validated at full resolution on the cluster (see the PR).
"""
from __future__ import annotations

import numpy as np
import pytest

from beef.solvers.hybrid import (HybridSolver, MirrorSpec, interface_mode_parities,
                                 mirror_mode_parities)

N_WL = 5
WAVELENGTHS = np.linspace(1.530, 1.565, N_WL)

_Y = (np.arange(40) - 19.5) * 0.1      # cell centres, symmetric about 0
_Z = (np.arange(6) - 2.5) * 0.1
_YY, _ZZ = np.meshgrid(_Y, _Z, indexing="ij")


def _te(order, axis=0.0, phase=0.0):
    """TE-like mode n: E_y ~ Hermite-Gauss of `order` in y (parity (-1)^n),
    plus a weak E_z of the opposite parity, as a real guided TE mode has."""
    u = _YY - axis
    h = np.polynomial.hermite.hermval(u, [0] * order + [1])
    ey = h * np.exp(-u ** 2) * np.exp(-_ZZ ** 2 / 0.05)
    ez = 0.1 * np.gradient(ey, _Y, axis=0)
    return ey * np.exp(1j * phase), ez * np.exp(1j * phase)


def _tm0():
    """TM-like fundamental: E_z even in y, weak odd E_y."""
    ez = np.exp(-_YY ** 2) * np.exp(-_ZZ ** 2 / 0.05)
    ey = 0.1 * np.gradient(ez, _Y, axis=0)
    return ey, ez


def _stack(modes):
    return dict(Ey=np.stack([m[0] for m in modes]), Ez=np.stack([m[1] for m in modes]))


class TestParityFormula:
    def test_te_ladder_alternates(self):
        signs, ratios = mirror_mode_parities(_stack([_te(n) for n in range(5)]), _Y)
        assert signs.tolist() == [1, -1, 1, -1, 1]
        assert np.all(np.abs(ratios) > 0.999)

    def test_phase_gauge_does_not_matter(self):
        signs, ratios = mirror_mode_parities(
            _stack([_te(0, phase=1.1), _te(1, phase=-2.3)]), _Y)
        assert signs.tolist() == [1, -1]
        assert np.all(np.abs(ratios) > 0.999)

    def test_tm_like_mode_takes_the_vector_reflection_sign(self):
        """E_z does not flip under y -> -y while E_y does, so relative to a
        TE launch an even-E_z TM0 carries -1. This is what makes the 2x2 MMI's
        vector stop alternating once TM modes enter its 14-mode basis."""
        signs, ratios = mirror_mode_parities(_stack([_te(0), _tm0()]), _Y)
        assert signs.tolist() == [1, -1]
        assert np.all(np.abs(ratios) > 0.999)

    def test_mixed_pair_is_refused(self):
        e, o = _te(0), _te(1)
        mix = tuple((a + b) / np.sqrt(2) for a, b in zip(e, o))
        with pytest.raises(ValueError, match="not clearly even or odd"):
            mirror_mode_parities(_stack([e, mix]), _Y)

    def test_off_centre_axis(self):
        y = _Y + 0.7
        signs, _ = mirror_mode_parities(_stack([_te(0), _te(1)]), y, axis=0.7)
        assert signs.tolist() == [1, -1]

    def test_non_symmetric_grid_is_refused(self):
        with pytest.raises(ValueError, match="not symmetric"):
            mirror_mode_parities(_stack([_te(0)]), _Y + 0.03)


class _FieldSolver:
    """FDTD-type stand-in: scripted section matrix + section_mode_fields()."""

    def __init__(self, matrix, modes=None, sim_width=4.0, sim_height=0.6, res=10.0):
        self.matrix = np.asarray(matrix, dtype=complex)
        self.modes = modes
        self.sim_width, self.sim_height, self.res = sim_width, sim_height, res
        self.field_calls = []

    def solve_section(self, geometry, wavelengths, x0, x1, n_modes_in, n_modes_out,
                      stub_left=0.0, stub_right=0.0, **kwargs):
        return np.broadcast_to(self.matrix, (len(wavelengths),) + self.matrix.shape).copy()

    def section_mode_fields(self, geometry, wavelength, x0, x1, n_modes, y_grid, z_grid,
                            pad=None, **kwargs):
        self.field_calls.append(dict(x=(x0 + x1) / 2, wl=wavelength, pad=pad, kw=kwargs))
        yy, zz = np.meshgrid(y_grid, z_grid, indexing="ij")
        out = {k: np.zeros((n_modes,) + yy.shape, dtype=complex)
               for k in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz")}
        for n, (kind, order) in enumerate(self.modes[:n_modes]):
            h = np.polynomial.hermite.hermval(yy, [0] * order + [1]) * np.exp(-yy ** 2) \
                * np.exp(-zz ** 2 / 0.02)
            out["Ey" if kind == "te" else "Ez"][n] = h
        return dict(neff=np.linspace(2.5, 2.0, n_modes), **out)


class TwoArmGeometry:
    def width_at(self, x, **kw):
        return 0.45

    def center_at(self, x, **kw):
        arm = kw.get("input_idx" if x < 0 else "output_idx", 1)
        return 0.75 if arm == 1 else -0.75


_B = [-18.0, -13.75, 13.75, 18.0]
_CROSS = [{"input_idx": 1}, {}, {"output_idx": 0}]
# TE0 TE1 TE2 TM0 TE3: parity +1 -1 +1 -1 -1
_MODES = [("te", 0), ("te", 1), ("te", 2), ("tm", 0), ("te", 3)]
_EXPECTED = np.array([1, -1, 1, -1, -1])


def _chain(n=5, seed=3):
    rng = np.random.default_rng(seed)
    draw = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)  # noqa: E731
    return (_FieldSolver(draw(n, 1), _MODES), _FieldSolver(draw(n, n)),
            _FieldSolver(draw(1, n), _MODES))


def _solve(chain, signs, cache=None):
    spec = MirrorSpec(section=0, partner_kwargs={"input_idx": 0}, mode_signs=signs)
    hs = HybridSolver(solvers=list(chain), boundaries=_B, interface_modes=[5, 5],
                      mirror_pairs={2: spec})
    res = hs.solve(TwoArmGeometry(), WAVELENGTHS, port="cross", geometry_kwargs=_CROSS,
                   cache=cache if cache is not None else {})
    return hs, res.coeff(port="cross", in_mode=1, out_mode=1)


class TestHybridWiring:
    def test_auto_equals_the_explicit_vector(self):
        chain = _chain()
        hs, auto = _solve(chain, "auto")
        _, explicit = _solve(chain, _EXPECTED)
        np.testing.assert_array_equal(hs.last_mode_signs[2]["signs"], _EXPECTED)
        np.testing.assert_allclose(auto, explicit, rtol=0, atol=0)

    def test_auto_differs_from_a_wrong_vector(self):
        chain = _chain()
        _, auto = _solve(chain, "auto")
        _, flat = _solve(chain, np.ones(5))
        assert np.max(np.abs(auto - flat)) > 1e-3

    def test_samples_the_partners_output_interface_once(self):
        chain = _chain()
        hs, _ = _solve(chain, "auto")
        calls = chain[0].field_calls
        assert len(calls) == 1
        assert calls[0]["x"] == pytest.approx(_B[1])
        assert calls[0]["wl"] == pytest.approx(WAVELENGTHS[N_WL // 2])
        assert calls[0]["kw"] == {"input_idx": 1}
        assert calls[0]["pad"] == pytest.approx(0.1)
        assert chain[2].field_calls == [], "the mirrored section was sampled"
        hs.solve(TwoArmGeometry(), WAVELENGTHS, port="cross", geometry_kwargs=_CROSS, cache={})
        assert len(calls) == 1, "parity not memoized across solves"

    def test_asymmetric_interface_raises_naming_the_section(self):
        chain = _chain()
        chain[0].modes = [("te", 0)] * 5
        orig = chain[0].section_mode_fields

        def lopsided(*a, **k):
            out = orig(*a, **k)
            out["Ey"][2] = out["Ey"][2] * (1 + np.linspace(-1, 1, out["Ey"].shape[1]))[None, :, None]
            out["Ey"][2] += 2 * np.roll(out["Ey"][2], 8, axis=0)
            return out
        chain[0].section_mode_fields = lopsided
        with pytest.raises(ValueError, match=r"mirror_pairs\[2\].*mode 2"):
            _solve(chain, "auto")


class TestSpecValidation:
    def test_unknown_string_rejected(self):
        with pytest.raises(ValueError, match="only string value is 'auto'"):
            MirrorSpec(section=0, partner_kwargs={"input_idx": 0}, mode_signs="measured")

    def test_auto_needs_partner_kwargs(self):
        with pytest.raises(ValueError, match="without partner_kwargs"):
            MirrorSpec(section=0, mode_signs="auto")

    def test_ratio_bound(self):
        with pytest.raises(ValueError, match="parity_min_ratio"):
            MirrorSpec(section=0, partner_kwargs={"input_idx": 0}, mode_signs="auto",
                       parity_min_ratio=1.5)

    def test_explicit_vector_path_unchanged(self):
        spec = MirrorSpec(section=0, partner_kwargs={"input_idx": 0}, mode_signs=[1, -1])
        assert not spec.is_auto
        np.testing.assert_array_equal(spec.signs_array, [1.0, -1.0])


@pytest.mark.slow
def test_directional_coupler_supermodes_real_meep():
    """Real get_eigenmode() fields of the coupler's coupled-pair cross-section
    (SOI_220, 0.45 µm guides, 0.25 µm gap), coarse grid: even, odd -> +1, -1."""
    pytest.importorskip("meep")
    from beef import FDTDSolver, DirectionalCoupler
    from beef.materials import SOI_220
    dc = DirectionalCoupler(waveguide_width=0.45, gap=0.25, coupling_length=10.0,
                            bend_length=9.0, waveguide_offset=3.0, bend_type="euler",
                            waveguide_height=0.22)
    solver = FDTDSolver(res=20.0, sim_width=6.0, sim_height=1.5, dpml=0.5, three_d=True,
                        material_stack=SOI_220)
    x_iface = -dc.coupling_length / 2 + 0.25
    signs, ratios = interface_mode_parities(solver, dc, 1.55, x_iface, 2, input_idx=0)
    assert signs.tolist() == [1, -1]
    assert np.all(np.abs(ratios) > 0.99)
