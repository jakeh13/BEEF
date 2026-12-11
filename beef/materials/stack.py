# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""MaterialStack: single source of truth for waveguide core/cladding layer
definitions.

Replaces the per-script layer-extrusion and meow-to-meep material-conversion
helpers that were duplicated across every master and sweep script.

Originally Si-core/SiO2-clad only; generalized 2026-08-03 to any core/clad
pair in `_SELLMEIER` via `core_kind`/`clad_kind`. `SOI_160`/
`SOI_220` are unaffected (still Si/SiO2, still the codebase's default); `si_*`
method names on `MaterialStack` are now aliases for the generalized `core_*`
names, kept so no existing caller had to change.
"""
from __future__ import annotations

import math
from typing import Any, Dict, NamedTuple, Optional

import numpy as np

# ---------------------------------------------------------------------------
# One dispersion model per material, shared by BOTH engines.
#
# Sellmeier coefficients as (eps_inf, ((resonance_wl_um, strength), ...)), so
#
#     eps(l) = eps_inf + SUM_i  sigma_i * l^2 / (l^2 - lambda_i^2)
#
# These are lifted from meep's own materials library, converting its Lorentzian
# form (frequency = 1/lambda_i, gamma = 0) into wavelength terms.
#
# ⚠ "verified to reproduce `meep.materials.Si` / `fused_quartz` to 4e-16 over
# 1.4-1.7 um" is what this comment claimed until 2026-08-03, and it was NEVER
# TESTED. It is now, and it is **false for silicon**: term 2's sigma is written
# here to 7 significant figures (0.003043475) where meep carries 8
# (0.0030434748), which puts n_Si up to **8.35e-11** off the library over
# 1.4-1.7 um. SiO2 and Si3N4 do hold at machine precision (<1e-14, measured).
#
# NOT corrected, deliberately: 8.35e-11 is ~7 orders below anything modelled
# here, but the fix moves `resolved_si_index`/`resolved_si_reparam` in their 9th
# decimal and would restale every dispersive cache entry and all four goldens.
# Do it during a scheduled regeneration, not on its own. Guarded either way by
# `tests/test_material_reparam.py::TestSellmeierMatchesMeepLibrary`, which pins
# the current drift so a real coefficient change still trips.
#
# Holding the numbers here rather than importing them means meow
# and meep are driven from one source instead of two, which is the whole point:
# before 2026-07-28 the EME interpolated meow's sampled tables while the FDTD
# froze a single snapped index, and nothing kept the two consistent.
#
#   Si    - Salzberg & Villa, JOSA 47, 244 (1957)
#   SiO2  - Malitson, JOSA 55, 1205 (1965), fused silica
#   Si3N4 - K. Luke et al., Optics Letters 40, 4823-26 (2015), via meep's
#           `Si3N4_NIR`; see the block comment below before touching it.
#
# meow's own `silicon_oxide` table *is* Malitson: they agree to 0.00000 across
# 1.50-1.60 um. Its `silicon` table is a different, noisier source sitting
# ~0.002 above Salzberg, so adopting this model shifts n_Si by that much —
# a deliberate change, not a refactor. It buys a smooth analytic n(lambda)
# where the table had only two samples between 1.45 and 1.65 um.
#
# ---------------------------------------------------------------------------
# SILICON NITRIDE, added 2026-08-03 for the 300 nm SiN platform.
#
# ⚠ THREE nitride models ship with meep and ONLY `Si3N4_NIR` is usable here.
# Reaching for the one called plainly `Si3N4` because of its name is a silent
# error, so the alternatives are recorded rather than left to be rediscovered:
#
#   meep model      valid wl (um)    gamma      verdict
#   Si3N4           0.230 - 0.830    1.4413     NO - visible-range fit, AND
#                                               lossy: a nonzero gamma is not
#                                               representable in this lossless
#                                               (eps_inf, ((lam_i, sigma_i),..))
#                                               form at all. Raises
#                                               out-of-range at 1.31/1.55 um.
#   Si3N4_VISNIR    0.207 - 1.240    0          NO - upper edge is below the
#                                               C-band; raises at 1.31/1.55 um.
#   Si3N4_NIR       0.310 - 5.504    0          YES - covers O- and C-band and
#                                               all of _MODEL_RANGE_UM below.
#
# `Si3N4_NIR` has eps_inf = 1 and two gamma=0 Lorentzians, the same convention
# as the two entries above, so this is a direct transcription rather than a
# re-fit: meep writes the poles literally as 0.1353406 um and 1239.842 um.
# MEASURED: reproduces `meep.materials.Si3N4_NIR` to max|dn| = 4.44e-16 across
# _MODEL_RANGE_UM, i.e. machine precision — the same standard the Si/SiO2
# entries are held to. Guarded by
# `tests/test_material_reparam.py::TestSellmeierMatchesMeepLibrary`.
#
# The second term is a far-IR pole with an enormous strength (lam_2 = 1239.842
# um, sigma_2 = 40314). That is how Luke parameterises it; it is numerically
# harmless at telecom and is why this entry has two terms where the other two
# have three. Do NOT "simplify" it away.
#
# n(1.31 um) = 2.003130, n(1.55 um) = 1.996280 — roughly half silicon's index,
# so a SiN/SiO2 stack has ~5.3x less eps contrast than Si/SiO2. Consequences
# for confinement, mode size and the subpixel-averaging gate are NOT settled by
# adding this entry; see the validation doc's part A7.
# ---------------------------------------------------------------------------
_SELLMEIER: Dict[str, Any] = {
    "si": (1.0, ((0.301516485, 10.6684293),
                 (1.13475115, 0.003043475),
                 (1104.0, 1.54133408))),
    "sio2": (1.0, ((0.0684043, 0.6961663),
                   (0.1162414, 0.4079426),
                   (9.896161, 0.8974794))),
    "si3n4": (1.0, ((0.1353406, 3.0249),
                    (1239.842, 40314.0))),
    # congruent LiNbO3, Zelmon, Small & Jundt, JOSA B 14, 3319 (1997), 20 C: n^2 = 1 + sum
    # B_i l^2 / (l^2 - C_i), C_i in um^2 (stored here as sqrt(C_i)). Extraordinary (E along
    # the crystal c / z axis) and ordinary. n_e(1.55) = 2.138, n_o(1.55) = 2.211. BEEF media are
    # isotropic: a stack picks the index its mode sees (x-cut TE propagating along y: "ln_e").
    "ln_e": (1.0, ((0.143073, 2.9804), (0.258070, 0.5981), (20.398039, 8.9543))),
    "ln_o": (1.0, ((0.132816, 2.6734), (0.243187, 1.229), (21.785316, 12.614))),
}

# Range the meow-side sampled copies span, and the range these models are used
# over. Deliberately wider than meep's declared validity for Si (1.36-11 um):
# examples here run the O-band down to 1.26 um, and Salzberg's stated floor is
# the *measurement* range of the 1957 paper, not a pole — the nearest resonance
# in the fit sits at 0.3015 um, so evaluating at 1.26 um is a mild
# extrapolation of a smooth function, 0.001 from meow's own table there
# (against a 0.0028 disagreement in the C-band where both are "valid").
# `meep_medium()` therefore builds the susceptibilities directly rather than
# importing `meep.materials.Si`, whose `valid_freq_range` would raise at
# 1.26 um. NOTE it is currently unused by the solvers -- see `si_medium()` for
# the measurement that sent the FDTD back to a non-dispersive Medium, and what
# has to change before dispersion can be turned on.
_MODEL_RANGE_UM = (1.10, 2.10)
_MEOW_SAMPLES = 2001          # 0.5 nm spacing; interpolation error ~1e-12

_material_cache: Dict[str, Any] = {}


def sellmeier_index(kind: str, wl) -> np.ndarray:
    """n(wl) for "si" or "sio2" from the shared model above. wl in µm."""
    wl = np.asarray(wl, dtype=float)
    if kind == "air":                    # n = 1: cover of air-clad stacks (RibStack)
        return np.ones_like(wl)
    eps_inf, terms = _SELLMEIER[kind]
    return np.sqrt(eps_inf + sum(s * wl**2 / (wl**2 - li**2) for li, s in terms))


def meow_material(kind: str):
    """meow material for `kind`, sampled densely from the shared model.

    A `SampledMaterial` rather than a new analytic `MaterialBase` subclass
    because meow types `Structure3D.material` as a closed union
    (`IndexMaterial | SampledMaterial | TidyMaterial`) — a custom class would
    be rejected or silently coerced. At 0.5 nm spacing the linear
    interpolation meow applies on top is accurate to ~1e-12, far below every
    effect being modelled, so nothing is lost by going through samples.
    """
    key = f"meow:{kind}"
    if key not in _material_cache:
        import meow as mw

        wls = np.linspace(*_MODEL_RANGE_UM, _MEOW_SAMPLES)
        _material_cache[key] = mw.SampledMaterial(
            name=f"beef_{kind}",
            n=sellmeier_index(kind, wls).astype(complex),
            params={"wl": wls},
        )
    return _material_cache[key]


# Pole for the re-parameterised single-Lorentzian fit, as a MULTIPLE of the
# band's upper edge rather than a fixed wavelength.
#
# It cannot be *fitted*: for lam0 >> lambda only the ratio sigma/lam0^2 is
# determined, so a free fit walks that ridge to its bounds. Pinning it makes the
# model linear in the two remaining parameters -- a deterministic lstsq, no
# optimiser in the medium-build path.
#
# **Scaled to the band, because no single global value works.** lam0 sets how
# the permittivity splits between the SMOOTHED eps_inf and the UNSMOOTHED
# susceptibility, and only that split decides whether subpixel averaging still
# works. Larger lam0 fits better but leaves more unsmoothed, biasing n_eff low.
# The conflict is structural, not a preference: SOI_160 over the O-band needs
# lam0 <= 1.60 um to clear the strip gate, while the C-band's own
# near-resonance floor is 1.10 * 1.60 = 1.76 um. Incompatible. Deriving lam0
# from the band removes the conflict, and by construction always clears
# `_REPARAM_MIN_LAM0_RATIO`.
#
# 1.15 measured on every (stack, band) combination the examples use, against a
# 0.002 tolerance -- worst case -0.00141, ~30% margin:
#
#   factor   SOI_220 C   SOI_220 O   SOI_160 C   SOI_160 O
#    1.15     -0.00033    -0.00010    -0.00109    -0.00141   all PASS
#    1.25     -0.00069    -0.00060    -0.00172    -0.00239   SOI_160 O FAILS
#
# SOI_160 is the binding constraint: a 160 nm core confines weakly, so more of
# the mode sits at the Si/SiO2 interface where smoothing acts -- the reverted
# attempt's failure is ~2x larger there (+0.108 vs +0.050). A tolerance met on
# SOI_220 alone does not transfer. Measured by
# `examples/verification/python/verify_item_8_strip_gate.py`.
_REPARAM_LAM0_FACTOR = 1.15
_REPARAM_SAMPLES = 201
# The fitted term blows up as the band approaches lam0, so refuse rather than
# silently return a near-resonant model. The derived lam0 above always clears
# this; the check exists for callers passing lam0 explicitly.
_REPARAM_MIN_LAM0_RATIO = 1.10


def reparam_lam0(wl_band) -> float:
    """The pinned Lorentzian pole (µm) this band's fit should use.

    Derived rather than constant so one rule covers every band — see
    `_REPARAM_LAM0_FACTOR` for why a single global value cannot work.
    """
    wl = np.atleast_1d(np.asarray(wl_band, dtype=float))
    return float(wl.max()) * _REPARAM_LAM0_FACTOR


def reparam_lorentz(kind: str, wl_band, lam0: Optional[float] = None):
    """Fit ``eps(wl) ~= eps_inf + sigma*wl^2/(wl^2 - lam0^2)`` over `wl_band`.

    Returns ``(eps_inf, sigma, max_abs_dn)`` -- the last being the worst
    refractive-index error against the exact Sellmeier model across the band.

    **Why a re-fit rather than an algebraic split.** The obvious approach is
    to "move the bulk of the permittivity into eps_inf". Algebraically
    ``s*wl^2/(wl^2 - li^2) = s + s*li^2/(wl^2 - li^2)``, and that leading `s`
    is exactly what belongs in eps_inf -- but the remainder has an ``li^2``
    numerator, while meep's `LorentzianSusceptibility` is
    ``sigma*f0^2/(f0^2 - f^2)``, which in wavelength is
    ``sigma*wl^2/(wl^2 - lam0^2)`` -- a ``wl^2`` numerator. The exact split is
    therefore not expressible in meep and the model has to be re-fit into the
    form meep *can* represent. That form is what this function returns, so its
    output drops straight into a single `LorentzianSusceptibility`.

    **Per band, not global.** Silicon's telecom dispersion comes from a UV
    resonance at 0.3015 µm and no far-IR Lorentzian reproduces it across the
    whole range the examples span: fitting 1.26-1.70 µm at once gives max |dn|
    ~5.6e-3, worse than the ~2e-3 the dispersion is worth. Per band it is
    ~2e-4 (C-band) to ~4.9e-4 (O-band). This is why the media become a
    per-run quantity -- see `MaterialStack.si_medium()`.

    Reproduced end to end, with the tables, by
    `examples/verification/python/verify_item_8_reparameterisation.py`.
    """
    wl = np.atleast_1d(np.asarray(wl_band, dtype=float))
    if lam0 is None:
        lam0 = reparam_lam0(wl)
    if wl.size == 1:
        raise ValueError(
            "reparam_lorentz() needs a wavelength band, not a single point -- "
            "there is no dispersion to fit across one wavelength."
        )
    if float(wl.max()) * _REPARAM_MIN_LAM0_RATIO > lam0:
        raise ValueError(
            f"band reaches {float(wl.max()):.3f} um, too close to the fitted "
            f"pole lam0={lam0} um: the Lorentzian is near-resonant there and "
            f"the fit would not describe a smooth medium. Need "
            f"lam0 >= {_REPARAM_MIN_LAM0_RATIO} * max(band)."
        )
    grid = np.linspace(float(wl.min()), float(wl.max()), _REPARAM_SAMPLES)
    eps_true = sellmeier_index(kind, grid) ** 2
    basis = np.column_stack(
        [np.ones_like(grid), grid**2 / (grid**2 - lam0**2)])
    (eps_inf, sigma), *_ = np.linalg.lstsq(basis, eps_true, rcond=None)
    n_fit = np.sqrt(basis @ np.array([eps_inf, sigma]))
    max_dn = float(np.max(np.abs(n_fit - sellmeier_index(kind, grid))))
    return float(eps_inf), float(sigma), max_dn


def meep_medium_reparam(kind: str, wl_band, lam0: Optional[float] = None):
    """meep Medium for `kind`, dispersive across `wl_band` AND smoothable.

    The point of the re-parameterisation: `meep_medium()` below puts eps_inf=1
    and the entire index in susceptibilities, which meep leaves unsmoothed --
    the structure has `epsilon diagonal = (1,1,1)`, no contrast for subpixel
    averaging to act on, and that cost +0.0496 in n_eff when it was tried. Here
    eps_inf carries ~100% of the Si/SiO2 contrast, so smoothing is back, and
    the single Lorentzian carries only the wavelength dependence.

    Not cached: unlike `meep_medium()`/`meow_material()` this depends on the
    caller's band, so a global key would collide across runs.
    """
    import meep as mp

    # Resolve the pole BEFORE fitting, so the Lorentzian below is built at the
    # same lam0 the fit used. Deriving it twice, or letting `reparam_lorentz`
    # resolve it internally while this function kept `None`, would silently
    # pair one band's coefficients with another band's pole.
    if lam0 is None:
        lam0 = reparam_lam0(wl_band)
    eps_inf, sigma, _ = reparam_lorentz(kind, wl_band, lam0=lam0)
    return mp.Medium(
        epsilon=eps_inf,
        E_susceptibilities=[
            mp.LorentzianSusceptibility(
                frequency=1.0 / lam0, gamma=0, sigma=sigma)
        ],
    )


def _flat_meow_material(kind: str, wl: float):
    """meow material with a CONSTANT index, pinned at `wl`.

    The EME-side counterpart of the FDTD's frozen `mp.Medium(index=n)`. Built
    as a two-sample `SampledMaterial` with equal endpoints rather than an
    `IndexMaterial` so it stays the same meow type as the dispersive path —
    meow types `Structure3D.material` as a closed union, and keeping one type
    means the frozen and dispersive branches cannot diverge in how meow
    handles them.

    Spans `_MODEL_RANGE_UM` so any `Environment` wavelength the solvers use
    interpolates to exactly this index rather than falling off the end.
    """
    key = f"meow_flat:{kind}:{wl:.9f}"
    if key not in _material_cache:
        import meow as mw

        n = float(sellmeier_index(kind, wl))
        _material_cache[key] = mw.SampledMaterial(
            name=f"beef_{kind}_flat_{wl:.4f}",
            n=np.array([n, n], dtype=complex),
            params={"wl": np.asarray(_MODEL_RANGE_UM, dtype=float)},
        )
    return _material_cache[key]


def meep_medium(kind: str):
    """Dispersive meep Medium for `kind`, from the same coefficients.

    **Not currently used by `MaterialStack.si_medium()`/`sio2_medium()`** —
    turning it on cost 0.0496 in n_eff by disabling subpixel smoothing; see
    `MaterialStack.si_medium()`. Kept because it is correct as a model and is
    the starting point for the ε∞ re-parameterisation that would make
    dispersion usable.

    Built from raw susceptibilities rather than `meep.materials.Si` /
    `fused_quartz` so no `valid_freq_range` is attached — see
    `_MODEL_RANGE_UM` for why the O-band examples need that.
    """
    key = f"meep:{kind}"
    if key not in _material_cache:
        import meep as mp

        eps_inf, terms = _SELLMEIER[kind]
        _material_cache[key] = mp.Medium(
            epsilon=eps_inf,
            E_susceptibilities=[
                mp.LorentzianSusceptibility(frequency=1.0 / li, gamma=0, sigma=s)
                for li, s in terms
            ],
        )
    return _material_cache[key]


class DiagEps(NamedTuple):
    """Diagonal relative permittivity along the device axes (x = propagation, y = in-plane
    transverse, z = surface normal; BEEF #29). A layer table (`fdtdx_layers`) entry's eps is a
    float for an isotropic medium and a DiagEps for a diagonally anisotropic one."""
    xx: float
    yy: float
    zz: float


class FullEps(NamedTuple):
    """Full symmetric relative permittivity tensor in the device frame (x = propagation, y =
    in-plane transverse, z = surface normal; BEEF #30): the diagonal and the three independent
    off-diagonal terms. A layer table entry is a FullEps when a crystal's axes are not aligned
    with the device axes (`CrystalCore`); an aligned crystal stays a `DiagEps`."""
    xx: float
    yy: float
    zz: float
    xy: float
    xz: float
    yz: float

    @classmethod
    def from_matrix(cls, m) -> "FullEps":
        m = np.asarray(m, float)
        return cls(float(m[0, 0]), float(m[1, 1]), float(m[2, 2]),
                   float(0.5 * (m[0, 1] + m[1, 0])), float(0.5 * (m[0, 2] + m[2, 0])),
                   float(0.5 * (m[1, 2] + m[2, 1])))

    def matrix(self) -> np.ndarray:
        """The 3x3 tensor (device frame)."""
        return np.array([[self.xx, self.xy, self.xz], [self.xy, self.yy, self.yz],
                         [self.xz, self.yz, self.zz]], float)

    def row_major(self) -> tuple:
        """(xx, xy, xz, yx, yy, yz, zx, zy, zz), e.g. FDTDX's 9-component permittivity."""
        return tuple(float(v) for v in self.matrix().ravel())

    def mirror_symmetric(self, axis: str) -> bool:
        """True when the tensor is invariant under the mirror normal to device `axis` ("y" or
        "z"): the off-diagonal terms coupling that axis to the other two vanish."""
        pairs = {"x": (self.xy, self.xz), "y": (self.xy, self.yz), "z": (self.xz, self.yz)}[axis]
        return all(v == 0.0 for v in pairs)


def meep_eps_medium(eps):
    """meep Medium of one frozen permittivity: a float, a `DiagEps` (epsilon_diag) or a
    `FullEps` (epsilon_diag + epsilon_offdiag = (xy, xz, yz), a symmetric tensor; BEEF #30)."""
    import meep as mp
    if isinstance(eps, FullEps):
        return mp.Medium(epsilon_diag=mp.Vector3(eps.xx, eps.yy, eps.zz),
                         epsilon_offdiag=mp.Vector3(eps.xy, eps.xz, eps.yz))
    if isinstance(eps, DiagEps):
        return mp.Medium(epsilon_diag=mp.Vector3(*(float(v) for v in eps)))
    return mp.Medium(epsilon=float(eps))


# |entry| below this is snapped to 0 and |entry| within it of 1 to +-1 in a crystal rotation, so
# an axis-aligned orientation built from angles (cos 90 deg = 6e-17) is exactly a permutation
_ROT_SNAP = 1e-12


def rotation_matrix(axis: str, angle_deg: float) -> np.ndarray:
    """Right-handed active rotation by `angle_deg` about device axis "x", "y" or "z"."""
    i = "xyz".index(axis.lower())
    c, s = math.cos(math.radians(angle_deg)), math.sin(math.radians(angle_deg))
    j, k = (i + 1) % 3, (i + 2) % 3
    r = np.eye(3)
    r[j, j], r[j, k], r[k, j], r[k, k] = c, -s, s, c
    return r


class CrystalCore:
    """An anisotropic core crystal at an arbitrary orientation (BEEF #30): one `_SELLMEIER` kind
    per crystal principal axis and the rotation R from the crystal frame to the device frame
    (columns of R = the crystal axes in device coordinates), so the device-frame permittivity is

        eps_dev(wl) = R diag(eps_1(wl), eps_2(wl), eps_3(wl)) R^T

    Pass it as `MaterialStack(core_kind=...)` / `RibStack(core_kind=...)`. An orientation whose
    tensor is diagonal in the device frame (an axis-aligned R, see `device_axes`) is reduced by
    the stack to the three device-axis kinds, so its media, results and cache keys are exactly
    the diagonal (`DiagEps`, BEEF #29) ones; any other R gives a `FullEps` core. Build one with `lithium_niobate_tensor()` or `CrystalCore(kinds, R)`, and tilt
    it with `.rotated(axis, deg)`.
    """

    def __init__(self, kinds, rotation=None):
        kinds = tuple(kinds)
        if len(kinds) != 3:
            raise ValueError(f"CrystalCore needs three principal kinds, got {kinds!r}")
        for k in kinds:
            if k not in _SELLMEIER:
                raise ValueError(f"CrystalCore kind {k!r} is not in _SELLMEIER ({sorted(_SELLMEIER)})")
        r = np.eye(3) if rotation is None else np.array(rotation, float)
        if r.shape != (3, 3) or not np.allclose(r @ r.T, np.eye(3), atol=1e-9):
            raise ValueError("CrystalCore rotation must be a 3x3 orthogonal matrix")
        r[np.abs(r) < _ROT_SNAP] = 0.0
        r[np.abs(np.abs(r) - 1.0) < _ROT_SNAP] = np.sign(r[np.abs(np.abs(r) - 1.0) < _ROT_SNAP])
        r.setflags(write=False)
        self.kinds, self.rotation = kinds, r

    def rotated(self, axis: str, angle_deg: float) -> "CrystalCore":
        """This crystal rotated by `angle_deg` about device axis `axis` (e.g. a tilted c axis)."""
        return CrystalCore(self.kinds, rotation_matrix(axis, angle_deg) @ self.rotation)

    def device_axes(self) -> Optional[tuple]:
        """The (x, y, z) device-axis kinds when the tensor is diagonal in the device frame at
        every wavelength, else None: each device axis (row of R) lies in the span of crystal
        axes of one kind, e.g. an axis-aligned R (a signed permutation), or z-cut LN rotated
        in plane (x and y both ordinary). Rows are orthonormal, so the off-diagonal terms then
        vanish identically."""
        out = []
        for row in self.rotation:
            kinds = {self.kinds[j] for j in range(3) if row[j] != 0.0}
            if len(kinds) != 1:
                return None
            out.append(kinds.pop())
        return tuple(out)

    def eps(self, wl: float) -> "FullEps":
        principal = np.array([float(sellmeier_index(k, wl)) ** 2 for k in self.kinds])
        m = self.rotation @ np.diag(principal) @ self.rotation.T
        m[np.abs(m) < 1e-14 * principal.max()] = 0.0       # round-off off-diagonals are exact zeros
        return FullEps.from_matrix(m)

    def cache_key(self) -> dict:
        return {"principal_kinds": list(self.kinds),
                "rotation": [[round(float(v), 12) + 0.0 for v in row] for row in self.rotation]}

    def __eq__(self, other):
        return (isinstance(other, CrystalCore) and self.kinds == other.kinds
                and np.array_equal(self.rotation, other.rotation))

    def __hash__(self):
        return hash((self.kinds, self.rotation.tobytes()))

    def __repr__(self):
        return f"CrystalCore({self.kinds!r}, rotation={self.rotation.tolist()!r})"


def _crystal_axis(axis: str) -> np.ndarray:
    return np.eye(3)["xyz".index(axis)]


def lithium_niobate_tensor(cut: str = "x", propagation_angle_deg: float = 0.0,
                           reference: Optional[str] = None) -> "CrystalCore":
    """LiNbO3 core (`CrystalCore`) for a `cut` (crystal axis along the device surface normal z)
    with the propagation direction (device x) in the film plane at `propagation_angle_deg` from
    the in-plane crystal axis `reference` (default: y for x-cut, x for y- and z-cut), rotating
    toward cut x reference. x-cut: phi = 0 is propagation along crystal y (device y = crystal z,
    = `lithium_niobate_axes("x", "y")`), phi = 90 along crystal z (= `lithium_niobate_axes("x",
    "z")`); in between the device-frame tensor has an xy term (n_e^2 - n_o^2) sin(phi) cos(phi).
    The crystal z (c) axis is extraordinary ("ln_e"), x and y ordinary ("ln_o")."""
    cut = cut.lower()
    if cut not in ("x", "y", "z"):
        raise ValueError(f"cut must be 'x', 'y' or 'z', got {cut!r}")
    ref = (reference or ("y" if cut == "x" else "x")).lower()
    if ref not in ("x", "y", "z") or ref == cut:
        raise ValueError(f"reference must be an in-plane crystal axis (not the cut {cut!r}), got {ref!r}")
    c, a = _crystal_axis(cut), _crystal_axis(ref)
    b = np.cross(c, a)                                   # (a, b, c) right-handed
    ph = math.radians(propagation_angle_deg)
    dev_x = math.cos(ph) * a + math.sin(ph) * b          # device axes in crystal coordinates
    dev_y = math.cos(ph) * b - math.sin(ph) * a
    r_dev_from_crys = np.vstack([dev_x, dev_y, c])       # rows: device axes; columns: crystal axes
    return CrystalCore(("ln_o", "ln_o", "ln_e"), r_dev_from_crys)


class MaterialStack:
    """A core waveguide material clad in a second material, both drawn from
    `_SELLMEIER`. Defaults to Si core / SiO2 clad, this codebase's original and
    still most common platform.

    Args:
        wg_height: core thickness (µm).
        sz: total vertical simulation span for meow cross-sections (µm).
        dispersive: build the FDTD media from the re-parameterised
            single-Lorentzian fit (`reparam_lorentz`) over the run's own band
            instead of freezing one index at band centre.

            **Default True as of 2026-08-01.** It was False while the
            re-parameterisation was verified only as a *model*; the strip-test
            gate has since passed on real meep solves across all four
            stack/band combinations (worst Δn_eff −0.00141 on SOI_160/O-band
            against a 0.002 tolerance), and the resolution question is answered
            — under dispersion the 1e-3 threshold wants res 80 at the band
            edge, which is what production already ships.

            Turning it on is what closes the engine-asymmetry gap: a broadband
            FDTD run froze one index at band centre while the EME re-solved per
            wavelength, so a hybrid chain contracted modes solved in two
            different materials — **0.00786 apart in n_Si at the O-band edges**,
            against a 2e-3 tolerance. Both-dispersive drops that to 0.001349.
            `HybridSolver`'s material-consistency guard was warn-only precisely
            because the old default failed it.

            Still switchable, and `False` on both engines remains the way to
            run a frozen A/B — see `EMESolver._extrusion_rules`.

            ⚠ **The strip-test gate above was measured on Si/SiO2 only.**
            `_REPARAM_LAM0_FACTOR = 1.15` (the pinned Lorentzian pole) has been
            validated on four (stack, band) combinations, all Si/SiO2. A
            non-default `core_kind` inherits `dispersive=True` without having
            been through that gate — see `core_kind` below.

        core_kind: key into `_SELLMEIER` for the core material. Default `"si"`
            preserves every existing stack's behaviour exactly.

            Added 2026-08-03 so a non-silicon core — nitride, so far — can reuse this
            class instead of a parallel one. Threaded through
            `extrusion_rules_at()`, `si_index()`/`si_medium()` (now aliases,
            see below) and `_medium()`'s dispersive dispatch.

            ⚠ **This does NOT mean a non-default core is validated.** It makes
            the class *able* to build one; A6/A7 in the validation doc list what
            still has to be measured — the subpixel-averaging strip-test gate
            above chief among them, since it has only ever been run at Si's
            much stronger core/clad contrast.
        clad_kind: key into `_SELLMEIER` for the cladding, both upper and
            substrate. Default `"sio2"`, same preservation rationale as
            `core_kind`.
        sidewall_angle: angle (deg) between the core's walls and the substrate
            plane: 90 (default) is vertical, below 90 the core narrows going up
            (etched ridge, e.g. 65 for TFLN). Added 2026-12-07; see
            `beef/geometry/sidewall.py` for the convention and each engine's.
            MEEP / Tidy3D draw it natively, meow EME cross-sections as exact
            trapezoids, FDTDX / Lumerical as one z slice per cell.
        reference_plane: where the drawn (GDS) width holds: "bottom" (default,
            the foundry convention), "top" or "middle". Only matters when
            `sidewall_angle` != 90.
        wall_profile: a `beef.WallProfile` (BEEF #28) for slanted / blazed walls: the
            symmetric etch above plus a lean (shear) along a device-frame direction,
            e.g. `WallProfile.slanted(10, 90)` (both walls tilted 10 deg toward +y, mask at
            the top face) or `WallProfile.blazed(70, 0)`. It sets `sidewall_angle` and
            `reference_plane` (pass those only if they agree). MEEP (with
            ``eps_averaging=False``), FDTDX and Lumerical draw a lean as z slices, Tidy3D as
            an exact sheared ``TriangleMesh``, meow EME as exact cross-sections. None (the
            default) keeps the symmetric etch and its cache keys bit-identical.
    """

    def __init__(self, wg_height: float = 0.16, sz: float = 2.0,
                 dispersive: bool = True,
                 core_kind="si", clad_kind: str = "sio2",
                 sidewall_angle: float = 90.0, reference_plane: str = "bottom",
                 wall_profile=None):
        # core_kind: one _SELLMEIER kind (isotropic), a CrystalCore (any orientation, BEEF #30),
        # or a diagonal permittivity in the device
        # frame as three kinds (x = propagation, y = in-plane transverse, z = surface normal),
        # e.g. lithium_niobate_axes("x", "y") = ("ln_o", "ln_e", "ln_o") for x-cut LN along y
        # or a CrystalCore (BEEF #30): a crystal at any orientation; an axis-aligned one is reduced
        # to its three device-axis kinds here, so it is exactly the diagonal stack (media, keys)
        if isinstance(core_kind, CrystalCore) and core_kind.device_axes() is not None:
            core_kind = core_kind.device_axes()
        if isinstance(core_kind, CrystalCore):
            kinds = ()                              # kinds validated by CrystalCore
        else:
            kinds = tuple(core_kind) if isinstance(core_kind, (tuple, list)) else (core_kind,)
        if not isinstance(core_kind, CrystalCore) and len(kinds) not in (1, 3):
            raise ValueError(f"core_kind must be one kind or three (x, y, z), got {core_kind!r}")
        for k in kinds:
            if k not in _SELLMEIER:
                raise ValueError(
                    f"core_kind={k!r} is not in _SELLMEIER "
                    f"({sorted(_SELLMEIER)}) -- add it there first"
                )
        if len(kinds) == 3 and len(set(kinds)) == 1:
            kinds = kinds[:1]                       # an isotropic triple is the plain kind
        if not isinstance(core_kind, CrystalCore):
            core_kind = kinds[0] if len(kinds) == 1 else kinds
        if clad_kind not in _SELLMEIER:
            raise ValueError(
                f"clad_kind={clad_kind!r} is not in _SELLMEIER "
                f"({sorted(_SELLMEIER)}) -- add it there first"
            )
        self.wg_height = wg_height
        self.sz = sz
        self.dispersive = bool(dispersive)
        self.core_kind = core_kind
        self.clad_kind = clad_kind
        from ..geometry.sidewall import resolve_wall_profile
        self.wall_profile = resolve_wall_profile(sidewall_angle, reference_plane, wall_profile)
        self.sidewall_angle, self.reference_plane = (self.wall_profile.sidewall_angle,
                                                     self.wall_profile.reference_plane)

    def has_slanted_walls(self) -> bool:
        """True when the core's walls are not vertical (a symmetric angle or a lean)."""
        from ..geometry.sidewall import stack_wall_profile
        return not stack_wall_profile(self).vertical

    def has_leaning_walls(self) -> bool:
        """True when the core's walls lean (slanted / blazed `wall_profile`, BEEF #28)."""
        from ..geometry.sidewall import stack_wall_profile
        return stack_wall_profile(self).leaning

    def is_isotropic(self) -> bool:
        """True when every medium is a scalar permittivity; False for a diagonal core
        (`core_kind` given as three kinds, x / y / z in the device frame) or a full tensor."""
        return isinstance(self.core_kind, str)

    def has_full_tensor(self) -> bool:
        """True for a rotated crystal core (`CrystalCore` not aligned with the device axes,
        BEEF #30): the core permittivity is a `FullEps` with off-diagonal terms."""
        return isinstance(self.core_kind, CrystalCore)

    @property
    def core_axes(self) -> tuple:
        """The core's Sellmeier kind along device x (propagation), y and z (normal). A full
        tensor core has none (raises; see `require_diagonal`)."""
        self.require_diagonal("MaterialStack.core_axes")
        return (self.core_kind,) * 3 if isinstance(self.core_kind, str) else tuple(self.core_kind)

    def core_indices(self, wl: float) -> tuple:
        """(n_x, n_y, n_z) of the core at wl (device frame); equal for an isotropic core. A full
        tensor core raises (use `core_eps`)."""
        return tuple(float(sellmeier_index(k, wl)) for k in self.core_axes)

    def core_eps(self, wl: float):
        """Core permittivity at wl: a float, a `DiagEps` (device frame) for a diagonal core, or
        a `FullEps` for a rotated crystal (BEEF #30)."""
        if self.has_full_tensor():
            return self.core_kind.eps(wl)
        if self.is_isotropic():
            return self.core_index(wl) ** 2
        return DiagEps(*(n * n for n in self.core_indices(wl)))

    def _core_label(self):
        return self.core_kind if self.has_full_tensor() else self.core_axes

    def require_isotropic(self, where: str) -> None:
        """Raise for an anisotropic stack in a code path that only handles scalar media."""
        if not self.is_isotropic():
            raise NotImplementedError(f"{where}: anisotropic core {self._core_label()} is not supported "
                                      "here (diagonal anisotropy: BEEF #29, full tensors: BEEF #30)")

    def require_diagonal(self, where: str) -> None:
        """Raise for a full-tensor core (BEEF #30) in a code path that handles only scalar or
        diagonal (device-axis) permittivities."""
        if self.has_full_tensor():
            raise NotImplementedError(f"{where}: a full permittivity tensor ({self.core_kind!r}, off-diagonal "
                                      "in the device frame) is not supported here (BEEF #30)")

    def check_tensor_symmetry(self, *, y: bool = False, z: bool = False, where: str = "",
                              wavelength: float = 1.55) -> None:
        """Raise ValueError when a mirror plane normal to device y / z (a symmetry plane, a
        mode parity) is requested but a full-tensor core breaks it: an xy or yz term breaks the
        y mirror, an xz or yz term the z mirror (BEEF #30)."""
        if not self.has_full_tensor():
            return
        eps = self.core_eps(wavelength)
        for axis, on in (("y", y), ("z", z)):
            if on and not eps.mirror_symmetric(axis):
                raise ValueError(f"{where}: {axis} symmetry / parity is not a symmetry of the rotated "
                                 f"crystal core {self.core_kind!r} (off-diagonal eps couples {axis}); "
                                 "drop it (select modes by polarization instead)")

    def cache_key(self) -> dict:
        """JSON-safe fingerprint of this stack for the result cache.

        A vertical stack gives exactly the `{wg_height, sz}` the cache recorded before
        this method existed (`beef/cache/config.py::_solver_config`), so no existing entry
        is re-keyed; a slanted wall adds its angle and reference plane. Optical data is
        keyed separately by `resolved_material_config()` (see there for why it is not
        here)."""
        key = {"wg_height": self.wg_height, "sz": self.sz}
        if self.has_full_tensor():
            key["core_tensor"] = self.core_kind.cache_key()   # BEEF #30; diagonal keys unchanged
        elif not self.is_isotropic():
            key["core_axes"] = list(self.core_axes)      # isotropic keys unchanged
        if self.has_slanted_walls():
            from ..geometry.sidewall import stack_wall_profile
            key["sidewall_angle"] = self.sidewall_angle
            key["reference_plane"] = getattr(self, "reference_plane", "bottom")
            # MEEP joins touching same-layer outlines before tilting the walls (no seam trenches)
            key["slanted_joins"] = "union-v1"
            key.update(stack_wall_profile(self).cache_key())     # {} without a lean (BEEF #28)
        return key

    def resolve_dispersive(self, override: Optional[bool] = None) -> bool:
        """This stack's `dispersive` setting, or `override` when not None.

        The single place the three solvers agree on what "dispersive" means,
        so `FDTDSolver(dispersive=...)`, `EMESolver(dispersive=...)` and the
        stack cannot drift apart in how they interpret the flag.
        """
        return self.dispersive if override is None else bool(override)

    def extrusion_rules_at(self, wl: Optional[float] = None) -> dict:
        """meow GDS extrusion rules, optionally frozen at one wavelength.

        `wl=None` (the default, and what `extrusion_rules` gives) uses the
        dispersive `SampledMaterial`s — meow then re-evaluates the index at
        whatever wavelength each `Environment` names, which is why the EME
        side has never had the FDTD's frozen-band problem.

        Passing a wavelength substitutes **flat** materials pinned at that
        index. That is strictly a downgrade of the EME side and exists for one
        reason: `EMESolver(dispersive=False)` lets both engines be frozen the
        same way, so a hybrid A/B can separate "dispersion changed the answer"
        from "the two engines were modelling different materials all along"
        (`material_model_validation.md`, engine-agreement risk).
        """
        import meow as mw

        h = self.wg_height
        sz = self.sz
        self.require_diagonal("meow EME extrusion rules (meow takes a diagonal permittivity)")
        if not self.is_isotropic():
            # a uniquely named stand-in (device-y index) that EMESolver swaps per axis
            core = anisotropic_core_meow_material(self.core_axes, wl)
            clad = meow_material(self.clad_kind) if wl is None else _flat_meow_material(self.clad_kind, float(wl))
        elif wl is None:
            core, clad = meow_material(self.core_kind), meow_material(self.clad_kind)
        else:
            core, clad = (_flat_meow_material(self.core_kind, float(wl)),
                          _flat_meow_material(self.clad_kind, float(wl)))
        if self.has_slanted_walls():
            # the core is a trapezoid in every cross-section; between -h/2 and h/2
            # the rest of the drawn outline is filled by the (1, 0) oxide box's
            # cladding, and mesh_order 1 lets a re-entrant core (> 90 deg) win
            # over the (2, 0) cladding rules above / below
            from ..geometry.sidewall import slanted_extrusion_rule, stack_wall_profile
            w = stack_wall_profile(self)
            core_rule = slanted_extrusion_rule(
                material=core, h_min=-h/2, h_max=h/2, mesh_order=1,
                sidewall_angle=self.sidewall_angle,
                reference_plane=getattr(self, "reference_plane", "bottom"),
                lean=w.lean, lean_direction=w.lean_direction)
        else:
            core_rule = mw.GdsExtrusionRule(material=core, h_min=-h/2, h_max=h/2, mesh_order=1)
        return {
            (2, 0): [
                mw.GdsExtrusionRule(material=clad, h_min=-sz/2, h_max=-h/2, mesh_order=2),
                core_rule,
                mw.GdsExtrusionRule(material=clad, h_min=h/2,   h_max=sz/2, mesh_order=2),
            ],
            (1, 0): [
                mw.GdsExtrusionRule(material=clad, h_min=-sz/2, h_max=sz/2, mesh_order=2),
            ],
        }

    @property
    def extrusion_rules(self) -> dict:
        """meow GDS extrusion rules (layer → list[GdsExtrusionRule]).

        Dispersive. Kept as a property for the many existing callers; see
        `extrusion_rules_at()` for the frozen variant.
        """
        return self.extrusion_rules_at(None)

    def core_index(self, wl: float) -> float:
        """Refractive index of this stack's CORE material at wavelength wl
        (µm), from the shared Sellmeier model both engines use.

        Until 2026-07-28 the silicon case snapped to the nearest sample of
        meow's table (`argmin(|wls - wl|)`), which has only *two* entries
        between 1.45 and 1.65 µm — so the whole band below their midpoint got
        n = 3.4784 and everything above got 3.4710, a 0.0063 step mid-C-band
        plus a +0.00196 bias at 1.55 µm. That snap, duplicated in
        `meow/fde/meep.py::meep_material()`, is the Δn_eff kink recorded as
        directional_coupler_validation.md item 8. Both copies are gone.
        """
        if self.has_full_tensor():
            # representative scalar as below: sqrt(eps_yy) of the device-frame tensor
            return math.sqrt(self.core_eps(wl).yy)
        if not self.is_isotropic():
            # representative scalar (estimates such as run time or mode guesses): the device-y
            # index, the one an x-propagating TE mode sees; physics paths use core_indices()
            return self.core_indices(wl)[1]
        return float(sellmeier_index(self.core_kind, wl))

    def clad_index(self, wl: float) -> float:
        """Refractive index of this stack's CLADDING material at wavelength wl
        (µm). See `core_index()`."""
        return float(sellmeier_index(self.clad_kind, wl))

    def si_index(self, wl: float) -> float:
        """Alias for `core_index()`, kept for every caller written before
        `core_kind` existed (2026-08-03). Despite the name this is the
        stack's CORE index, not necessarily silicon's — on a stack built with
        `core_kind="si3n4"` it returns nitride's index. See `core_kind` on the
        class docstring for why the alias, rather than a rename, was kept."""
        return self.core_index(wl)

    def sio2_index(self, wl: float) -> float:
        """Alias for `clad_index()`. See `si_index()`."""
        return self.clad_index(wl)

    def core_medium(self, wl, dispersive: Optional[bool] = None):
        """meep Medium for this stack's CORE material at wavelength wl (µm).

        **Non-dispersive, and that is now a measured choice rather than an
        oversight.** A broadband FDTD run gets one Medium for its whole band,
        so this frozen index is wrong away from `wl` — silicon really moves
        0.28% across 1.50–1.60 µm. Item 8 step 2 made both media dispersive to
        fix that, and it was **reverted after measurement**:

            450x220 nm Si strip in oxide, res 40, 1.55 µm
              non-dispersive  mp.Medium(index=n)        n_eff = 2.313398
              dispersive      eps_inf=1 + Lorentzians   n_eff = 2.363038
                                                        diff  = +0.049640

        meep subpixel-averages only the *instantaneous* ε and assigns
        susceptibility terms per pixel unsmoothed. meep's own library materials
        (and therefore the Sellmeier form lifted from them) put ε∞ = 1 and carry
        the entire index in susceptibilities — so the structure meep builds has
        `epsilon diagonal = (1,1,1)`, no dielectric contrast at the Si/SiO2
        interface, and subpixel smoothing does nothing. Losing it costs 0.0496
        in n_eff at res 40, against the ~0.002 the dispersion was worth: a 25x
        adverse trade on the same quantity, predicted before the attempt.

        The fix is not to abandon dispersion but to re-parameterise it so ε∞
        carries the bulk of the permittivity and the susceptibilities carry only
        its wavelength dependence — then smoothing acts on the contrast and the
        residual dispersive terms are small enough that leaving them unsmoothed
        does not matter. That needs its own fit and its own resolution sweep,
        which is why it is not bundled here.

        What *is* fixed: `core_index()` now comes from the shared analytic
        model, so the EME and FDTD agree on n(wl) to machine precision at any
        given wavelength — the frozen-band limitation remains, the silent
        engine-to-engine disagreement does not.

        **`dispersive=True` changes this** (the default since 2026-08-01; pass
        `dispersive=False` for the frozen-band behaviour described above). `wl` may
        then be the run's whole wavelength array, and the medium is built by
        `meep_medium_reparam()` — eps_inf carrying ~100% of the core/clad
        contrast so subpixel smoothing still acts, one Lorentzian carrying the
        band's wavelength dependence. A scalar `wl` still gives the plain
        frozen medium under either setting: there is no band to disperse over,
        and a single-wavelength mode solve wants exactly the index at that
        wavelength.

        `dispersive=None` (the default) uses this stack's own setting; pass
        True/False to override it for one call, which is how
        `FDTDSolver(dispersive=...)` overrides a shared stack without mutating
        it — the module-level `SOI_160`/`SOI_220` singletons are shared by
        every solver in the process.

        Reaches `meep_medium_reparam(self.core_kind, ...)` — **not** a literal
        `"si"` — since 2026-08-03. Before that, `si_medium()` passed the
        literal string `"si"` straight through, so any stack would have built
        a *silicon* Lorentzian under dispersion regardless of what its own
        `si_index()` returned. That silent mismatch was traced but never
        exercised (no non-Si stack existed yet); this is the fix, and
        `TestNonDefaultCoreClad` in `tests/test_material_reparam.py` is the
        regression guard.
        """
        if not self.is_isotropic():
            wl_arr = np.atleast_1d(np.asarray(wl, dtype=float))
            if self.resolve_dispersive(dispersive) and wl_arr.size > 1 and wl_arr.min() < wl_arr.max():
                raise NotImplementedError("anisotropic core: dispersive MEEP media are not supported "
                                          "(pass dispersive=False; BEEF #29 / #30)")
            return meep_eps_medium(self.core_eps(float(np.mean(wl_arr))))
        return self._medium(self.core_kind, wl, dispersive)

    def clad_medium(self, wl, dispersive: Optional[bool] = None):
        """meep Medium for this stack's CLADDING material at wavelength wl
        (µm), or across a band when dispersion is enabled. See
        `core_medium()`."""
        return self._medium(self.clad_kind, wl, dispersive)

    def si_medium(self, wl, dispersive: Optional[bool] = None):
        """Alias for `core_medium()`. See `si_index()` for why this stays an
        alias rather than being renamed."""
        return self.core_medium(wl, dispersive)

    def sio2_medium(self, wl, dispersive: Optional[bool] = None):
        """Alias for `clad_medium()`. See `si_index()`."""
        return self.clad_medium(wl, dispersive)

    def _medium(self, kind: str, wl, dispersive: Optional[bool] = None):
        """Shared body of `core_medium()`/`clad_medium()`.

        `kind` is always `self.core_kind` or `self.clad_kind` by construction —
        every caller goes through one of those two, never a bare literal. Before
        2026-08-03 the frozen-index fallback dispatched on a literal
        `kind == "si"` (`self.si_index if kind == "si" else self.sio2_index`),
        which was harmless only because `kind` itself was always the literal
        `"si"`/`"sio2"` passed in by `si_medium()`/`sio2_medium()` — the same
        two strings `si_index`/`sio2_index` were hardcoded to. It would have
        broken the moment either side stopped being literally silicon or
        silica, which is exactly what `core_kind` now makes possible. Calling
        `sellmeier_index(kind, ...)` directly removes the redundant dispatch
        rather than generalizing it, since `kind` already names the right
        entry.

        Dispersion requires BOTH the flag and a real band — a scalar `wl` falls
        through to the frozen index under either setting, so single-wavelength
        callers (mode solves) are unaffected by the flag by construction.
        `dispersive=None` inherits the stack's own setting.
        """
        import meep as mp

        wl_arr = np.atleast_1d(np.asarray(wl, dtype=float))
        if (self.resolve_dispersive(dispersive)
                and wl_arr.size > 1 and wl_arr.min() < wl_arr.max()):
            return meep_medium_reparam(kind, wl_arr)
        return mp.Medium(index=float(sellmeier_index(kind, float(np.mean(wl_arr)))))


def layered_stack_key(material_stack):
    """The material-stack entry of an FDTD solver's `_version_key()`: the stack's own
    `cache_key()` when a subclass (e.g. a layered `fdtdx_layers` stack) defines one, else
    None. A plain `MaterialStack` is already keyed through the solver's `material_stack`
    attribute (`beef/cache/config.py::_solver_config`), and None is what this entry held
    before `MaterialStack.cache_key()` existed, so plain stacks keep their keys."""
    fn = getattr(type(material_stack), "cache_key", None)
    if fn is None or fn is MaterialStack.cache_key:
        return None
    return material_stack.cache_key()

def resolved_material_config(material_stack, wavelengths: np.ndarray,
                             dispersive: Optional[bool] = None) -> Dict[str, Any]:
    """The *resolved* refractive indices this run will actually simulate with.

    `dispersive` is the CALLER's resolved setting — pass
    `stack.resolve_dispersive(solver.dispersive)`, not the stack's own flag.
    Omitting it falls back to the stack, which is correct only when the caller
    has no override.

    **Why that parameter exists (added 2026-08-01, measured):** every call site
    used to pass only the stack, so a per-solver override never reached the
    fingerprint. `FDTDSolver(material_stack=SOI_220, dispersive=True)` built a
    genuinely different medium — one Lorentzian susceptibility against a flat
    ε = 12.096 — and produced a **byte-identical cache key**, so a dispersive
    run collided with frozen-physics entries and was served the old physics.
    That is exactly the defect described below, recurring one level up: the
    stack-level hole was plugged, the solver-override hole was not.

    Same reasoning as `beef/solvers/fdtd.py::_resolved_spectral_config()`,
    applied to the material half — and here the gap it closes is real rather
    than precautionary. The cache records a `MaterialStack` as
    `{wg_height, sz}` (see `beef/cache/config.py::_solver_config()`), i.e. its
    *geometry* only, so nothing about the optical data reaches the fingerprint.
    Change the dispersion model, or how an index is derived from it, and every
    existing entry keeps matching and is served with the old physics.

    That is why `directional_coupler_validation.md` item 8 could not be fixed
    before this existed: the fix would have been silently ignored on every
    cached run and surfaced only on a cold cache.

    Sampled at the band edges *and* centre, not just the centre: both media are
    dispersive now, so one number no longer describes what the run uses. Three
    points pin the slope as well as the offset, so swapping in a different
    model with a coincidentally equal midpoint still moves the key.

    Deliberately **not** a `MaterialStack.cache_key()`: resolving an index used
    to import meow, meow imports meep (measured — `import meow` alone puts meep
    in `sys.modules`), and `beef/cache/store.py::_is_master()` dispatches on
    whether meep is loaded while promising to import nothing itself. A
    `cache_key()` would therefore flip rank detection off its launcher-env
    fallback as a side effect of building a config, electing every rank of an
    EME-only job as master — the item 4 bug. Called from a solver instead, both
    are already loaded and the promise holds.
    """
    wl = np.asarray(wavelengths, dtype=float)
    probes = (float(wl.min()), float(np.mean(wl)), float(wl.max()))
    # `si_index()`/`sio2_index()` are the 2026-08-03 core/clad aliases (see
    # `MaterialStack.si_index()`) -- they already resolve to the real core/clad
    # index for a non-Si stack, e.g. nitride's ~2.00 rather than silicon's
    # ~3.48. That is what makes the FROZEN half of this key correctly
    # stack-agnostic already.
    config = {
        "resolved_probe_wl": [round(w, 9) for w in probes],
        "resolved_si_index": [round(material_stack.si_index(w), 9) for w in probes],
        "resolved_sio2_index": [round(material_stack.sio2_index(w), 9) for w in probes],
    }

    # The probe indices above come from `sellmeier_index()`, which the
    # dispersive re-parameterisation does NOT change -- so without the
    # following, flipping `dispersive` on would leave this key byte-identical
    # and every existing cache entry would keep matching and be served the old
    # non-dispersive physics. That is precisely the defect this function was
    # created to kill, recurring one level up
    # (`material_model_validation.md` work item 3).
    #
    # Recorded directly as the fitted (eps_inf, sigma) rather than as a
    # model-version tag, so any change to the fit -- band, pinned lam0, sample
    # count, or the Sellmeier coefficients underneath it -- moves the key on
    # its own, with nothing to remember to bump.
    #
    # FIXED 2026-08-03 (`mmi_1x4_sin300_validation.md` step 3). `label` is a
    # fixed ("si", "sio2") pair purely for the KEY NAMES below
    # (`resolved_si_reparam`/`resolved_sio2_reparam`) -- kept literal
    # deliberately, not renamed to `resolved_core_reparam`/`resolved_clad_
    # reparam`, so a default (core_kind="si", clad_kind="sio2") stack's cache
    # key is byte-for-byte what it always was; only the newly-possible
    # non-default case gets a new key. `kind` is what actually gets fit --
    # `material_stack.core_kind`/`clad_kind` -- which before this fix was the
    # SAME hardcoded literal as `label`, so `reparam_lorentz("si", wl)` ran
    # for every stack regardless of what its own `core_medium()` built. On a
    # nitride stack that meant the cache key recorded SILICON's (eps_inf,
    # sigma) while the medium actually simulated was nitride's -- the
    # `resolved_si_index` half of this config, one field up, had already been
    # stack-correct since step 2; this was the still-hardcoded other half.
    # `TestNonDefaultCoreClad.test_resolved_material_config_still_has_the_
    # step3_gap` in `tests/test_material_reparam.py` demonstrated this on real
    # code before the fix and is updated alongside it to assert the fix
    # instead (see that test for the historical record).
    resolved = (getattr(material_stack, "dispersive", False) if dispersive is None
                else bool(dispersive))
    if resolved and wl.min() < wl.max():
        config["resolved_dispersive"] = True
        for label, kind in (("si", material_stack.core_kind),
                            ("sio2", material_stack.clad_kind)):
            eps_inf, sigma, _ = reparam_lorentz(kind, wl)
            config[f"resolved_{label}_reparam"] = [
                round(eps_inf, 9), round(sigma, 9), round(reparam_lam0(wl), 9)]
    return config


# Pre-built stacks for common platforms.
SOI_160 = MaterialStack(wg_height=0.16, sz=2.0)   # 160 nm Si (default in this codebase)
SOI_220 = MaterialStack(wg_height=0.22, sz=2.0)   # 220 nm Si (standard commercial SOI)

# 300 nm Si3N4 on SiO2. Added 2026-08-03 for the 1x4 MMI build.
#
# sz=5.0 MEASURED 2026-08-03 (step 4, job 11660166): converged (|dn_eff| < 1e-4
# going sz 4.0->5.0) at the actual design width, 1.1 um -- NOT the placeholder
# 2.0 inherited from the SOI stacks, which A7 correctly flagged as suspect
# (nitride's core/clad eps contrast is ~5.3x weaker than Si/SiO2's, so its
# mode reaches further into the cladding). Fundamental n_eff plateaus at
# 1.587348 (margin +0.14332 above n_clad=1.444024); a second guided mode at
# 1.510616 (margin +0.06659) -- 1.1 um is a genuinely 2-mode width, not
# single-mode (the true single-mode window, 0.2-0.35 um, turned out to be so
# weakly confined it would not converge even at sz=10 um -- see the doc's
# step 4 writeup for the full measurement and why 1.1 um was chosen instead).
#
# `dispersive` is still the class default, True -- see `core_kind` on
# MaterialStack's docstring for why that inherits the flag without having
# been through the Si/SiO2-only strip-test gate.
SIN_300 = MaterialStack(wg_height=0.30, sz=5.0, core_kind="si3n4")

def anisotropic_core_meow_material(axes, wl: Optional[float] = None):
    """meow stand-in for a diagonal core: the device-y kind's index under a name that marks the
    three axis kinds ("beef_aniso_<x>_<y>_<z>"), which EMESolver replaces per axis when it
    builds the cross-section's index arrays (BEEF #29)."""
    import meow as mw
    name = "beef_aniso_" + "_".join(axes) + ("" if wl is None else f"_{float(wl):.6f}")
    if name in _material_cache:
        return _material_cache[name]
    base = meow_material(axes[1]) if wl is None else _flat_meow_material(axes[1], float(wl))
    m = base.model_copy(update={"name": name, "meta": {**dict(base.meta), "beef_axes": list(axes)}})
    _material_cache[name] = m
    return m


def anisotropic_axis_material(material, axis: int, wl: Optional[float] = None):
    """The isotropic meow material for one device axis (0 x, 1 y, 2 z) of an
    `anisotropic_core_meow_material`, or None when `material` is not one."""
    axes = (getattr(material, "meta", None) or {}).get("beef_axes")
    if not axes:
        return None
    return meow_material(axes[axis]) if wl is None else _flat_meow_material(axes[axis], float(wl))


def lithium_niobate_axes(cut: str = "x", propagation: str = "y") -> tuple:
    """LiNbO3 index kinds along the device axes (x = propagation, y = in-plane transverse, z =
    surface normal) for a `cut` (crystal axis normal to the film) and a propagation direction
    (crystal axis along device x). The crystal z (c) axis is extraordinary ("ln_e"), x and y
    ordinary ("ln_o"). x-cut along y: ("ln_o", "ln_e", "ln_o"), so TE (E along device y) sees n_e."""
    cut, propagation = cut.lower(), propagation.lower()
    if cut not in "xyz" or propagation not in "xyz" or cut == propagation or len(cut + propagation) != 2:
        raise ValueError(f"cut and propagation must be two different crystal axes, got {cut!r}, {propagation!r}")
    transverse = ({"x", "y", "z"} - {cut, propagation}).pop()
    kind = lambda axis: "ln_e" if axis == "z" else "ln_o"  # noqa: E731
    return (kind(propagation), kind(transverse), kind(cut))


# Thin-film lithium niobate: 600 nm x-cut LN, fully etched, SiO2 below and above. Isotropic with
# the extraordinary index (TE modes of x-cut LN propagating along y see n_e); the full tensor is
# core_kind=lithium_niobate_axes("x", "y") (BEEF #29). Pass sidewall_angle (e.g. 65) for etched ridges. dispersive=False: the Sellmeier
# index is frozen at the band centre (as the Lumerical / Tidy3D TO backends use it).
TFLN_600 = MaterialStack(wg_height=0.60, sz=3.0, core_kind="ln_e", dispersive=False)


class RibStack(MaterialStack):
    """A partially etched film on a substrate under a separate cover: a slab of the core
    material, `film_height - etch_depth` thick, everywhere, and the drawn polygons as ridges
    etched `etch_depth` down into the film (angled walls with `sidewall_angle`, mask at
    `reference_plane`, as MaterialStack). Below the film: `clad_kind` (the BOX); above the
    slab and around the ridges: `cover_kind` (e.g. "air"). The film is centred on z = 0, so
    `wg_height` (= `film_height`) keeps its meaning for the solvers' windows.

    Drawn through the layered-stack protocol (`fdtdx_layers`): FDTDX, Lumerical and Tidy3D
    draw it as they draw any layered stack, MEEP's FDTDSolver as background blocks plus the
    ridge prisms, meow EME through `extrusion_rules_at`. Non-dispersive (indices frozen at
    the band centre) in MEEP and FDTDX.

    `core_kind` may be three kinds (diagonal anisotropy, BEEF #29), e.g.
    `lithium_niobate_axes("x", "y")`: slab and ridges are then the same diagonal crystal
    (a `DiagEps` in the layer table), substrate and cover stay isotropic.
    """

    meep_layers = True          # FDTDSolver (MEEP) draws it from fdtdx_layers

    def __init__(self, film_height: float = 0.6, etch_depth: float = 0.4, sz: float = 3.0,
                 core_kind="ln_e", clad_kind: str = "sio2", cover_kind: str = "air",
                 sidewall_angle: float = 90.0, reference_plane: str = "top", dispersive: bool = False,
                 wall_profile=None):
        if not 0 < etch_depth <= film_height:
            raise ValueError(f"etch_depth {etch_depth} must be in (0, film_height {film_height}]")
        if cover_kind not in _SELLMEIER and cover_kind != "air":
            raise ValueError(f"cover_kind={cover_kind!r} is not in _SELLMEIER (available: {sorted(_SELLMEIER)})")
        super().__init__(wg_height=film_height, sz=sz, dispersive=dispersive, core_kind=core_kind,
                         clad_kind=clad_kind, sidewall_angle=sidewall_angle, reference_plane=reference_plane,
                         wall_profile=wall_profile)
        self.film_height, self.etch_depth, self.cover_kind = float(film_height), float(etch_depth), cover_kind

    # z levels, film centred on 0
    @property
    def z_bottom(self) -> float:
        return -0.5 * self.film_height

    @property
    def z_slab(self) -> float:
        """Top of the unetched slab (= bottom of the ridges)."""
        return self.z_bottom + self.film_height - self.etch_depth

    @property
    def z_top(self) -> float:
        return 0.5 * self.film_height

    def cover_index(self, wl: float) -> float:
        return float(sellmeier_index(self.cover_kind, wl))

    def cache_key(self) -> dict:
        # an anisotropic core's three kinds (x, y, z) stand in core_kind; isotropic keys unchanged
        key = {"model": "rib-v1", "film_height": self.film_height, "etch_depth": self.etch_depth,
               "sz": self.sz, "core_kind": (self.core_kind if self.is_isotropic() else
                                            self.core_kind.cache_key() if self.has_full_tensor() else
                                            list(self.core_axes)),
               "clad_kind": self.clad_kind, "cover_kind": self.cover_kind}
        if self.has_slanted_walls():
            key.update(sidewall_angle=self.sidewall_angle, reference_plane=self.reference_plane,
                       slanted_joins="union-v1")
            key.update(self.wall_profile.cache_key())            # {} without a lean (BEEF #28)
        return key

    def fdtdx_layers(self, wavelength: float) -> dict:
        """Layered-stack description (device frame, eps at `wavelength`): substrate, slab and
        cover as background, the ridges as the (2, 0) extrusion. An anisotropic core gives the
        slab and the ridges a `DiagEps` (the unetched film is the same crystal)."""
        e_core = self.core_eps(wavelength)
        e_sub = self.clad_index(wavelength) ** 2
        e_cov = self.cover_index(wavelength) ** 2
        background = [(-np.inf, self.z_bottom, e_sub), (self.z_bottom, self.z_slab, e_core),
                      (self.z_slab, np.inf, e_cov)]
        ridge = ((2, 0), self.z_slab, self.z_top, e_core)
        if self.has_slanted_walls():
            ridge = ridge + (self.sidewall_angle, self.reference_plane)
            if self.wall_profile.leaning:
                ridge = ridge + (self.wall_profile.lean, self.wall_profile.lean_direction)
        return {"background": background, "extrusions": [ridge]}

    def extrusion_rules_at(self, wl: Optional[float] = None) -> dict:
        """meow rules: substrate / slab / cover on the (1, 0) window box, the ridge on (2, 0)
        (mesh order 1 wins over the box)."""
        import meow as mw

        self.require_diagonal("meow EME extrusion rules (meow takes a diagonal permittivity)")

        def mat(kind):
            return meow_material(kind) if wl is None else _flat_meow_material(kind, float(wl))
        # an anisotropic film (slab and ridges): the stand-in EMESolver swaps per axis (BEEF #29)
        core = (mat(self.core_kind) if self.is_isotropic()
                else anisotropic_core_meow_material(self.core_axes, wl))
        sub, cov, sz = mat(self.clad_kind), mat(self.cover_kind), self.sz
        if self.has_slanted_walls():
            from ..geometry.sidewall import slanted_extrusion_rule
            ridge = slanted_extrusion_rule(material=core, h_min=self.z_slab, h_max=self.z_top, mesh_order=1,
                                           sidewall_angle=self.sidewall_angle,
                                           reference_plane=self.reference_plane,
                                           lean=self.wall_profile.lean,
                                           lean_direction=self.wall_profile.lean_direction)
        else:
            ridge = mw.GdsExtrusionRule(material=core, h_min=self.z_slab, h_max=self.z_top, mesh_order=1)
        return {
            (2, 0): [ridge],
            (1, 0): [mw.GdsExtrusionRule(material=sub, h_min=-sz / 2, h_max=self.z_bottom, mesh_order=2),
                     mw.GdsExtrusionRule(material=core, h_min=self.z_bottom, h_max=self.z_slab, mesh_order=2),
                     mw.GdsExtrusionRule(material=cov, h_min=self.z_slab, h_max=sz / 2, mesh_order=2)],
        }


# LNO PDK: 600 nm x-cut LiNbO3, 400 nm etch (200 nm slab), SiO2 BOX, air cover; isotropic n_e
# (x-cut TE propagating along y). Pass sidewall_angle for etched ridges. The full x-cut tensor:
# RibStack(..., core_kind=lithium_niobate_axes("x", "y")) (BEEF #29).
LNOI_RIB = RibStack(film_height=0.6, etch_depth=0.4, sz=3.0, core_kind="ln_e", clad_kind="sio2",
                    cover_kind="air")
