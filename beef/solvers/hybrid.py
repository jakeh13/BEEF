# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""HybridSolver: generic N-section cascade combining any mix of solvers.

Any solver type — FDTDSolver, EMESolver, or a custom class — can occupy any
position in the chain, in any order, as long as it implements:

    solve_section(geometry, wavelengths, x0, x1,
                  n_modes_in, n_modes_out,
                  stub_left=0.0, stub_right=0.0,
                  **geometry_kwargs) -> complex ndarray [M, n_modes_out, n_modes_in]

Each section's matrix is the modal transfer function between the section's
left and right interfaces. The full-device response is the matrix-chain
product of the per-section matrices, contracted over the mode index shared
at each internal interface:

    alpha_full[m] = M_K[m] @ M_{K-1}[m] @ ... @ M_1[m]

This is the direct generalization of the slide-4 formula
    alpha_full[m] = sum_n alpha_in[m,n] * alpha_mm[m,n] * alpha_out[m,n]
to an arbitrary number of sections (>= 2) and arbitrary (possibly
non-diagonal) per-section transfer matrices — the sum over n above is exactly
what the matrix product contracts over.

Nothing in this module knows about any particular device type; the geometry
and its section boundaries are supplied by the caller.

Mirror-section reuse: for a left-right mirror-symmetric chain (e.g. a
splitter whose output taper is its input taper reversed), the output-side
section's transfer matrix is just the input-side section's transpose (mode
axes swapped) — the same reciprocity argument solve_section() already uses
internally, one level up (see FDTDSolver.solve_section()'s docstring).
`mirror_pairs` declares this at construction time, like meep's mp.Mirror is
declared once on mp.Simulation rather than re-specified per run — it's a
fact about the device's section topology, not something that changes call
to call. Unlike meep's symmetry (a structural property of one simulation),
BEEF's geometry_kwargs (input_idx/output_idx) can change which physical
port is actually live between solve() calls, so the geometric guardrail
that backs a mirror_pairs entry is re-checked every solve() call using that
call's actual kwargs, not just once at construction. If a device needs
different mirror configurations across different solve() calls (e.g. one
output port mirrors the input, another doesn't), construct two HybridSolver
instances sharing the same solvers/boundaries/interface_modes and a single
`cache` dict — cache keys are solver-identity/x-range/kwargs based, not tied
to the HybridSolver instance, so sections still dedupe across both.

Persistent save-folder cache: solve()/solve_length_sweep()'s `save_dir`
parameter is a separate, disk-persistent counterpart to `cache` (which only
dedupes in-memory, within/across calls in one process) — see beef/cache/.
Forwarded to each section solver's solve_section()/
solve_section_length_sweep() call, opt-in per solver (only solvers that
implement a save_dir parameter receive it; see _supports_save_dir()).
`cache_only` rides alongside it the same way (see _supports_cache_only()) —
demands a cache hit per section instead of falling back to simulating.
"""
from __future__ import annotations

import contextlib
import inspect
import logging
import warnings
from dataclasses import dataclass, field
from typing import (Any, Callable, Dict, List, Literal, NamedTuple, Optional, Sequence,
                    Tuple, Union)

import numpy as np

from .. import timing as _timing

from ..geometry.base import assert_uniform_cross_section
from ..mode_identity import (
    best_correspondence, field_overlap_matrix, mesh_cell_centers, overlap_diagnostics,
    self_overlap_diagnostics, stack_meow_mode_fields,
)
from ..results.smatrix import SMatrix
from .._log import get_logger

logger = get_logger(__name__)

# Fallback diagnostic-mesh resolution (pixels/µm) for
# check_mode_correspondence, used only when neither adjoining solver exposes
# a `res` to derive one from. See _interface_diagnostic_mesh() for why this
# is a RESOLUTION and not a fixed pixel count.
_CORR_DEFAULT_RES = 40.0
# Half-width (µm) of the query window straddling an interior interface x —
# small enough to sit inside a straight/uniform stub, per
# CompoundGeometry.section_prisms()'s own cut-inside-a-taper failure mode.
_CORR_HALF_SPAN = 0.05
# Item 5's tolerance for "do the sections resolve the same index".
# Above the dispersive FDTD fit's ~1e-3 worst-case departure from exact
# Sellmeier (the EME keeps exact, so the two legitimately differ by that
# much), and far below the ~0.008 in n_Si a band-centre-frozen medium is
# wrong by at the O-band edges. So it passes the fixed configuration and
# fails the broken one -- which is the only way it earns its place.
_MATERIAL_INDEX_TOL = 2e-3


CALIBRATION_TARGETS = ("none", "fdtd", "mode_solver")
REFERENCE_MODE_SOLVERS = ("auto", "meep", "tidy3d", "lumerical")
# The mode solver that matches each FDTD engine (`HybridSolver._engine_mode_solver`): the
# EME bodies' "auto" mode solver and the "auto" reference both resolve through it.
_ENGINE_MODE_SOLVER = {"FDTDSolver": "meep", "LumericalFDTDSolver": "lumerical",
                       "Tidy3DFDTDSolver": "tidy3d", "FDTDXSolver": "tidy3d"}
# Reference-mode matching (calibration_target="mode_solver"): the high-resolution reference
# modes are assigned to the FDTD-side interface modes by the Hungarian algorithm on -eta,
# and an assigned pair below this transverse-E overlap raises. Measured matched overlaps
# between averaged MPB and get_eigenmode modes: >= 0.995 on all 14 modes of the 2x2 MMI body
# (res 40), 0.9999 on the DC supermodes (res 80); a TE/TM pair mixed at a crossing falls
# well below 0.9, so 0.9 separates "same mode, other solver" from "ambiguous".
_REFERENCE_MATCH_MIN_OVERLAP = 0.9
# Wavelengths the reference-mode matching samples (ends and centre of the band).
_REFERENCE_MATCH_ANCHORS = 3


def _engine_of(solver) -> Optional[str]:
    """The mode solver matching `solver`'s FDTD engine, or None for a non-FDTD solver."""
    for cls in type(solver).__mro__:
        if cls.__name__ in _ENGINE_MODE_SOLVER:
            return _ENGINE_MODE_SOLVER[cls.__name__]
    return None
_CALIBRATE_BODY_NEFF_DEPRECATION = (
    "HybridSolver.calibrate_body_neff is deprecated and will be removed in a future "
    "release; use calibration_target='fdtd' / 'none'")


class BodyCalibration(NamedTuple):
    """What `calibration_target="mode_solver"` did to one body section.

    Attributes:
        target: always ``"mode_solver"``.
        beta_ref: ``[n_wl, n_modes]`` rad/µm from the reference mode solve -- what the body
            propagates on.
        beta_fdtd: ``[n_wl, n_modes]`` rad/µm the neighbouring FDTD actually accumulates on
            this cross-section (its phase-fit calibration), or None without stub correction
            or an FDTD neighbour.
        stub_dbeta: ``beta_ref - beta_fdtd`` (the per-mode stub correction rate), or None.
        stub_lengths: ``{section index: straight stub length (µm)}`` the correction was
            applied over, filled in after the pass.
        reference_mode_solver, reference_resolution: the reference solve's settings
            (the resolved solver when "auto" was asked for).
        fdtd_calibration: the FDTD `BetaCalibration` behind `beta_fdtd` (None if absent).
        material_correction: the FDTD source's `material_correction` (None if off).
        reference_order: ``order[i]`` = the reference mode (n_eff-sorted index) assigned to
            interface mode i by the overlap matching; None when no field matching ran
            (n_eff order kept).
        reference_match_overlap: ``[n_modes]`` transverse-E overlap of each assigned pair
            (minimum over the sampled wavelengths), or None.
        tapered: True when the body is multi-cell and every cell's modes (fields and
            n_eff) came from the reference solve resampled onto the EME mesh; beta_ref,
            beta_fdtd and stub_dbeta are then None.
    """

    target: str
    beta_ref: np.ndarray
    beta_fdtd: Optional[np.ndarray]
    stub_dbeta: Optional[np.ndarray]
    stub_lengths: Dict[int, float]
    reference_mode_solver: str
    reference_resolution: float
    fdtd_calibration: Any = None
    material_correction: Optional[dict] = None
    reference_order: Optional[List[int]] = None
    reference_match_overlap: Optional[np.ndarray] = None
    tapered: bool = False


def straight_stub_length(geometry, x_iface: float, x_far: float, kwargs: Optional[dict] = None,
                         tol: float = 1e-3, step: float = 0.005) -> float:
    """Length (µm) of uniform cross-section running from `x_iface` toward `x_far`.

    This is the straight stub of an FDTD section next to an EME body (or the straight
    de-embedding run behind any port), i.e. where a per-mode stub phase correction
    ``exp(i (beta_ref - beta_FDTD) s)`` applies. Scans ``width_at``/``center_at`` in
    `step` increments against the cross-section at `x_iface`, then bisects the first
    change to ~1e-6 of `step`. Returns ``|x_far - x_iface|`` if nothing changes.
    `kwargs` go to ``width_at``/``center_at``; a geometry that rejects them is queried
    without.
    """
    span = abs(x_far - x_iface)
    if span == 0.0:
        return 0.0
    sgn = 1.0 if x_far > x_iface else -1.0
    kwargs = dict(kwargs or {})
    try:
        geometry.width_at(x_iface, **kwargs)
        geometry.center_at(x_iface, **kwargs)
    except TypeError:
        kwargs = {}
    w0, c0 = geometry.width_at(x_iface, **kwargs), geometry.center_at(x_iface, **kwargs)

    def same(d):
        x = x_iface + sgn * d
        return (abs(geometry.width_at(x, **kwargs) - w0) <= tol
                and abs(geometry.center_at(x, **kwargs) - c0) <= tol)

    good, d = 0.0, step
    while d < span:
        if not same(d):
            bad = d
            for _ in range(30):
                mid = 0.5 * (good + bad)
                good, bad = (mid, bad) if same(mid) else (good, mid)
            return good
        good, d = d, d + step
    return span if same(span) else good


def _supports_save_dir(method) -> bool:
    return "save_dir" in inspect.signature(method).parameters


def _supports_cache_only(method) -> bool:
    return "cache_only" in inspect.signature(method).parameters


def _supports_neff_override(method) -> bool:
    return "neff_override" in inspect.signature(method).parameters


def _supports_cell_neff_override(method) -> bool:
    return "cell_neff_override" in inspect.signature(method).parameters


def _supports_pad(method) -> bool:
    return "pad" in inspect.signature(method).parameters


@dataclass(frozen=True)
class MirrorSpec:
    """A `mirror_pairs` value richer than a bare partner index.

    `mirror_pairs={2: 0}` says "section 2's matrix is section 0's transpose"
    and validates that against section 2's and section 0's OWN kwargs for
    this call. That covers the case where both ends of the device select the
    same physical branch — the bar path of a 2x2, say.

    It cannot express the CROSS path, where the two ends select DIFFERENT
    branches: section 0 excited on the top arm, section 2 measured on the
    bottom. There the reused matrix is not section 0 as this call solved it,
    but section 0 as it WOULD have been solved on the other arm — which, for
    a transversely mirror-symmetric device, is the solved matrix times a
    per-mode parity vector. This class declares both halves of that:

        mirror_pairs={2: MirrorSpec(section=0,
                                    partner_kwargs={"input_idx": 0},
                                    mode_signs=MODE_SIGNS)}

    yielding  M_2 = ((M_0 * mode_signs) ** T)  where M_0 is the matrix
    section 0 was actually solved for.

    This is what keeps the whole two-excitation response coming from ONE
    FDTD simulation through the supported API, rather than only through a
    hand-rolled einsum.

    Attributes:
        section: index of the section whose matrix is reused. Must be < the
            key it is declared under, and must not itself be mirrored
            (no chained mirroring), exactly as a bare int partner.
        partner_kwargs: the geometry kwargs the reused matrix is being
            REINTERPRETED as having been solved under. None (default) means
            "the partner's own kwargs for this call", which reproduces the
            bare-int behaviour exactly. When set, two things are checked
            instead of one -- see HybridSolver._validate_mirror_pair().
        mode_signs: optional [n] parity vector applied to the partner's
            matrix along its OUTPUT mode axis before transposing. Entries
            must be +/-1. None means all +1 (a pure transpose). The string
            "auto" derives the vector from the mirror symmetry of the
            partner solver's own interface eigenmodes (see
            `mirror_mode_parities()`), so no two-arm FDTD run is needed to
            measure it; the result is in `HybridSolver.last_mode_signs`.
        transverse_axis: the y coordinate the two branches are mirror images
            about, used only when partner_kwargs is set, to check that the
            parity relation is even applicable. Defaults to 0.0, which is
            every centred BEEF device. With mode_signs="auto" it is also the
            axis the interface modes are reflected about.
        parity_min_ratio: mode_signs="auto" only. Each mode's normalized
            mirror overlap |r_n| (1 for a perfectly even or odd mode) must
            reach this, or the solve raises rather than guess a sign: an
            asymmetric cross-section, or two near-degenerate modes of
            opposite parity mixed by the eigensolver, both land well below.
    """

    section: int
    partner_kwargs: Optional[Dict[str, Any]] = None
    mode_signs: Optional[Any] = None
    transverse_axis: float = 0.0
    parity_min_ratio: float = 0.9

    def __post_init__(self):
        if isinstance(self.mode_signs, str):
            if self.mode_signs != "auto":
                raise ValueError(
                    f"MirrorSpec.mode_signs: the only string value is 'auto', "
                    f"got {self.mode_signs!r}."
                )
            if not 0.0 < float(self.parity_min_ratio) <= 1.0:
                raise ValueError(
                    f"MirrorSpec.parity_min_ratio must be in (0, 1], got "
                    f"{self.parity_min_ratio!r}."
                )
        elif self.mode_signs is not None:
            signs = np.asarray(self.mode_signs)
            if signs.ndim != 1:
                raise ValueError(
                    f"MirrorSpec.mode_signs must be a 1-D vector, got shape "
                    f"{signs.shape}."
                )
            if not np.all(np.isin(signs, (-1, 1))):
                bad = sorted({v for v in np.unique(signs) if v not in (-1, 1)})
                raise ValueError(
                    f"MirrorSpec.mode_signs entries must all be +1 or -1, got "
                    f"{bad} as well. This is a mode PARITY vector — a value "
                    f"other than +/-1 would silently rescale the reused "
                    f"matrix rather than reinterpret which arm it belongs to."
                )
        if self.partner_kwargs is None and self.mode_signs is not None:
            raise ValueError(
                "MirrorSpec: mode_signs was given without partner_kwargs. A "
                "parity vector only means something when the reused matrix is "
                "being reinterpreted as a DIFFERENT excitation; with the "
                "partner's own kwargs the relation is a plain transpose. Pass "
                "partner_kwargs naming the other branch, or drop mode_signs."
            )

    @property
    def is_auto(self) -> bool:
        return isinstance(self.mode_signs, str)

    @property
    def signs_array(self) -> Optional[np.ndarray]:
        """The explicit parity vector; None for no vector and for "auto"
        (resolved per solve by HybridSolver)."""
        if self.mode_signs is None or self.is_auto:
            return None
        return np.asarray(self.mode_signs, dtype=float)


def mirror_mode_parities(fields: Dict[str, np.ndarray], y: np.ndarray,
                         axis: float = 0.0,
                         min_ratio: float = 0.9) -> Tuple[np.ndarray, np.ndarray]:
    """Per-mode parity of a set of interface eigenmodes under the transverse
    reflection y -> 2*axis - y, as the sign a MirrorSpec parity vector needs.

    For mode n with transverse fields (E_y, E_z)(y, z) on a grid symmetric
    about `axis`:

        r_n = Re sum[ E_y(y) E_y*(y') - E_z(y) E_z*(y') ] / sum(|E_y|^2 + |E_z|^2),
        y' = 2*axis - y,

    and p_n = sign(r_n). The minus on E_z is the vector reflection (E_y
    flips with y, E_z does not), taken relative to the launch mode, a
    y-polarized (TE-like) fundamental: the opposite arm's launch mode is the
    reflected one with the same gauge, so its own reflection sign cancels.
    In practice p_n is the mirror parity of the mode's E_y, with E_z's
    (opposite-parity, for a TE-like mode) contribution adding coherently
    instead of cancelling. |r_n| is 1 for a clean even/odd mode; it is
    phase-gauge independent (each term pairs a field with its own conjugate).

    Args:
        fields: dict with 'Ey' and 'Ez', complex, shape [n_modes, ny, nz].
        y: the ny transverse sample positions (µm); must be symmetric about
            `axis` (y[::-1] == 2*axis - y).
        axis: mirror line (µm).
        min_ratio: raise ValueError if any |r_n| is below this.

    Returns:
        (signs, ratios): int array of +/-1 and the signed r_n, both [n_modes].
    """
    y = np.asarray(y, dtype=float)
    span = float(np.ptp(y)) if y.size > 1 else 1.0
    if not np.allclose(y[::-1], 2.0 * axis - y, rtol=0.0, atol=1e-6 * span + 1e-12):
        raise ValueError(
            f"mirror_mode_parities: the y samples are not symmetric about "
            f"axis={axis:.6g} µm (range {y.min():.6g}..{y.max():.6g}, "
            f"{y.size} points); reflect-and-compare needs a mirror-symmetric grid."
        )
    ey = np.asarray(fields["Ey"])
    ez = np.asarray(fields["Ez"])
    num = np.sum(ey * np.conj(ey[:, ::-1, :]) - ez * np.conj(ez[:, ::-1, :]), axis=(1, 2))
    den = np.sum(np.abs(ey) ** 2 + np.abs(ez) ** 2, axis=(1, 2))
    if np.any(den <= 0):
        raise ValueError(
            f"mirror_mode_parities: mode(s) {np.flatnonzero(den <= 0).tolist()} "
            f"have no transverse field on the sample grid."
        )
    ratios = np.real(num) / den
    bad = np.flatnonzero(np.abs(ratios) < min_ratio)
    if bad.size:
        detail = ", ".join(f"mode {i}: r={ratios[i]:+.3f}" for i in bad)
        raise ValueError(
            f"mode_signs='auto': {bad.size} interface mode(s) are not clearly "
            f"even or odd about y={axis:.6g} µm ({detail}; need |r| >= "
            f"{min_ratio:g}). The cross-section is not mirror-symmetric, or the "
            f"eigensolver returned a near-degenerate pair as a mixture. Pass an "
            f"explicit mode_signs vector measured from a two-arm run instead."
        )
    return np.where(ratios >= 0, 1, -1).astype(int), ratios


def interface_mode_parities(solver, geometry, wavelength: float, x_iface: float,
                            n_modes: int, transverse_axis: float = 0.0,
                            min_ratio: float = 0.9, res: Optional[float] = None,
                            pad: Optional[float] = None,
                            **geometry_kwargs) -> Tuple[np.ndarray, np.ndarray]:
    """Mirror parity (+/-1 per mode) of `solver`'s first `n_modes` eigenmodes
    at the cross-section x = `x_iface`: what MirrorSpec(mode_signs="auto")
    uses, callable directly for a hand-assembled cascade.

    For an FDTD-type solver (`section_mode_fields()`), these are the
    get_eigenmode() fields its interface coefficients are projected on, solved
    on the initialized grid (a mode solve; no time-stepping). An EME-type
    solver (`section_modes()`) is sampled on its own mesh, which must then be
    symmetric about `transverse_axis`.

    Args:
        res: sampling resolution (px/µm); default the solver's own `res`.
        pad: straight clearance for the FDTD mode cell (see
            FDTDSolver._build_section_mode_sim); default 0.1 µm, which stays
            inside a 0.25 µm body stub.
        geometry_kwargs: section geometry kwargs (e.g. input_idx).

    Returns:
        (signs, ratios) as `mirror_mode_parities()`.
    """
    a = float(transverse_axis)
    x0, x1 = x_iface - _CORR_HALF_SPAN, x_iface + _CORR_HALF_SPAN
    domain = HybridSolver._interface_domain_size(solver)
    if domain is None:
        raise ValueError(
            f"{type(solver).__name__} exposes no domain size (sim_width/sim_height "
            f"or oxide_width/oxide_height); pass an explicit mode_signs."
        )
    if res is None:
        res = float(getattr(solver, "res", None) or _CORR_DEFAULT_RES)
    if hasattr(solver, "section_mode_fields"):
        mesh = HybridSolver._interface_diagnostic_mesh(domain[0], domain[1], res)
        yc, zc = mesh_cell_centers(mesh)
        yc = np.asarray(yc, dtype=float)
        yc = yc - yc.mean() + a
        kw = dict(geometry_kwargs)
        if _supports_pad(solver.section_mode_fields):
            kw["pad"] = 0.1 if pad is None else float(pad)
        result = solver.section_mode_fields(geometry, wavelength, x0, x1, n_modes, yc, zc, **kw)
        fields = {name: np.asarray(result[name]) for name in ("Ey", "Ez")}
    elif hasattr(solver, "section_modes"):
        mesh = solver._build_mesh() if hasattr(solver, "_build_mesh") else \
            HybridSolver._interface_diagnostic_mesh(domain[0], domain[1], res)
        yc, _ = mesh_cell_centers(mesh)
        modes, _ = solver.section_modes(geometry, wavelength, x0, x1, n_modes,
                                        mesh=mesh, **geometry_kwargs)
        stacked = stack_meow_mode_fields(modes)
        fields = {name: np.asarray(stacked[name]) for name in ("Ey", "Ez")}
    else:
        raise ValueError(
            f"{type(solver).__name__} has no section_mode_fields()/section_modes() "
            f"hook to sample its interface modes; pass an explicit mode_signs."
        )
    signs, ratios = mirror_mode_parities(fields, yc, axis=a, min_ratio=min_ratio)
    if signs.shape[0] != n_modes:
        raise ValueError(f"sampled {signs.shape[0]} interface modes, expected {n_modes}.")
    return signs, ratios


def _mirror_spec(value: Union[int, MirrorSpec]) -> MirrorSpec:
    """Normalize a mirror_pairs value; a bare int is the historical form."""
    if isinstance(value, MirrorSpec):
        return value
    if isinstance(value, (int, np.integer)):
        return MirrorSpec(section=int(value))
    raise ValueError(
        f"mirror_pairs values must be an int section index or a MirrorSpec, "
        f"got {type(value).__name__}."
    )


class HybridSolver:
    """Chains an arbitrary sequence of solvers across contiguous device sections.

    Args:
        solvers: ordered list of solver instances (length >= 2), left to
            right. Any mix of solver types/order is supported as long as
            each implements solve_section() (see module docstring).
        boundaries: list of len(solvers)+1 x-positions (device frame, µm)
            partitioning the device. boundaries[0] / boundaries[-1] are the
            true physical port locations; the len(solvers)-1 interior points
            are the cuts between consecutive solvers.
        interface_modes: list of len(solvers)-1 ints — number of modes
            carried at each internal interface between consecutive solvers.
        mirror_pairs: optional {k: j} map — section k's transfer matrix is
            reused as section j's transposed result instead of being solved
            (see module docstring). j must be < k (the partner must already
            be solved earlier in the left-to-right loop) and must not itself
            be a mirrored section (no chained/transitive mirroring).

            A value may also be a `MirrorSpec` instead of a bare int, which
            additionally expresses a CROSS-EXCITATION reuse: section k
            measures a branch the partner's own excitation never touched, so
            the partner's matrix is reinterpreted as the other arm's (via a
            `mode_signs` parity vector) before being transposed. This is what
            lets a device whose two excitations are transverse mirror images
            — the 2x2 MMI's bar and cross paths — get its whole response from
            a single FDTD simulation through solve()/solve_length_sweep()
            rather than a hand-rolled einsum. See `MirrorSpec`.

            Both forms are re-validated geometrically on every solve() call;
            the MirrorSpec form adds a second check (the partner's two
            excitations really are transverse mirror images) so that
            partner_kwargs cannot become an unchecked escape hatch.
        mirror_axis: x-position sections are reflected about, for the
            geometric guardrail. Defaults to the device midpoint,
            (boundaries[0] + boundaries[-1]) / 2.
        mirror_check_samples: number of x points sampled across each
            mirrored section's span when checking width_at/center_at
            symmetry (see _validate_mirror_pair).
        mirror_check_tol: tolerance (µm) for the width_at/center_at
            symmetry check — tight enough to catch a wrong input_idx/
            output_idx pairing (a port-pitch-scale mismatch) while
            tolerant of floating-point noise.
        last_calibrations: `{section index: BetaCalibration}` from the most
            recent solve — the measurement behind `calibration_target="fdtd"`, kept so
            a caller can plot it with `beef.plot_beta_calibration()`. Empty when
            `calibration_target` is "none", and replaced (not appended to) on
            every solve — except that a section served from the in-memory
            `cache=` dict carries its previous entry forward, since that hit
            means this solve is reusing the matrix that calibration produced.
            Without that, a script calling `solve()` once per output port with
            a shared cache reads back an empty dict and plots nothing. Read it
            after solving; see `mmi_1x2_hybrid.py` for the usual four lines.
        calibrate_body_neff: Deprecated alias for calibration_target='fdtd' (True) / 'none' (False).
        calibration_target: which β each uniform body section propagates on.
            ``"none"`` (default): the body solver's own modes. ``"fdtd"``: the β
            the neighbouring FDTD sections actually accumulate, measured by a
            phase fit over `calibrate_lengths`. ``"mode_solver"``: a converged
            reference mode solve (`reference_mode_solver` at
            `reference_resolution`), i.e. the continuum β rather than the FDTD
            grid's; with `stub_correction` the FDTD sections' straight stubs are
            moved onto that β too.

            Why the choice matters. A body's coupling depends on Δβ between its
            modes, a small difference of two large β, so a few-tenths-of-a-
            percent β error becomes a several-percent coupling error. Against a
            converged reference, unaveraged MPB modes (`eps_averaging=False`,
            `compute_modes_meep`) read 0.12-0.24 rad/µm LOW on the 2x2 MMI body
            at 40 px/µm (#39); the default averaged MPB path reads 0.02-0.04
            low there, while meep's Yee grid at 40 px/µm
            accumulates +0.02-0.07 rad/µm too much phase. ``"fdtd"`` therefore
            buys consistency with a same-grid full-device FDTD run (both carry
            the grid's β); ``"mode_solver"`` instead targets the continuum
            device, with the stub correction keeping the FDTD sections' straight
            stubs on the same β.

            ``"fdtd"`` and ``"mode_solver"`` (whose stub correction needs the
            same phase fit) cost `len(calibrate_lengths)` extra FDTD section
            solves per body, cached under `save_dir` like any other. They apply
            only to sections whose solver has no `section_mode_beta()` of its
            own -- in practice the EME bodies; an all-FDTD chain is unaffected.
            None (default) follows the deprecated `calibrate_body_neff` (False
            or unset -> "none", True -> "fdtd"); passing both with different
            meanings raises.

            Under ``"mode_solver"`` a UNIFORM body never runs a mode solve at
            its own resolution: it propagates diagonally on the reference β
            (EMESolver's neff_override path), and the only other solves are the
            reference itself and the FDTD phase fit for the stub correction.
            The reference modes are put in the interface order by transverse-
            field overlap with the neighbouring section's port modes (Hungarian
            on -eta, reference fields resampled onto the body mesh, at the band
            ends and centre); an assigned overlap below 0.9, or an assignment
            that changes across the band, raises. Without a field-sampling
            neighbour the n_eff order is kept. A TAPERED (multi-cell) body runs
            the real multi-cell EME with every cell's modes, fields and n_eff,
            from the reference solve resampled onto the EME mesh, so no cell is
            solved at the body resolution and no resolutions are mixed;
            `cell_neff_fn` stays available as the explicit alternative (it
            then takes precedence).
        reference_mode_solver: mode solver of the ``"mode_solver"`` reference.
            ``"auto"`` (default): the one matching the chain's FDTD engine,
            through the same resolver as the EME bodies' ``mode_solver="auto"``
            -- MEEP -> MPB with subpixel averaging (raises if a body EMESolver
            has ``eps_averaging=False``: unaveraged MPB is not a converged
            reference), Lumerical -> Lumerical FDE, Tidy3D / FDTDX -> meow's
            LOCAL Tidy3D solver (no credits), no FDTD section -> Tidy3D; a
            chain mixing FDTD engines raises and asks for an explicit choice.
            ``"tidy3d"``, ``"lumerical"`` or ``"meep"`` (always the averaged
            MPB path) override it.
        reference_resolution: mesh resolution (px/µm) of the reference solve,
            on the body solver's own transverse window and stack. Default 160.
            A fixed number: **checking that the reference is converged is the
            caller's job**, e.g. by repeating the solve at double the
            resolution and comparing β. It may equal the body's own resolution
            (then the reference is not a converged one, which is logged).
        stub_correction: with ``"mode_solver"``, multiply each FDTD section's
            S-matrix by ``exp(i[(β_ref,i - β_FDTD,i) s_i + (β_ref,j - β_FDTD,j)
            s_j])`` at the ports facing a calibrated body, where ``s`` is the
            straight stub of body cross-section inside that section (from
            `width_at`/`center_at`) and β_FDTD is the neighbour's phase-fit
            calibration (costs the same FDTD runs as ``"fdtd"``). Same sign as
            meow's ``exp(+2j π n L / λ)``; applied after mirroring. None
            (default) means True under ``"mode_solver"``; True with any other
            target raises. A uniform straight chain then carries
            ``exp(i β_ref L_total)`` wherever it is cut; bends and tapers inside
            the FDTD sections keep the grid's β (see
            `beef.calibration.platform` for that part).
        cell_neff_fn: optional callable ``(k, geometry, wavelengths, n_modes, x0, x1)``
            returning ``[len(wavelengths), n_cells, n_modes]`` of n_eff for
            section ``k``, or None to leave that section alone. This is the
            TAPERED-body counterpart of ``calibration_target="fdtd"``, which is
            hard-refused on a taper because it propagates a section as one
            diagonal ``exp(2j·π·n_eff·L/λ)`` -- no mode mixing, the very
            effect a taper exists to produce. A per-cell array instead keeps
            the multi-cell solve and all its interface S-matrices and
            calibrates only the propagation inside each cell; see
            ``EMESolver.solve_section(cell_neff_override=...)``.

            Supplied by the caller rather than measured here because an
            intermediate taper width has no neighbouring FDTD section to take
            β from -- it must be interpolated from a β(width) curve built with
            ``FDTDSolver.section_mode_beta()``. Returning a non-None array for
            a section that ``calibration_target="fdtd"`` already calibrated raises,
            rather than letting one silently win.
        calibrate_lengths: section lengths (µm) the calibration fits β over.
            None (default) lets `FDTDSolver.section_mode_beta()` choose them —
            three β-capped lengths at `[spacing, 2*spacing, 3*spacing]`, NOT
            `[span/2, span]`; see that method for why the spacing is derived
            from β rather than from the body span. Widening
            the spacing risks the 2π branch ambiguity
            `FDTDSolver.section_mode_beta()` guards against; it will raise
            rather than guess.
        calibrate_kwargs: extra keyword arguments passed **only** to the
            calibration source's `section_mode_beta()` call, never to the
            section's own solver. None (default) preserves the historical
            behaviour exactly: the calibration receives just the
            `monitor_center`/`monitor_size` auto-extracted from the calibrated
            section's own `geometry_kwargs`.

            This exists because one `geometry_kwargs` dict per section serves
            two different consumers — the section solver and the calibration
            source — and a device can legitimately need a setting on one but
            not the other. `directional_coupler_hybrid.py` is the case: it
            pins an interface monitor on the calibration but deliberately not
            on the EME body sweep. Forcing them to agree is not harmless,
            because `EMESolver.solve_section_length_sweep()` funnels unknown
            `**kwargs` into `geometry_kwargs`, which is part of the cache
            fingerprint — so adding a monitor key purely for the calibration's
            benefit silently invalidates the body's cached result. Entries here
            take precedence over the auto-extracted ones per key.
        check_mode_correspondence: verify, at each interior interface, that
            the adjoining solvers' mode bases actually name the same modes in
            the same order — the assumption solve()'s matrix-chain
            contraction otherwise makes with no runtime check at all (see
            module docstring). **Default False** — opt-in, since it costs two
            extra cheap eigenmode solves per interior interface per solve()/
            solve_length_sweep() call, on top of the section solves
            themselves. Compares mode *shape* (transverse E-field overlap,
            via beef.mode_identity — see that module's docstring) rather than
            n_eff, on a shared diagnostic mesh built per interface (see
            `mode_correspondence_res`). Only *guided* modes are compared:
            radiation modes (n_eff below the cladding index) have no
            engine-independent shape to match, and every interface basis in
            this repo carries at least one — see
            `_check_interface_correspondence()`. Silently skipped (with an info log) at
            any interface where either adjoining solver doesn't implement
            `section_mode_fields()` (FDTDSolver-style) or `section_modes()`
            (EMESolver-style), or exposes no domain size
            (`sim_width`/`sim_height` or `oxide_width`/`oxide_height`) — this
            is a best-effort guard, not a hard requirement on custom solver
            types. Also skipped (with a WARNING log, regardless of
            `mode_correspondence_action`) if the field-sampling query itself
            fails with a geometry `ValueError` — this is common in practice,
            not an edge case: `FDTDSolver.section_mode_fields()` always pads
            its own query window by `dpml` on both sides, so any interior
            interface whose straight run-out is thinner than that (verified:
            every `directional_coupler`/`mmi_*` hybrid example's
            `body_stub`/`BODY_STUB` is 0.25 µm against `dpml=0.5`) makes the
            check unable to run there at all; a `CompoundGeometry`-composed
            device can additionally trip its own known stub
            double-application defect the same way (verified: the modal
            multiplexer's real chain hits this). Neither is a correspondence
            finding — always treat the WARNING log as "could not check here,"
            distinct from "checked and found a mismatch." Pass
            `mode_correspondence_pad` (below) to unblock the `body_stub` <
            `dpml` case specifically. Confirmed the
            actual comparison passes cleanly on a real meep/meow FDTD<->EME
            interface where it CAN run (a uniform `WaveguideRun` section).
            Found two real bugs this way on the modal multiplexer
            when run by hand via
            examples/verification/python/audit_interface_modes.py; this
            wires the same check into HybridSolver itself.
        mode_correspondence_action: "raise" (default) aborts solve() with a
            RuntimeError naming the offending interface; "warn" only logs.
        mode_correspondence_res: resolution (pixels/µm) of the shared
            diagnostic mesh both sides' modes are compared on. Default None
            derives it as the coarser of the two adjoining solvers' own
            `res`, so the check never demands a finer mesh than the device is
            actually simulated at. Raise it if a check reports a mismatch you
            suspect is under-resolution rather than a real basis
            disagreement — an EME side *solves* its modes on this mesh, so
            too coarse a value makes one side's modes physically wrong rather
            than merely coarsely sampled (see
            `_interface_diagnostic_res()` for the measured failure).
        mode_correspondence_min_overlap: minimum per-mode transverse-E-field
            overlap (in [0, 1]) required on the diagonal of the best
            correspondence found; below this, or a non-identity
            correspondence, is treated as a failure.
        mode_correspondence_pad: straight-material clearance (µm) requested
            from each adjoining solver's mode-field query, overriding that
            solver's own default (e.g. `FDTDSolver.dpml`). None (default)
            asks nothing special — each solver pads its query however it
            always has, so an interior interface whose straight run-out is
            thinner than that padding still raises the geometry `ValueError`
            documented above and gets skipped-with-a-WARNING as before.
            Set this to fix that specifically: `FDTDSolver.section_mode_fields()`
            only needs enough clearance to keep `geometry.section_prisms()`
            inside uniform material at the query window (`2 * _CORR_HALF_SPAN`
            = 0.1 µm wide) — it does not need a real PML footprint, since
            `get_eigenmode()` never time-steps (see
            `FDTDSolver._build_section_mode_sim()`'s docstring) — so a value
            well under the device's actual `body_stub`/similar interior
            clearance (e.g. 0.1 for the `body_stub=0.25` the coupler and both
            MMI hybrid examples use) fits where `dpml` alone would not.
            Forwarded only to solvers whose `section_mode_fields()` accepts a
            `pad` parameter (duck-typed like `neff_override`); a solver that
            doesn't (e.g. `EMESolver.section_modes()`, which needs no such
            padding at all — its stubs default to 0.0) is called exactly as
            if this were unset.
    """

    @property
    def calibrate_body_neff(self) -> bool:
        """Deprecated alias for calibration_target='fdtd' (True) / 'none' (False).

        Reading it is silent (True exactly when ``calibration_target == "fdtd"``);
        setting it warns. Setting True selects "fdtd"; setting False turns "fdtd"
        back into "none" (and leaves "mode_solver" alone)."""
        return self._fdtd_calibrated()

    @calibrate_body_neff.setter
    def calibrate_body_neff(self, value: bool) -> None:
        warnings.warn(_CALIBRATE_BODY_NEFF_DEPRECATION, DeprecationWarning, stacklevel=2)
        if value:
            self.calibration_target = "fdtd"
            self.stub_correction = False
        elif self.calibration_target == "fdtd":
            self.calibration_target = "none"

    def _fdtd_calibrated(self) -> bool:
        """Internal, warning-free form of the deprecated `calibrate_body_neff` getter."""
        return self.calibration_target == "fdtd"

    def _engine_mode_solver(self) -> Optional[str]:
        """The mode solver matching the chain's FDTD engine -- "meep" (MEEP FDTD), "lumerical"
        (Lumerical FDTD), "tidy3d" (Tidy3D or FDTDX) -- or None when the chain has no FDTD
        section. A chain mixing engines raises: no single mode solver matches it. The one
        resolver behind both EMESolver(mode_solver="auto") and reference_mode_solver="auto",
        so body and reference are always the same solver family."""
        engines = sorted({e for e in map(_engine_of, self.solvers) if e is not None})
        if len(engines) > 1:
            raise ValueError(
                f"HybridSolver: the chain mixes FDTD engines (mode solvers {engines}), so no "
                "single mode solver matches it; pass an explicit mode_solver to every EME "
                "section with mode_solver='auto' (and an explicit reference_mode_solver "
                "under calibration_target='mode_solver')")
        return engines[0] if engines else None

    def _resolve_auto_mode_solvers(self) -> None:
        """Resolve every "auto" mode solver in the chain through `_engine_mode_solver`.

        EME sections with mode_solver="auto" take the mode solver matching the FDTD engine:
        MEEP -> "meep" (averaged MPB by default; the unaveraged get_eigenmode path when the
        section has eps_averaging=False, which is exactly the old behaviour), Lumerical ->
        "lumerical" (FDE), Tidy3D/FDTDX -> "tidy3d"; with no FDTD section they stay "tidy3d".
        reference_mode_solver="auto" resolves the same way (see the class docstring)."""
        needs_eme = any(getattr(s, "_mode_solver_auto", False) for s in self.solvers)
        needs_ref = (self.calibration_target == "mode_solver"
                     and self.reference_mode_solver == "auto")
        if not (needs_eme or needs_ref):
            return
        family = self._engine_mode_solver()
        if needs_eme and family is not None:
            for s in self.solvers:
                claim = getattr(s, "_claim_auto_mode_solver", None)
                if claim is not None and claim(family):
                    logger.info("HybridSolver: EME section mode_solver 'auto' -> %r (%s FDTD "
                                "neighbours)", family, family)
        if needs_ref:
            ref = family or "tidy3d"
            if ref == "meep":
                off = [k for k, s in enumerate(self.solvers)
                       if getattr(s, "mode_solver", None) == "meep"
                       and getattr(s, "eps_averaging", True) is False]
                if off:
                    raise ValueError(
                        f"reference_mode_solver='auto' resolves to MPB (MEEP FDTD chain), but "
                        f"EME section(s) {off} have eps_averaging=False: unaveraged MPB is not "
                        "a converged reference (#39). Turn eps_averaging on, or pass "
                        "reference_mode_solver='tidy3d' / 'lumerical' / 'meep' (averaged)")
            self.reference_mode_solver = ref
            logger.info("HybridSolver: reference_mode_solver 'auto' -> %r", ref)

    def __init__(
        self,
        solvers: List[Any],
        boundaries: List[float],
        interface_modes: List[int],
        mirror_pairs: Optional[Dict[int, int]] = None,
        mirror_axis: Optional[float] = None,
        mirror_check_samples: int = 25,
        mirror_check_tol: float = 1e-3,
        material_consistency_action: Literal["warn", "raise", "ignore"] = "warn",
        calibrate_body_neff: Optional[bool] = None,
        cell_neff_fn: Optional[Callable] = None,
        calibration_target: Optional[str] = None,
        reference_mode_solver: str = "auto",
        reference_resolution: float = 160.0,
        stub_correction: Optional[bool] = None,
        calibrate_lengths: Optional[List[float]] = None,
        calibrate_kwargs: Optional[Dict[str, Any]] = None,
        calibration_anchors: Optional[int] = None,
        check_mode_correspondence: bool = False,
        mode_correspondence_action: Literal["raise", "warn"] = "raise",
        mode_correspondence_min_overlap: float = 0.9,
        mode_correspondence_res: Optional[float] = None,
        mode_correspondence_pad: Optional[float] = None,
        align_interface_gauge: bool = True,
    ):
        if len(solvers) < 2:
            raise ValueError("HybridSolver needs at least 2 solvers.")
        if calibration_anchors is not None and int(calibration_anchors) < 2:
            raise ValueError(f"calibration_anchors must be >= 2, got {calibration_anchors}.")
        # Sparse FDTD beta calibration: run the phase-fit calibration at this many
        # evenly spaced anchor wavelengths (ends included) and interpolate beta to the
        # full grid with a per-mode polynomial (degree min(2, anchors-1)). None: every
        # wavelength (the historical behaviour). Measured on the 2x2 MMI (51 wavelengths,
        # 14 modes): |dbeta| <= 3e-4 rad/um on every guided mode with 3-5 anchors.
        self.calibration_anchors = None if calibration_anchors is None else int(calibration_anchors)
        if len(boundaries) != len(solvers) + 1:
            raise ValueError(
                f"boundaries must have len(solvers)+1 = {len(solvers) + 1} "
                f"entries, got {len(boundaries)}."
            )
        if len(interface_modes) != len(solvers) - 1:
            raise ValueError(
                f"interface_modes must have len(solvers)-1 = {len(solvers) - 1} "
                f"entries, got {len(interface_modes)}."
            )
        self.material_consistency_action = material_consistency_action
        self.solvers = solvers
        self.boundaries = boundaries
        self.interface_modes = interface_modes
        self.cell_neff_fn = cell_neff_fn
        # Two views of the same declaration, deliberately:
        #   mirror_specs — the full MirrorSpec, used by everything in here
        #                  that needs partner_kwargs/mode_signs.
        #   mirror_pairs — the plain {section: partner} int map this attribute
        #                  has always been. plot/geometry.py reads it
        #                  (:569) and existing tests assert on it, and neither
        #                  cares about the cross-excitation extras, so the
        #                  historical shape is preserved rather than migrated.
        self.mirror_specs: Dict[int, MirrorSpec] = (
            {int(k): _mirror_spec(v) for k, v in mirror_pairs.items()}
            if mirror_pairs else {}
        )
        self.mirror_pairs = {k: spec.section for k, spec in self.mirror_specs.items()}
        # mode_signs="auto": {k: {"signs", "ratios", "wavelength"}} from the
        # last solve(), and the per-(section, wavelength, kwargs) memo behind
        # it (the parity is a property of the cross-section, so one mode
        # solve serves every excitation and length of a device).
        self.last_mode_signs: Dict[int, Dict[str, Any]] = {}
        self._auto_signs_memo: Dict[Any, Tuple[np.ndarray, np.ndarray]] = {}
        self.mirror_axis = (
            mirror_axis if mirror_axis is not None else (boundaries[0] + boundaries[-1]) / 2.0
        )
        self.mirror_check_samples = mirror_check_samples
        self.mirror_check_tol = mirror_check_tol
        if calibrate_body_neff is not None:
            warnings.warn(_CALIBRATE_BODY_NEFF_DEPRECATION, DeprecationWarning, stacklevel=2)
        if calibration_target is None:
            calibration_target = "fdtd" if calibrate_body_neff else "none"
        if calibration_target not in CALIBRATION_TARGETS:
            raise ValueError(f"calibration_target must be one of {CALIBRATION_TARGETS}, "
                             f"got {calibration_target!r}")
        if calibrate_body_neff and calibration_target != "fdtd":
            raise ValueError(
                f"calibrate_body_neff=True is the alias of calibration_target='fdtd'; it "
                f"conflicts with calibration_target={calibration_target!r}")
        if reference_mode_solver not in REFERENCE_MODE_SOLVERS:
            raise ValueError(f"reference_mode_solver must be one of {REFERENCE_MODE_SOLVERS}, "
                             f"got {reference_mode_solver!r}")
        if stub_correction is None:
            stub_correction = calibration_target == "mode_solver"
        if stub_correction and calibration_target != "mode_solver":
            raise ValueError("stub_correction needs calibration_target='mode_solver'")
        self.calibration_target = calibration_target
        self.reference_mode_solver = reference_mode_solver
        self.reference_resolution = float(reference_resolution)
        self.stub_correction = bool(stub_correction)
        self._reference_memo: Dict[Any, Dict[str, np.ndarray]] = {}
        self._reference_order_memo: Dict[Any, Tuple[Optional[List[int]], Optional[np.ndarray]]] = {}
        # {section index: {"mode_solver", "res"}} for tapered bodies under "mode_solver":
        # set on that section's EMESolver only while it is solved (_mode_reference_for).
        self._tapered_reference: Dict[int, Dict[str, Any]] = {}
        self._resolve_auto_mode_solvers()
        # {section index: BetaCalibration} from the most recent solve, so a
        # caller can PLOT what the calibration measured. Without this a
        # HybridSolver-driven example (mmi_1x2_hybrid.py, mmi_1x4_hybrid.py)
        # gets a calibrated body and no way to see the fit behind it, while the
        # examples that call section_mode_beta_details() themselves
        # (mmi_2x2_hybrid.py, both couplers) get the full diagnostic set. The
        # residual guard reduces a whole calibration to one number per cell and
        # only raises past 0.1 rad, so a marginal fit passes silently and is
        # invisible in the beta these examples propagate on -- the plots are
        # where it shows. Empty until solve()/solve_sweep() runs; replaced, not
        # appended to, on each solve.
        self.last_calibrations: dict = {}
        # [K] per-section transfer matrices from the most recent solve — see
        # the note where _solve_sections() sets it. Empty until a solve runs.
        self.last_section_matrices: List[np.ndarray] = []
        # Per-stage wall time / memory records (beef/timing.py) of the most
        # recent solve()/solve_length_sweep(); also on solve()'s SMatrix as
        # result.timings. Replaced on each solve.
        self.last_timings: List[dict] = []
        self.calibrate_lengths = (
            None if calibrate_lengths is None else [float(L) for L in calibrate_lengths]
        )
        self.calibrate_kwargs = dict(calibrate_kwargs) if calibrate_kwargs else {}
        if mode_correspondence_action not in ("raise", "warn"):
            raise ValueError(
                f"mode_correspondence_action must be 'raise' or 'warn', got "
                f"{mode_correspondence_action!r}."
            )
        self.check_mode_correspondence = bool(check_mode_correspondence)
        self.mode_correspondence_action = mode_correspondence_action
        self.mode_correspondence_min_overlap = float(mode_correspondence_min_overlap)
        self.mode_correspondence_res = (
            None if mode_correspondence_res is None else float(mode_correspondence_res)
        )
        self.mode_correspondence_pad = (
            None if mode_correspondence_pad is None else float(mode_correspondence_pad)
        )
        # Re-express a multi-cell EME section's T in its FDTD neighbours' port bases
        # (_align_interface_gauges). Exact no-op for diagonal (single-cell) sections,
        # which are skipped without any mode solve.
        self.align_interface_gauge = bool(align_interface_gauge)
        self.last_interface_gauges: Dict[Tuple[int, str], np.ndarray] = {}

        K = len(solvers)
        for k, j in self.mirror_pairs.items():
            if not (0 <= k < K) or not (0 <= j < K):
                raise ValueError(
                    f"mirror_pairs entries must be valid section indices in "
                    f"[0, {K - 1}], got {k}: {j}."
                )
            if k == j:
                raise ValueError(f"mirror_pairs[{k}]={j}: a section cannot mirror itself.")
            if j >= k:
                raise ValueError(
                    f"mirror_pairs[{k}]={j}: partner section index must be < {k} "
                    f"(the partner must be solved earlier in the cascade)."
                )
            if j in self.mirror_pairs:
                raise ValueError(
                    f"mirror_pairs[{k}]={j}: partner section {j} is itself a "
                    f"mirrored section (mirror_pairs[{j}]={self.mirror_pairs[j]}); "
                    f"chained/transitive mirroring is not supported — point to "
                    f"an independently-solved section."
                )

        n_in_list, n_out_list = self._mode_lists(1, 1)
        for k, j in self.mirror_pairs.items():
            if n_in_list[k] != n_out_list[j] or n_out_list[k] != n_in_list[j]:
                raise ValueError(
                    f"mirror_pairs[{k}]={j}: mode-count mismatch (section {k}: "
                    f"{n_in_list[k]}->{n_out_list[k]}, section {j}: "
                    f"{n_in_list[j]}->{n_out_list[j]}); transpose reuse requires "
                    f"n_in[{k}]==n_out[{j}] and n_out[{k}]==n_in[{j}]."
                )

        # mode_signs indexes the partner's OUTPUT mode axis, which is the axis
        # the transpose turns into section k's INPUT axis. Sized wrong, it
        # would broadcast silently (a length-1 vector) or blow up deep inside
        # _solve_sections with a shape error naming neither section -- so pin
        # it here, where the message can name the declaration.
        for k, spec in self.mirror_specs.items():
            signs = spec.signs_array
            if signs is None:
                continue
            if signs.shape[0] != n_out_list[spec.section]:
                raise ValueError(
                    f"mirror_pairs[{k}]=MirrorSpec(section={spec.section}, "
                    f"mode_signs=...): mode_signs has {signs.shape[0]} entries "
                    f"but section {spec.section} produces "
                    f"{n_out_list[spec.section]} output modes. The parity "
                    f"vector must carry one entry per mode of the interface "
                    f"the reused matrix feeds."
                )

    def _mode_lists(self, in_modes: int, out_modes: int) -> Tuple[List[int], List[int]]:
        n_in_list = [in_modes] + list(self.interface_modes)
        n_out_list = list(self.interface_modes) + [out_modes]
        return n_in_list, n_out_list

    def _stubs(self, k: int) -> Tuple[float, float]:
        solver = self.solvers[k]
        K = len(self.solvers)
        stub_left = solver.waveguide_length if (k == 0 and hasattr(solver, "waveguide_length")) else 0.0
        stub_right = solver.waveguide_length if (k == K - 1 and hasattr(solver, "waveguide_length")) else 0.0
        return stub_left, stub_right

    def _auto_mode_signs(self, geometry, wavelengths, k: int, spec: "MirrorSpec",
                         kwargs_j: dict, n_modes: int) -> np.ndarray:
        """Resolve MirrorSpec(mode_signs="auto") for mirrored section k: the
        mirror parity of the partner section's OUTPUT interface modes, from
        the partner solver's own eigenmode fields at that interface (see
        `interface_mode_parities()`). One mode solve per (section, band
        centre, kwargs), memoized; no time-stepping."""
        j = spec.section
        solver = self.solvers[j]
        a = float(spec.transverse_axis)
        wls = np.atleast_1d(np.asarray(wavelengths, dtype=float))
        wl = float(wls[np.argmin(np.abs(wls - wls.mean()))])
        kw = self._geometry_only_kwargs(solver, kwargs_j)
        memo_key = (j, n_modes, wl, a, tuple(sorted((str(key), repr(val)) for key, val in kw.items())))
        if memo_key not in self._auto_signs_memo:
            try:
                signs, ratios = interface_mode_parities(
                    solver, geometry, wl, self.boundaries[j + 1], n_modes,
                    transverse_axis=a, min_ratio=spec.parity_min_ratio,
                    res=self._interface_diagnostic_res(solver, solver),
                    pad=self.mode_correspondence_pad, **kw)
            except ValueError as exc:
                raise ValueError(
                    f"mirror_pairs[{k}]=MirrorSpec(section={j}, mode_signs='auto'): {exc}"
                ) from exc
            self._auto_signs_memo[memo_key] = (signs, ratios)
            logger.info("Section %d: mode_signs='auto' from section %d's interface modes "
                        "at %.4g µm: %s (min |r| %.4f)", k + 1, j + 1, wl,
                        signs.tolist(), float(np.min(np.abs(ratios))))
        signs, ratios = self._auto_signs_memo[memo_key]
        self.last_mode_signs[k] = dict(signs=signs.copy(), ratios=ratios.copy(), wavelength=wl)
        return signs

    def _validate_two_arm_symmetry(self, geometry, j: int, kwargs_j: dict,
                                   spec: "MirrorSpec", k: int) -> None:
        """Check that the partner's two excitations really are transverse
        mirror images — the precondition for reusing one arm's matrix as the
        other's, with or without a parity vector.

        This is the check that makes MirrorSpec.partner_kwargs safe. Without
        it, `partner_kwargs` would be a way to silently pair any two
        unrelated branches: the x-mirror check below compares section k
        against section j UNDER partner_kwargs, so it never looks at the
        kwargs section j was actually solved with, and a nonsense
        reinterpretation would sail through.

        The relation checked is: at every sampled x in section j's span, the
        two kwargs select branches of the same width, positioned
        symmetrically about `spec.transverse_axis`.
        """
        x0_j, x1_j = self.boundaries[j], self.boundaries[j + 1]
        a = spec.transverse_axis
        for x in np.linspace(x0_j, x1_j, self.mirror_check_samples):
            w_solved = geometry.width_at(x, **kwargs_j)
            w_reused = geometry.width_at(x, **spec.partner_kwargs)
            if abs(w_solved - w_reused) > self.mirror_check_tol:
                raise ValueError(
                    f"mirror_pairs[{k}]=MirrorSpec(section={j}, "
                    f"partner_kwargs={spec.partner_kwargs}): the two "
                    f"excitations of section {j} are not transverse mirror "
                    f"images — width_at at x={x:.4g} is {w_solved:.6g} µm "
                    f"under the solved kwargs {kwargs_j} but "
                    f"{w_reused:.6g} µm under partner_kwargs "
                    f"(tol={self.mirror_check_tol:.2g}). Reusing one arm's "
                    f"matrix for the other is only valid between "
                    f"geometrically identical arms."
                )
            c_solved = geometry.center_at(x, **kwargs_j)
            c_reused = geometry.center_at(x, **spec.partner_kwargs)
            if abs((c_solved - a) + (c_reused - a)) > self.mirror_check_tol:
                raise ValueError(
                    f"mirror_pairs[{k}]=MirrorSpec(section={j}, "
                    f"partner_kwargs={spec.partner_kwargs}, "
                    f"transverse_axis={a:.6g}): the two excitations of "
                    f"section {j} are not reflections of each other about "
                    f"y={a:.6g} — center_at at x={x:.4g} is {c_solved:.6g} µm "
                    f"under the solved kwargs {kwargs_j} and {c_reused:.6g} µm "
                    f"under partner_kwargs, which should sum to "
                    f"2*{a:.6g}={2*a:.6g} but sum to {c_solved + c_reused:.6g} "
                    f"(tol={self.mirror_check_tol:.2g})."
                )

    def _validate_mirror_pair(self, geometry, k: int, j: int, kwargs_k: dict, kwargs_j: dict,
                              spec: Optional["MirrorSpec"] = None) -> None:
        """Guard against a wrong/stale mirror_pairs entry before trusting it.

        A wrong pairing silently produces wrong physics (transpose of a
        section that isn't actually a mirror of its partner), so this checks
        the two sections' geometry actually IS mirror-symmetric for the
        kwargs in play this solve() call, not just that the pairing was
        declared.

        When `spec` carries `partner_kwargs`, the x-mirror comparison below
        runs against THOSE kwargs rather than the partner's own — that is the
        whole point of a cross-excitation pair, where section k measures a
        branch the partner's own excitation never touched. Two checks then
        replace one: the x-mirror against partner_kwargs here, plus
        _validate_two_arm_symmetry() above, which is what stops
        partner_kwargs from being an unchecked escape hatch.
        """
        if spec is not None and spec.partner_kwargs is not None:
            self._validate_two_arm_symmetry(geometry, j, kwargs_j, spec, k)
            kwargs_j = spec.partner_kwargs

        x0_k, x1_k = self.boundaries[k], self.boundaries[k + 1]
        x0_j, x1_j = self.boundaries[j], self.boundaries[j + 1]
        struct_tol = 1e-6

        if abs((x1_k - x0_k) - (x1_j - x0_j)) > struct_tol:
            raise ValueError(
                f"mirror_pairs[{k}]={j}: section spans differ in length "
                f"({x1_k - x0_k:.6g} vs {x1_j - x0_j:.6g} µm)."
            )

        m = self.mirror_axis
        if abs((2 * m - x1_k) - x0_j) > struct_tol or abs((2 * m - x0_k) - x1_j) > struct_tol:
            raise ValueError(
                f"mirror_pairs[{k}]={j}: sections are not positioned as mirror "
                f"images about mirror_axis={m:.6g} (section {k}="
                f"[{x0_k:.6g},{x1_k:.6g}], section {j}=[{x0_j:.6g},{x1_j:.6g}])."
            )

        stub_left_k, stub_right_k = self._stubs(k)
        stub_left_j, stub_right_j = self._stubs(j)
        if (abs(stub_left_k - stub_right_j) > struct_tol
                or abs(stub_right_k - stub_left_j) > struct_tol):
            raise ValueError(
                f"mirror_pairs[{k}]={j}: stub lengths inconsistent under "
                f"mirroring (section {k} L/R={stub_left_k:.4g}/{stub_right_k:.4g}, "
                f"section {j} L/R={stub_left_j:.4g}/{stub_right_j:.4g}); "
                f"solvers[{k}].waveguide_length must equal solvers[{j}].waveguide_length."
            )

        for x_k in np.linspace(x0_k, x1_k, self.mirror_check_samples):
            x_j = 2 * m - x_k
            w_k = geometry.width_at(x_k, **kwargs_k)
            w_j = geometry.width_at(x_j, **kwargs_j)
            if abs(w_k - w_j) > self.mirror_check_tol:
                raise ValueError(
                    f"mirror_pairs[{k}]={j}: width_at mismatch at x={x_k:.4g} "
                    f"(section {k}, kwargs={kwargs_k}) vs mirrored x={x_j:.4g} "
                    f"(section {j}, kwargs={kwargs_j}): {w_k:.6g} vs {w_j:.6g} µm "
                    f"(tol={self.mirror_check_tol:.2g}). Check input_idx/output_idx "
                    f"and any asymmetric geometry_kwargs for this pair."
                )
            c_k = geometry.center_at(x_k, **kwargs_k)
            c_j = geometry.center_at(x_j, **kwargs_j)
            if abs(c_k - c_j) > self.mirror_check_tol:
                raise ValueError(
                    f"mirror_pairs[{k}]={j}: center_at mismatch at x={x_k:.4g} vs "
                    f"mirrored x={x_j:.4g}: {c_k:.6g} vs {c_j:.6g} µm "
                    f"(tol={self.mirror_check_tol:.2g})."
                )

    @staticmethod
    def _cladding_index(solver_a, solver_b, wl: float) -> Optional[float]:
        """Cladding refractive index at `wl`, for separating guided modes
        from radiation modes. Read off either adjoining solver's own
        `material_stack` (both FDTDSolver and EMESolver carry one);
        `MaterialStack.sio2_index()` is the meep-independent accessor for
        exactly this. None if neither solver exposes one, in which case the
        guided-mode filter is skipped rather than guessed at."""
        for solver in (solver_a, solver_b):
            stack = getattr(solver, "material_stack", None)
            index_fn = getattr(stack, "sio2_index", None)
            if callable(index_fn):
                return float(index_fn(wl))
        return None

    @staticmethod
    def _interface_domain_size(solver) -> Optional[Tuple[float, float]]:
        """(width, height) of a solver's own simulation domain (µm), duck-typed
        across solver types — FDTDSolver's sim_width/sim_height, EMESolver's
        oxide_width/oxide_height. None if neither pair is present."""
        width = getattr(solver, "sim_width", None)
        height = getattr(solver, "sim_height", None)
        if width is None or height is None:
            width = getattr(solver, "oxide_width", None)
            height = getattr(solver, "oxide_height", None)
        if width is None or height is None:
            return None
        return float(width), float(height)

    def _interface_diagnostic_res(self, solver_a, solver_b) -> float:
        """Diagnostic-mesh resolution (pixels/µm) for a correspondence check
        between these two solvers.

        **This must be a resolution, not a fixed pixel count** — that was a
        real bug: a fixed 24-pixel-wide grid works out to only ~4.8 px/µm on
        a 5 µm-wide domain, leaving SOI_160's 0.16 µm core *0.77 cells* tall.
        An `EMESolver` side then SOLVES its modes on the mesh it is handed
        (`section_modes(mesh=...)`), so under-resolving it does not merely
        sample the comparison coarsely, it makes one side's modes physically
        wrong — measured directly on the modal multiplexer: worst diagonal
        overlap 0.0004 and modes 7-15 scrambled, versus 0.973-0.998 and clean
        ordering for the same interface at 40 px/µm. Note this is exactly why
        `FDTDSolver._iter_distinct_bands()`'s much coarser fixed grid IS
        sound: it compares meep against *itself*, where two identical
        eigenvectors overlap to 1.0 on any grid however coarse. A
        cross-engine comparison has no such immunity.

        Default: the coarser of the two solvers' own `res` (each already
        chosen to resolve that engine's physics for this material stack), so
        the check never asks for a finer mesh than the device itself is
        simulated at. `mode_correspondence_res` overrides.
        """
        if self.mode_correspondence_res is not None:
            return float(self.mode_correspondence_res)
        res_values = [float(r) for r in (getattr(solver_a, "res", None),
                                        getattr(solver_b, "res", None)) if r]
        return min(res_values) if res_values else _CORR_DEFAULT_RES

    @staticmethod
    def _interface_diagnostic_mesh(width: float, height: float, res: float):
        """An mw.Mesh2D spanning ~(width, height) at `res` pixels/µm.

        Pixels are exactly square (dz == dx == 1/res): meow's
        compute_modes_meep() (used whenever a chain's EME side runs
        mode_solver="meep", matching the FDTD side's own eigensolve engine)
        requires equal x/y spacing and raises otherwise — confirmed directly
        against the directional coupler's real body_solver. Each span is
        rounded to a whole number of pixels rather than dividing the span
        into a fixed point count, which is what guarantees that equality for
        an arbitrary width/height aspect ratio.
        """
        import meow as mw

        dx = 1.0 / float(res)
        ny = max(2, round(width / dx))
        nz = max(2, round(height / dx))
        w_used, h_used = ny * dx, nz * dx
        return mw.Mesh2D(
            x=np.linspace(-w_used / 2, w_used / 2, ny + 1),
            y=np.linspace(-h_used / 2, h_used / 2, nz + 1),
        )

    @staticmethod
    def _geometry_only_kwargs(solver, kwargs: dict) -> dict:
        """Drop any key in `kwargs` that binds to one of solver.solve_section()'s
        own named parameters (monitor_center, neff_override, save_dir, ...) —
        those are solve_section()-specific tuning, not geometry hooks, and
        may not exist on section_mode_fields()/section_modes()'s signatures."""
        solve_section_params = set(inspect.signature(solver.solve_section).parameters)
        return {key: val for key, val in kwargs.items() if key not in solve_section_params}

    def _interface_fields(
        self, solver, geometry, wavelength: float, x0: float, x1: float,
        n_modes: int, mesh, geometry_kwargs: dict,
    ) -> Tuple[Optional[Dict[str, np.ndarray]], Optional[np.ndarray]]:
        """(FieldSet, neff) for `solver`'s first n_modes modes at [x0, x1],
        sampled on `mesh`'s cell centers -- dispatching on whichever
        field-sampling hook `solver` implements. (None, None) if it
        implements neither (see check_mode_correspondence's docstring)."""
        if hasattr(solver, "section_mode_fields"):
            y_grid, z_grid = mesh_cell_centers(mesh)
            if self.mode_correspondence_pad is not None and _supports_pad(solver.section_mode_fields):
                geometry_kwargs = dict(geometry_kwargs, pad=self.mode_correspondence_pad)
            result = solver.section_mode_fields(
                geometry, wavelength, x0, x1, n_modes, y_grid, z_grid, **geometry_kwargs)
            fields = {name: result[name] for name in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz")}
            return fields, np.asarray(result["neff"], dtype=float)
        if hasattr(solver, "section_modes"):
            modes, _ = solver.section_modes(
                geometry, wavelength, x0, x1, n_modes, mesh=mesh, **geometry_kwargs)
            neff = np.array([float(np.real(m.neff)) for m in modes])
            return stack_meow_mode_fields(modes), neff
        return None, None

    def _check_interface_correspondence(
        self, geometry, k: int, kwargs_k: dict, kwargs_k1: dict, wl_center: float,
    ) -> None:
        """Verify solvers[k]'s n_out basis and solvers[k+1]'s n_in basis at
        their shared interface (boundaries[k+1]) name the same physical
        modes, in the same order -- the assumption solve()'s matrix-chain
        contraction otherwise makes with no runtime check. See
        check_mode_correspondence's docstring in __init__.
        """
        solver_a, solver_b = self.solvers[k], self.solvers[k + 1]
        n_modes = self.interface_modes[k]
        x_iface = self.boundaries[k + 1]

        has_hook = lambda s: hasattr(s, "section_mode_fields") or hasattr(s, "section_modes")
        if not (has_hook(solver_a) and has_hook(solver_b)):
            logger.info(
                "check_mode_correspondence: solvers[%d] (%s) / solvers[%d] (%s) "
                "-- at least one has no field-sampling hook, skipping the "
                "interface-%d correspondence check.",
                k, type(solver_a).__name__, k + 1, type(solver_b).__name__, k,
            )
            return

        domain_a = self._interface_domain_size(solver_a)
        domain_b = self._interface_domain_size(solver_b)
        if domain_a is None and domain_b is None:
            logger.info(
                "check_mode_correspondence: neither solvers[%d] nor solvers[%d] "
                "exposes a domain size (sim_width/sim_height or oxide_width/"
                "oxide_height) -- skipping the interface-%d correspondence check.",
                k, k + 1, k,
            )
            return
        if domain_a is not None and domain_b is not None:
            width, height = max(domain_a[0], domain_b[0]), max(domain_a[1], domain_b[1])
        else:
            width, height = domain_a if domain_a is not None else domain_b

        res = self._interface_diagnostic_res(solver_a, solver_b)
        mesh = self._interface_diagnostic_mesh(width, height, res)
        x0, x1 = x_iface - _CORR_HALF_SPAN, x_iface + _CORR_HALF_SPAN

        try:
            fields_a, neff_a = self._interface_fields(
                solver_a, geometry, wl_center, x0, x1, n_modes, mesh,
                self._geometry_only_kwargs(solver_a, kwargs_k))
            fields_b, neff_b = self._interface_fields(
                solver_b, geometry, wl_center, x0, x1, n_modes, mesh,
                self._geometry_only_kwargs(solver_b, kwargs_k1))
        except ValueError as exc:
            # A field-sampling solver pads its own query window (e.g.
            # FDTDSolver adds +/-dpml on both sides automatically) -- on a
            # section whose interior interface has less straight run-out
            # than that padding needs (a real device/config combination,
            # confirmed against the directional coupler's BODY_STUB=0.25 <
            # dpml=0.5), the geometry itself raises rather than silently
            # measuring the wrong cross-section. That is a limitation of
            # THIS check at this interface, not a correspondence finding --
            # always skip-with-a-warning here regardless of
            # mode_correspondence_action.
            logger.warning(
                "check_mode_correspondence: could not sample fields at "
                "interface %d (x=%.4g µm) -- the query window likely reaches "
                "past this interface's straight run-out into a bend/taper. "
                "Skipping this interface's check. Underlying error: %s",
                k, x_iface, exc,
            )
            return

        # Restrict to GUIDED modes before comparing. A mode below the
        # cladding index is a radiation mode: it is not a discrete physical
        # mode at all, its shape is set by the simulation box and each
        # engine's own discretization, so two engines' radiation modes are
        # essentially unrelated and overlap ~0 no matter how well the real
        # basis corresponds. Skipping this filter makes the check
        # false-alarm on every device in the repo: EVERY interface basis
        # here contains at least one unguided mode. Measured on the modal
        # multiplexer: without the filter, worst diagonal overlap 0.0000,
        # driven entirely by bands 13-15 (n_eff 1.434/1.413/1.388 against a
        # 1.4468 cladding index); the 13 guided bands are unaffected.
        # (Those unguided modes ARE still contracted by solve() -- that is
        # its own problem, the one Finding 1 raises, and not something a
        # correspondence check can answer.)
        n_clad = self._cladding_index(solver_a, solver_b, wl_center)
        if n_clad is not None and neff_a is not None and neff_b is not None:
            guided_a, guided_b = neff_a > n_clad, neff_b > n_clad
            n_drop = int((~guided_a).sum() + (~guided_b).sum())
            if n_drop:
                logger.info(
                    "check_mode_correspondence: interface %d — excluding %d "
                    "unguided mode(s) (n_eff below the %.4f cladding index) "
                    "from the comparison: %d/%d guided on the solvers[%d] "
                    "side, %d/%d on the solvers[%d] side. Radiation modes "
                    "have no engine-independent shape to match.",
                    k, n_drop, n_clad, int(guided_a.sum()), len(neff_a), k,
                    int(guided_b.sum()), len(neff_b), k + 1,
                )
            fields_a = {key: val[guided_a] for key, val in fields_a.items()}
            fields_b = {key: val[guided_b] for key, val in fields_b.items()}
            n_modes = int(min(guided_a.sum(), guided_b.sum()))
            if n_modes == 0:
                logger.warning(
                    "check_mode_correspondence: interface %d has no guided "
                    "modes on at least one side — skipping.", k,
                )
                return

        na, nb = fields_a["Ey"].shape[0], fields_b["Ey"].shape[0]
        if min(na, nb) < n_modes:
            message = (
                f"HybridSolver: mode-correspondence check at interface {k} "
                f"(x={x_iface:.4g} µm) needed {n_modes} comparable modes but "
                f"solvers[{k}]={type(solver_a).__name__} supplied {na} and "
                f"solvers[{k + 1}]={type(solver_b).__name__} supplied {nb}."
            )
            if self.mode_correspondence_action == "raise":
                raise RuntimeError(message)
            logger.warning(message)
            return

        dy = float(mesh.x[1] - mesh.x[0])
        dz = float(mesh.y[1] - mesh.y[0])
        eta = field_overlap_matrix(fields_a, fields_b, dy=dy, dz=dz)

        # Same-engine controls first. Each side against itself MUST be the
        # identity -- these are eigenmodes of one operator on one grid. If
        # either fails, the fault is in the MEASUREMENT (comparison grid too
        # coarse for the solve, bad axis remap, a duplicate eigenvector,
        # non-orthogonal radiation modes left in) and any cross-engine number
        # from the same data is meaningless. Reported and bailed on rather
        # than allowed to masquerade as a device finding -- 2026-07-30
        # produced two such false alarms, and this control is what localized
        # both. Free: reuses the modes already solved.
        for side, fields, solver in ((k, fields_a, solver_a), (k + 1, fields_b, solver_b)):
            control = self_overlap_diagnostics(fields, dy=dy, dz=dz)
            if not control["is_orthogonal"] and not control["has_duplicate"]:
                # Mild non-orthogonality WITHOUT a duplicate: real and benign
                # on a symmetric multimode cross-section, where near-degenerate
                # pairs mix. Measured at the modal multiplexer's interface 0 --
                # meep 0.1257, meow 0.1886 -- while the cross-engine comparison
                # matched at diagonal 1.0000 across every mode that had a
                # partner. Report it; do NOT disqualify the basis, or the check
                # switches itself off on exactly the devices it exists for.
                logger.info(
                    "check_mode_correspondence: solvers[%d] (%s) at interface %d "
                    "has mildly non-orthogonal modes (max self-off-diagonal "
                    "%.4f) -- expected where near-degenerate pairs mix, not a "
                    "duplicate. Proceeding with the comparison.",
                    side, type(solver).__name__, k, control["max_off_diagonal"],
                )
            if control["has_duplicate"] or not control["diagonal_is_unit"]:
                logger.warning(
                    "check_mode_correspondence: SELF-OVERLAP CONTROL FAILED for "
                    "solvers[%d] (%s) at interface %d -- its own modes are not "
                    "mutually orthogonal (worst self-diagonal %.4f, max "
                    "off-diagonal %.4f). This is a measurement fault, not a "
                    "device finding: suspect the comparison mesh resolution "
                    "(mode_correspondence_res=%s), a duplicate eigenmode, or "
                    "unfiltered radiation modes. Skipping the cross-engine "
                    "comparison at this interface, whose result would be "
                    "meaningless.",
                    side, type(solver).__name__, k, control["worst_diagonal"],
                    control["max_off_diagonal"], self.mode_correspondence_res,
                )
                return

        # Full-matrix diagnostics, not just the matched diagonal: row
        # completeness is what separates "a mode is MISSING from the other
        # basis" (truncation -- eta has no partner for it at all) from "the
        # modes are all present but mis-ordered". The diagonal alone cannot
        # draw that distinction, and the two have completely different fixes.
        # See beef.mode_identity.overlap_diagnostics().
        diag = overlap_diagnostics(eta)
        identity = list(range(n_modes))
        checked = diag["correspondence"][:n_modes]
        rows = slice(0, n_modes)
        worst_diag = float(np.nanmin(diag["diagonal"][rows])) if n_modes else 1.0
        worst_complete = float(np.nanmin(diag["row_completeness"][rows])) if n_modes else 1.0
        min_ok = self.mode_correspondence_min_overlap

        # H-only overlap, as an independent corroboration of the E-only
        # result above (fdtd_vs_EME_mode_validation.md item 4). Both fields
        # are already sampled -- section_mode_fields()/stack_meow_mode_fields()
        # always return all six components -- so this is free: no extra
        # eigensolve, just field_overlap_matrix() pointed at Hy/Hz instead of
        # Ey/Ez. Reported alongside the E-only verdict, not gated on: unlike
        # the same-engine self-overlap control above, a disagreement here is
        # not by itself proof of anything (see the module's open question on
        # per-engine E:H calibration), so it does not raise and does not
        # affect mode_correspondence_action -- only the E-only comparison
        # does that, as validated on real devices to date.
        eta_h = field_overlap_matrix(fields_a, fields_b, dy=dy, dz=dz, components=("Hy", "Hz"))
        diag_h = overlap_diagnostics(eta_h)
        checked_h = diag_h["correspondence"][:n_modes]
        worst_diag_h = float(np.nanmin(diag_h["diagonal"][rows])) if n_modes else 1.0
        worst_complete_h = float(np.nanmin(diag_h["row_completeness"][rows])) if n_modes else 1.0
        h_agrees = checked_h == checked
        logger.info(
            "check_mode_correspondence: interface %d — H-only corroboration: "
            "worst diagonal %.4f (E-only %.4f), worst row completeness %.4f "
            "(E-only %.4f), correspondence %s (%s the E-only assignment).",
            k, worst_diag_h, worst_diag, worst_complete_h, worst_complete,
            checked_h, "matches" if h_agrees else "DISAGREES WITH",
        )
        if not h_agrees:
            logger.warning(
                "check_mode_correspondence: interface %d — H-only overlap "
                "disagrees with the E-only assignment (H-only %s vs E-only "
                "%s). Not gated on (see fdtd_vs_EME_mode_validation.md item "
                "4), but worth investigating: either the E-only result above "
                "is not as clean as it looks, or this interface's H-field "
                "sampling has its own fault (comparison mesh resolution, axis "
                "remap, radiation-mode contamination).",
                k, checked_h, checked,
            )

        mis_ordered = checked != identity
        incomplete = worst_complete < min_ok
        low_overlap = worst_diag < min_ok

        if mis_ordered or incomplete or low_overlap:
            # Name the dominant symptom, because the remedies differ: an
            # incomplete row means one side's basis does not span the other's
            # (raise the mode count / align the band windows); a mis-ordering
            # with complete rows means every mode is present but indexed
            # differently (the contraction is mixing channels).
            if incomplete:
                worst_row = int(np.nanargmin(diag["row_completeness"][rows]))
                verdict = (
                    f"BASIS INCOMPLETE -- solvers[{k}]'s mode {worst_row} is only "
                    f"{worst_complete:.4f} representable in solvers[{k + 1}]'s basis "
                    f"(row completeness, 1.0 = fully spanned). One side carries a "
                    f"mode the other does not span at all, so this is a truncation / "
                    f"band-window mismatch rather than a re-ordering: the two sides "
                    f"are not describing the same set of modes."
                )
            elif mis_ordered:
                verdict = (
                    f"MIS-ORDERED -- every mode is present and well matched "
                    f"(worst row completeness {worst_complete:.4f}) but the pairing "
                    f"is not the identity, so solve()'s index-i-to-index-i "
                    f"contraction is mixing channels."
                )
            else:
                verdict = (
                    f"LOW OVERLAP -- ordering is the identity but the worst matched "
                    f"pair only reaches {worst_diag:.4f}; the bases correspond but "
                    f"the mode shapes disagree."
                )
            message = (
                f"HybridSolver: mode-correspondence check failed at interface {k} "
                f"(x={x_iface:.4g} µm, between solvers[{k}]={type(solver_a).__name__} "
                f"and solvers[{k + 1}]={type(solver_b).__name__}). {verdict} "
                f"correspondence={checked} (expected identity {identity}); "
                f"worst diagonal={worst_diag:.4f}, worst row completeness="
                f"{worst_complete:.4f} (min required={min_ok:.2f}). "
                f"Per-mode diagonal={np.round(diag['diagonal'][rows], 4).tolist()}, "
                f"row completeness={np.round(diag['row_completeness'][rows], 4).tolist()}, "
                f"margin={np.round(diag['margin'][rows], 4).tolist()}. "
                f"The per-mode SHAPE of this failure is the diagnostic -- high "
                f"modes degrading means under-resolution, one row collapsing means "
                f"a missing mode, all rows high on wrong columns means a pure "
                f"re-ordering."
            )
            if self.mode_correspondence_action == "raise":
                raise RuntimeError(message)
            logger.warning(message)

    def _effective_dispersive(self, solver) -> Optional[bool]:
        """What `solver` will actually do about dispersion, or None if it has
        no opinion (a custom solver type with no material stack).

        Encodes the deliberate asymmetry between the two engines: FDTD's
        `None` inherits the stack (default off), EME's `None` means dispersive,
        because EME has always been exact per wavelength and inheriting an
        off-by-default stack would silently downgrade it. See
        `EMESolver._extrusion_rules()`.
        """
        stack = getattr(solver, "material_stack", None)
        if stack is None:
            return None
        own = getattr(solver, "dispersive", None)
        if hasattr(solver, "section_modes"):        # EME-style
            return True if own is None else bool(own)
        # FDTD-style. Best-effort like the correspondence check: a custom or
        # stubbed stack that doesn't implement the flag has no opinion, and is
        # skipped rather than guessed at or crashed on.
        resolve = getattr(stack, "resolve_dispersive", None)
        if resolve is None:
            return None
        return resolve(own)

    def _effective_index(self, solver, band, wl: float, kind: str = "si"):
        """The index `solver` will ACTUALLY simulate `kind` with at `wl`.

        Deliberately **not** `material_stack.si_index(wl)`. That reads the
        shared Sellmeier model, which both engines call, so it returns the same
        number in every configuration — including the mismatched one shipping
        today. A guard written against it would read 4e-16 always and catch
        nothing. What differs between the engines is the medium each one
        *builds*:

          FDTD, frozen     : one index pinned at band centre — wrong at the
                             band edges by up to 0.008 in n_Si.
          FDTD, dispersive : the re-parameterised fit, within ~1e-3 of exact.
          EME, dispersive  : exact Sellmeier, re-solved per wavelength.
          EME, frozen      : pinned at band centre, like the FDTD.

        Returns None for solvers with no material stack (custom types), which
        the caller skips rather than guessing at.
        """
        stack = getattr(solver, "material_stack", None)
        eff = self._effective_dispersive(solver)
        if stack is None or eff is None:
            return None
        effective_material_index = getattr(solver, "_effective_material_index", None)
        if effective_material_index is not None:
            return effective_material_index(band, wl, kind)
        centre = float(np.mean(np.atleast_1d(np.asarray(band, dtype=float))))
        index_of = getattr(stack, "si_index" if kind == "si" else "sio2_index",
                           None)
        if index_of is None:
            return None

        if hasattr(solver, "section_modes"):          # EME-style
            # meow re-evaluates its SampledMaterial at each Environment's
            # wavelength, so dispersive really is exact per wavelength.
            return float(index_of(wl if eff else centre))

        # FDTD-style: interrogate the Medium it will actually build. Skipped
        # rather than approximated if the stack cannot build one — this is a
        # diagnostic, and a wrong number here would be worse than no number.
        build = getattr(stack, "si_medium" if kind == "si" else "sio2_medium",
                        None)
        if build is None:
            return None
        try:
            med = build(band if eff else centre, dispersive=eff)
            try:
                eps = float(np.real(med.epsilon(1.0 / wl)[0][0]))
            except Exception:                          # non-dispersive Medium
                eps = float(np.real(med.epsilon_diag.x))
        except Exception:
            return None
        return float(np.sqrt(eps))

    def _material_disagreement(self, wavelengths):
        """Worst index disagreement between any two sections across the band.

        Returns (worst, wl, kind, section_a, section_b), or None when fewer
        than two sections expose a material stack.
        """
        band = np.atleast_1d(np.asarray(wavelengths, dtype=float))
        probes = (float(band.min()), float(np.mean(band)), float(band.max()))
        worst = None
        for kind in ("si", "sio2"):
            for wl in probes:
                vals = [(k, self._effective_index(s, band, wl, kind))
                        for k, s in enumerate(self.solvers)]
                vals = [(k, v) for k, v in vals if v is not None]
                if len(vals) < 2:
                    continue
                lo = min(vals, key=lambda kv: kv[1])
                hi = max(vals, key=lambda kv: kv[1])
                gap = hi[1] - lo[1]
                if worst is None or gap > worst[0]:
                    worst = (gap, wl, kind, lo[0], hi[0])
        return worst

    def _check_material_index_agreement(self, wavelengths) -> None:
        """Item 5's hard check: do the sections agree on the actual index?

        `material_model_validation.md` work item 5 — "assert the FDTD and EME
        sections resolve the same index at the same wavelength". Two things it
        requires, both of which cost a wrong implementation its whole value:

        1. **Compare built media, not index lookups.** See `_effective_index()`.
        2. **A tolerance, not equality.** With dispersion on, the FDTD runs a
           *fit* (~5e-4 of exact over a band) while the EME keeps exact
           Sellmeier — so the two legitimately differ, and an equality assert
           would fail the correct configuration. `_MATERIAL_INDEX_TOL` is set
           above that fit error and far below the ~0.008 a frozen medium is
           wrong by at the band edges, so it passes the fixed configuration and
           fails the broken one.

        Action is controlled by `material_consistency_action`; default "warn"
        because today's shipped default (frozen FDTD + per-wavelength EME) does
        NOT satisfy it, and raising by default would break every existing
        hybrid chain for a pre-existing condition.
        """
        if self.material_consistency_action == "ignore":
            return
        worst = self._material_disagreement(wavelengths)
        if worst is None:
            return
        gap, wl, kind, a, b = worst
        if gap <= _MATERIAL_INDEX_TOL:
            return
        msg = (
            f"HybridSolver: sections {a} and {b} resolve different {kind} "
            f"indices at {wl:.4f} um — they differ by {gap:.5f}, over the "
            f"{_MATERIAL_INDEX_TOL} tolerance. The chain contracts their modes "
            f"as if solved in the same medium. This is the expected result "
            f"when a broadband FDTD section (index frozen at band centre) is "
            f"chained to an EME body (exact per wavelength); enabling "
            f"dispersion on the FDTD side closes it."
        )
        if self.material_consistency_action == "raise":
            raise ValueError(msg)
        logger.warning("%s", msg)

    def _check_material_consistency(self, wavelengths) -> None:
        """Warn when the sections are not modelling the same material.

        The chain contracts one section's modes against the next's assuming
        both were solved in the same medium. Nothing checked that until this
        was added, and at the time the default configuration **failed it**: a
        broadband FDTD section froze its index at band centre while an EME body
        re-solved per wavelength, so the two disagreed by up to 0.008 in n_Si
        across the O-band — a real, silent, pre-existing mismatch, not one this
        flag introduced.
        Since dispersion became the default on the FDTD side (2026-08-01) the
        shipped configuration passes: the FDTD's re-parameterised band fit sits
        within ~1e-3 of exact Sellmeier against this check's 2e-3 tolerance. The
        frozen case is now reached only by passing `dispersive=False`.

        Warning-only and best-effort, deliberately. This is the cheap half of
        that doc's work item 5; the hard-assert-with-tolerance version is
        gated on the strip test, which decides what tolerance is even correct.
        Solvers with no material stack are skipped rather than guessed at.
        """
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=float))
        if wl.size < 2 or wl.min() >= wl.max():
            return                        # nothing to disagree about
        modes = {}
        for k, solver in enumerate(self.solvers):
            eff = self._effective_dispersive(solver)
            if eff is not None:
                modes.setdefault(eff, []).append(k)
        if len(modes) < 2:
            return
        stack = next((getattr(s, "material_stack", None) for s in self.solvers
                      if getattr(s, "material_stack", None) is not None), None)
        gap = ""
        if stack is not None:
            centre = stack.si_index(float(np.mean(wl)))
            worst = max(abs(stack.si_index(float(w)) - centre)
                        for w in (wl.min(), wl.max()))
            gap = f" Worst n_Si gap across this band: {worst:.5f}."
        logger.warning(
            "HybridSolver: sections disagree on material dispersion — "
            "dispersive sections %s, frozen sections %s. The chain contracts "
            "their modes as if solved in the same medium.%s",
            modes.get(True, []), modes.get(False, []), gap,
        )

    def _check_all_interfaces(
        self, geometry, wavelengths: np.ndarray, kwargs_per_section: List[dict],
    ) -> None:
        if not self.check_mode_correspondence:
            return
        wl_center = float(np.mean(wavelengths))
        for k in range(len(self.solvers) - 1):
            self._check_interface_correspondence(
                geometry, k, kwargs_per_section[k], kwargs_per_section[k + 1], wl_center)

    @_timing.timed("hybrid.solve")
    def solve(
        self,
        geometry,
        wavelengths: np.ndarray,
        in_modes: int = 1,
        out_modes: int = 1,
        port: str = "out",
        geometry_kwargs: Optional[Any] = None,
        cache: Optional[Dict[Any, np.ndarray]] = None,
        save_dir: Optional[str] = None,
        cache_only: bool = False,
    ) -> SMatrix:
        """Run every section solver and cascade the resulting transfer matrices.

        Args:
            geometry: device geometry implementing section_prisms/section_gds/
                width_at/center_at (see beef.geometry.base.DeviceGeometry).
            wavelengths: [M] wavelength array (µm).
            in_modes: mode count at the true left (input) port. Usually 1.
            out_modes: mode count at the true right (output) port. Usually 1.
            port: port label to store the result under in the returned SMatrix.
            geometry_kwargs: forwarded to solve_section() calls. Either a
                single dict applied to every section, a list of
                len(solvers) dicts giving different kwargs per section, or a
                sparse {section_idx: kwargs} dict mapping only the sections
                that need kwargs — unnamed sections get {} (e.g.
                {2: {"output_idx": 1}} targets just the section that
                actually branches, with no empty-dict padding — see cache
                below for why the per-section distinction matters; a dict
                whose keys are ints is always read as this sparse form, so
                a plain shared dict must not use int keys). Entries that
                match a solver's own solve_section() named parameters (e.g.
                FDTDSolver's monitor_center/monitor_size overrides) bind to
                those parameters rather than reaching the geometry hooks, so
                per-section solver options ride in the same dicts.
            cache: optional dict shared across multiple solve() calls (e.g.
                once per output port of a multi-output device). Sections are
                memoized by (solver identity, x0, x1, n_in, n_out, kwargs) —
                so a section whose own kwargs don't change between calls
                (typically every section upstream of the one that branches)
                is only ever actually simulated once.
            save_dir: optional persistent on-disk cache directory (see
                beef/cache/), forwarded to every section solver's
                solve_section()/solve_section_length_sweep() call that
                accepts a save_dir parameter (custom solver types that don't
                implement it are simply called without it — save_dir is
                opt-in per solver, not required by the module docstring's
                solve_section() contract). None/"" (default) disables it,
                same as cache=None. This is a separate mechanism from cache:
                cache dedupes within/across solve() calls in one process;
                save_dir persists results to disk across process runs. The
                two compose freely.
            cache_only: forwarded to every section solver's solve_section()/
                solve_section_length_sweep() call that accepts a cache_only
                parameter (same opt-in-per-solver rule as save_dir, via
                _supports_cache_only()). A section already served from the
                in-memory cache: is unaffected (that's already a hit); a
                section that must hit the solver raises CacheMissError on a
                disk-cache miss instead of running. False (default) is the
                normal behavior.

        Returns:
            SMatrix with coeff(port=port, in_mode=i, out_mode=o) = alpha_full[m].
        """
        wavelengths = np.asarray(wavelengths)
        n_rec0 = len(_timing.records())
        kwargs_per_section = self._kwargs_per_section(geometry_kwargs)
        n_in_list, n_out_list = self._mode_lists(in_modes, out_modes)

        self._check_material_consistency(wavelengths)
        self._check_material_index_agreement(wavelengths)
        self._check_all_interfaces(geometry, wavelengths, kwargs_per_section)

        mats = self._solve_sections(
            geometry, wavelengths, kwargs_per_section, n_in_list, n_out_list, cache,
            save_dir=save_dir, cache_only=cache_only,
        )

        # Cascade: full[m] = mats[-1][m] @ ... @ mats[0][m]
        with _timing.stage("hybrid.cascade"):
            full = mats[0]
            for mat in mats[1:]:
                full = np.einsum("mij,mjk->mik", mat, full)  # [M, out, in]

        result = SMatrix(wavelengths=wavelengths)
        for o in range(out_modes):
            for i in range(in_modes):
                result.set(full[:, o, i], port=port, in_mode=i + 1, out_mode=o + 1)
        # Per-stage cost of this call (beef/timing.py); the enclosing
        # "hybrid.solve" record itself lands in beef.timing.records() on return.
        self.last_timings = _timing.since(n_rec0)
        result.timings = self.last_timings
        return result

    def section_length_sweep(
        self,
        geometry,
        wavelengths: np.ndarray,
        lengths: np.ndarray,
        sweep_section: int,
        geometry_kwargs: Optional[Any] = None,
        save_dir: Optional[str] = None,
        cache_only: bool = False,
    ) -> np.ndarray:
        """Transfer matrix of ONE swept section, [n_L, M, n_out, n_in].

        The same code path solve_length_sweep() runs for `sweep_section` inside
        the cascade (calibration_target included), without solving the other
        sections. For to-tools-beef, which differentiates the FDTD sections
        itself and only needs the fixed body as a constant M_body(L). Mode counts
        are the interface modes on either side of the section.
        """
        k = sweep_section
        wavelengths = np.asarray(wavelengths)
        kwargs = self._kwargs_per_section(geometry_kwargs)[k]
        n_in_list, n_out_list = self._mode_lists(1, 1)
        solver = self.solvers[k]
        x0, x1 = self.boundaries[k], self.boundaries[k + 1]
        stub_left, stub_right = self._stubs(k)
        sweep_kwargs = dict(kwargs)
        if save_dir and _supports_save_dir(solver.solve_section_length_sweep):
            sweep_kwargs["save_dir"] = save_dir
        if cache_only and _supports_cache_only(solver.solve_section_length_sweep):
            sweep_kwargs["cache_only"] = cache_only
        if _supports_neff_override(solver.solve_section_length_sweep):
            neff = self._calibrated_neff(
                geometry, wavelengths, k, max(n_in_list[k], n_out_list[k]),
                kwargs, save_dir, cache_only)
            if neff is not None:
                sweep_kwargs["neff_override"] = neff
        mat = solver.solve_section_length_sweep(
            geometry, wavelengths, x0, x1, lengths,
            n_modes_in=n_in_list[k], n_modes_out=n_out_list[k],
            stub_left=stub_left, stub_right=stub_right,
            **sweep_kwargs,
        )
        return np.asarray(mat, dtype=complex)

    @_timing.timed("hybrid.solve_length_sweep")
    def solve_length_sweep(
        self,
        geometry,
        wavelengths: np.ndarray,
        lengths: np.ndarray,
        sweep_section: int,
        in_modes: int = 1,
        out_modes: int = 1,
        geometry_kwargs: Optional[Any] = None,
        cache: Optional[Dict[Any, np.ndarray]] = None,
        save_dir: Optional[str] = None,
        cache_only: bool = False,
    ) -> np.ndarray:
        """Cascade with one section's length swept analytically.

        Section `sweep_section` is solved via its solver's
        solve_section_length_sweep() (EMESolver implements this; FDTDSolver
        does not) — modes are solved once per wavelength and each length is
        applied as an analytic propagation phase, so the whole sweep costs
        exactly the same as a single solve() call regardless of
        len(lengths). Every other section is solved exactly as in solve(),
        with byte-identical cache keys, so sections dedupe freely between
        solve() and solve_length_sweep() calls sharing one cache dict; the
        swept section's cache entry gets the lengths appended to its key so
        it can never collide with a single-length entry.

        The swept section must span a uniform-cross-section region
        (solve_section_length_sweep()'s precondition) — checked by sampling
        geometry.width_at/center_at across the span before solving — and
        must not appear in mirror_pairs on either side.

        Args:
            geometry: as in solve().
            wavelengths: [M] wavelength array (µm).
            lengths: [n_L] physical propagation lengths (µm) for the swept
                section, forwarded verbatim to solve_section_length_sweep().
            sweep_section: index of the section to sweep.
            in_modes/out_modes/geometry_kwargs/cache/save_dir/cache_only: as in solve().

        Returns:
            Complex ndarray [n_L, M, out_modes, in_modes] — the full-device
            transfer coefficients per length and wavelength. No SMatrix is
            built; slice one length and feed SMatrix.set() for that.
        """
        wavelengths = np.asarray(wavelengths)
        lengths = np.asarray(lengths, dtype=float)
        n_rec0 = len(_timing.records())
        K = len(self.solvers)

        if lengths.ndim != 1 or lengths.size == 0:
            raise ValueError(
                f"lengths must be a non-empty 1-D array, got shape {lengths.shape}."
            )
        if not (0 <= sweep_section < K):
            raise ValueError(
                f"sweep_section must be a valid section index in [0, {K - 1}], "
                f"got {sweep_section}."
            )
        solver = self.solvers[sweep_section]
        if not hasattr(solver, "solve_section_length_sweep"):
            raise TypeError(
                f"solvers[{sweep_section}] ({type(solver).__name__}) does not "
                f"implement solve_section_length_sweep(); analytic length "
                f"sweeping needs an EMESolver-style solver in the swept slot "
                f"(FDTDSolver does not support it)."
            )
        if sweep_section in self.mirror_pairs or sweep_section in self.mirror_pairs.values():
            raise ValueError(
                f"sweep_section={sweep_section} appears in mirror_pairs "
                f"({self.mirror_pairs}); the swept section cannot be mirrored "
                f"or be a mirror partner — sweep an unmirrored section."
            )

        kwargs_per_section = self._kwargs_per_section(geometry_kwargs)
        n_in_list, n_out_list = self._mode_lists(in_modes, out_modes)

        self._validate_uniform_sweep_section(
            geometry, sweep_section, kwargs_per_section[sweep_section]
        )
        self._check_material_consistency(wavelengths)
        self._check_material_index_agreement(wavelengths)
        self._check_all_interfaces(geometry, wavelengths, kwargs_per_section)

        mats = self._solve_sections(
            geometry, wavelengths, kwargs_per_section, n_in_list, n_out_list, cache,
            sweep_section=sweep_section, lengths=lengths, save_dir=save_dir,
            cache_only=cache_only,
        )

        n_L = len(lengths)
        with _timing.stage("hybrid.cascade", n_lengths=int(n_L)):
            full = None
            for mat in mats:
                if mat.ndim == 3:
                    mat = np.broadcast_to(mat, (n_L,) + mat.shape)  # zero-stride view
                full = mat if full is None else np.einsum("Lmij,Lmjk->Lmik", mat, full)
            full = np.ascontiguousarray(full)
        # The result is a bare ndarray, so the per-stage cost of this call
        # (beef/timing.py) is exposed on the solver instead.
        self.last_timings = _timing.since(n_rec0)
        return full  # [n_L, M, out, in]

    def _kwargs_per_section(self, geometry_kwargs: Optional[Any]) -> List[dict]:
        K = len(self.solvers)
        if geometry_kwargs is None:
            return [{}] * K
        if isinstance(geometry_kwargs, dict):
            if any(isinstance(key, int) for key in geometry_kwargs):
                # Sparse per-section mapping {section_idx: kwargs} — sections
                # not named get {}. Saves callers from padding a full list
                # with empties just to target one section.
                if not all(isinstance(key, int) for key in geometry_kwargs):
                    raise ValueError(
                        f"geometry_kwargs dict mixes int section indices with "
                        f"other keys ({sorted(map(repr, geometry_kwargs))}); use "
                        f"either a sparse {{section_idx: kwargs}} mapping or a "
                        f"single plain kwargs dict, not both."
                    )
                bad = [key for key in geometry_kwargs if not (0 <= key < K)]
                if bad:
                    raise ValueError(
                        f"geometry_kwargs section indices must be in [0, {K - 1}], "
                        f"got {sorted(bad)}."
                    )
                for key, val in geometry_kwargs.items():
                    if not isinstance(val, dict):
                        raise ValueError(
                            f"geometry_kwargs[{key}] must be a kwargs dict, "
                            f"got {type(val).__name__}."
                        )
                return [dict(geometry_kwargs.get(k, {})) for k in range(K)]
            return [geometry_kwargs] * K
        kwargs_per_section = list(geometry_kwargs)
        if len(kwargs_per_section) != K:
            raise ValueError(
                f"geometry_kwargs list must have len(solvers) = {K} "
                f"entries, got {len(kwargs_per_section)}."
            )
        return kwargs_per_section

    def _validate_uniform_sweep_section(self, geometry, k: int, kwargs: dict) -> None:
        """solve_section_length_sweep() extrapolates an analytic propagation
        phase, which is only physical over a constant cross-section — a
        taper in the swept span would silently produce wrong results.

        Thin wrapper over the shared `assert_uniform_cross_section()` since
        2026-08-20 (mmi_1x4_tapered_body_validation.md step 1) — same test,
        same message, one implementation now shared with the calibration
        guard below and `EMESolver.solve_section()`'s own."""
        assert_uniform_cross_section(
            geometry, self.boundaries[k], self.boundaries[k + 1],
            what=f"sweep_section={k}",
            why="solve_section_length_sweep() requires a uniform region",
            geometry_kwargs=kwargs,
            samples=self.mirror_check_samples,
            tol=self.mirror_check_tol,
        )

    def _calibration_source(self, k: int):
        """The FDTD solver whose β section `k`'s body should be propagated on,
        or None if section `k` needs no calibration.

        Only sections that cannot measure their own propagation are calibrated
        — i.e. those lacking `section_mode_beta()`, which in practice means the
        EME bodies. The β comes from a *neighbouring* FDTD section's solver, so
        the body inherits the discretization of the sections it is spliced to,
        which is the entire point: the chain has to agree with itself.

        Prefers the left neighbour purely for determinism; in every chain in
        this repo the sections flanking a body share solver settings, so the
        choice does not change the answer. If it ever does, that is a
        misconfigured chain and worth the difference being visible.
        """
        if self.calibration_target == "none":
            return None
        if hasattr(self.solvers[k], "section_mode_beta"):
            return None
        for j in (k - 1, k + 1):
            if 0 <= j < len(self.solvers) and hasattr(self.solvers[j], "section_mode_beta"):
                return self.solvers[j]
        return None

    @_timing.timed("hybrid.calibration")
    def _calibrated_neff(
        self, geometry, wavelengths, k, n_modes, kwargs, save_dir, cache_only,
    ) -> Optional[np.ndarray]:
        """n_eff for section `k`'s body, measured from a neighbour's FDTD phase.

        Returns ``[len(wavelengths), n_modes]`` or None when calibration is off
        or no neighbouring FDTD solver exists.

        The conversion is just ``neff = β·λ/2π`` — meow's propagation applies
        ``exp(2j·π·neff/wl·L)``, so handing it this n_eff makes the body
        accumulate exactly the FDTD's own phase per µm.

        Under ``calibration_target="mode_solver"`` this returns the reference mode
        solve's n_eff instead (`_reference_neff`).
        """
        if self.calibration_target == "mode_solver":
            return self._reference_neff(geometry, wavelengths, k, n_modes, kwargs,
                                        save_dir, cache_only)
        source = self._calibration_source(k)
        if source is None:
            return None
        x0, x1 = self.boundaries[k], self.boundaries[k + 1]
        # A calibrated body is propagated as a DIAGONAL exp(2j*pi*neff/wl*L)
        # (EMESolver.solve_section()'s neff_override fast path), which is only
        # the right transfer matrix when one cross-section's mode basis serves
        # both ports -- i.e. a uniform span. Refuse a tapered one here rather
        # than return a plausible wrong answer: a single per-mode beta cannot
        # describe a body whose transfer matrix depends on the mode FIELDS at
        # every internal interface. mmi_1x4_tapered_body_validation.md step 1
        # (option (a)) -- the same guard also sits inside solve_section()
        # itself (option (b)) for callers that bypass HybridSolver, but this
        # one fires earlier and can name the section.
        assert_uniform_cross_section(
            geometry, x0, x1,
            what=f"Section {k + 1}/{len(self.solvers)} (calibration_target='fdtd')",
            why="a calibrated body propagates on one per-mode beta, which only "
                "describes a uniform cross-section; a tapered body needs a real "
                "multi-cell EME solve instead (calibration_target='none')",
            geometry_kwargs=kwargs,
            samples=self.mirror_check_samples,
            tol=self.mirror_check_tol,
        )
        # Only the parameters section_mode_beta() actually reads — passing the
        # EME section's full kwargs would hand it monitor/aperture settings
        # meant for a different solver.
        passthrough = {key: kwargs[key] for key in ("monitor_center", "monitor_size")
                       if key in kwargs}
        # ...and explicit calibrate_kwargs on top, for the case the auto-extract
        # cannot express: a device that needs monitor settings on the
        # CALIBRATION but not on the section solver itself. One kwargs dict per
        # section serves both consumers, so without this the two are forced to
        # agree — and for a solver whose solve_section_length_sweep() funnels
        # **kwargs into geometry_kwargs (EMESolver does), adding a monitor key
        # for the calibration's sake silently changes the section's own cache
        # fingerprint. Measured on directional_coupler_hybrid.py: the EME body
        # sweep hashes 0c243abea80cb883 without and 76f7367470c61021 with, i.e.
        # a guaranteed cache miss and a re-solve. See
        # resolved/multi_excitation_cascade_validation.md step 4.
        passthrough.update(self.calibrate_kwargs)
        logger.info(
            "Section %d/%d: calibrating body n_eff from %s's own propagation "
            "phase (dc_validation.md item 6)",
            k + 1, len(self.solvers), type(source).__name__,
        )
        call_kwargs = dict(
            lengths=self.calibrate_lengths,
            save_dir=save_dir, cache_only=cache_only,
            **passthrough,
        )
        # Prefer _details(): same call, same cost, same guards -- it just also
        # hands back the measurement behind the answer, retained on
        # self.last_calibrations so the caller can plot it. But the contract for
        # a calibration source is `section_mode_beta()` (see
        # _calibration_source), and tightening that to require _details() would
        # break any solver satisfying the documented interface -- including
        # tests/test_beta_calibration.py's own FakeFDTD, which is how this was
        # caught. So the richer call is an upgrade, not a requirement.
        beta, calibration = self._beta_from_source(
            source, geometry, wavelengths, x0, x1, n_modes, call_kwargs)
        if calibration is not None:
            self.last_calibrations[k] = calibration
        return beta * np.asarray(wavelengths, dtype=float)[:, None] / (2.0 * np.pi)

    def _beta_from_source(self, source, geometry, wavelengths, x0, x1, n_modes, call_kwargs):
        """(beta [n_wl, n_modes], BetaCalibration or None) from `source`'s phase fit, at
        every wavelength or -- with `calibration_anchors` -- at evenly spaced anchors,
        interpolated per mode (NaN anchors from failed reads are skipped)."""
        wl = np.asarray(wavelengths, dtype=float)
        n_a = self.calibration_anchors
        sub = wl
        if n_a is not None and len(wl) > n_a:
            sub = wl[np.round(np.linspace(0, len(wl) - 1, n_a)).astype(int)]
        if hasattr(source, "section_mode_beta_details"):
            cal = source.section_mode_beta_details(geometry, sub, x0, x1, n_modes, **call_kwargs)
            beta_sub = np.asarray(cal.beta, dtype=float)
        else:
            cal = None
            beta_sub = np.asarray(source.section_mode_beta(geometry, sub, x0, x1, n_modes,
                                                           **call_kwargs), dtype=float)
        if sub is wl:
            return beta_sub, cal
        beta = np.empty((len(wl), beta_sub.shape[1]))
        centre = float(np.mean(wl))
        for m in range(beta_sub.shape[1]):
            ok = np.isfinite(beta_sub[:, m])
            deg = min(2, int(ok.sum()) - 1)
            if deg < 0:
                beta[:, m] = np.nan
                continue
            coef = np.polyfit(sub[ok] - centre, beta_sub[ok, m], deg)
            beta[:, m] = np.polyval(coef, wl - centre)
        logger.info("calibration: beta fitted at %d anchor wavelengths %s and interpolated "
                    "to %d", len(sub), np.round(sub, 5).tolist(), len(wl))
        return beta, cal

    def _fdtd_beta(self, source, geometry, wavelengths, k, n_modes, kwargs, save_dir,
                   cache_only):
        """(β [n_wl, n_modes], BetaCalibration or None) measured by `source`'s phase fit on
        section `k` -- the same call, kwargs and guards as the "fdtd" path."""
        x0, x1 = self.boundaries[k], self.boundaries[k + 1]
        passthrough = {key: kwargs[key] for key in ("monitor_center", "monitor_size")
                       if key in kwargs}
        passthrough.update(self.calibrate_kwargs)
        call_kwargs = dict(lengths=self.calibrate_lengths, save_dir=save_dir,
                           cache_only=cache_only, **passthrough)
        return self._beta_from_source(source, geometry, wavelengths, x0, x1, n_modes,
                                      call_kwargs)

    def _reference_beta(self, geometry, wavelengths, k, n_modes, kwargs) -> np.ndarray:
        """β [n_wl, n_modes] of section `k`'s cross-section from the reference mode solver,
        on the section solver's own transverse window and stack (memoized per solver)."""
        from ..calibration.platform import reference_modes
        solver = self.solvers[k]
        stack = getattr(solver, "material_stack", None)
        width = getattr(solver, "oxide_width", None) or getattr(solver, "sim_width", None)
        height = getattr(solver, "oxide_height", None) or getattr(solver, "sim_height", None)
        if stack is None or width is None or height is None:
            raise ValueError(
                f"calibration_target='mode_solver': section {k} ({type(solver).__name__}) "
                "exposes no material_stack / transverse window for the reference solve")
        x0, x1 = self.boundaries[k], self.boundaries[k + 1]
        gk = self._geometry_only_kwargs(solver, kwargs)
        key = (id(geometry), x0, x1, tuple(np.round(np.asarray(wavelengths, float), 12)),
               n_modes, float(width), float(height), id(stack), self.reference_mode_solver,
               self.reference_resolution, repr(sorted(gk.items())))
        if key not in self._reference_memo:
            logger.info("Section %d/%d: reference mode solve (%s, res %g, %d modes, %d "
                        "wavelengths)", k + 1, len(self.solvers), self.reference_mode_solver,
                        self.reference_resolution, n_modes, len(wavelengths))
            self._reference_memo[key] = reference_modes(
                geometry, x0, x1, wavelengths, n_modes, material_stack=stack,
                oxide_width=float(width), oxide_height=float(height),
                res=self.reference_resolution, mode_solver=self.reference_mode_solver,
                geometry_kwargs=gk)
        return self._reference_memo[key]["beta"]

    def _reference_neff(self, geometry, wavelengths, k, n_modes, kwargs, save_dir,
                        cache_only) -> Optional[np.ndarray]:
        """n_eff [n_wl, n_modes] for body section `k` under calibration_target="mode_solver",
        recording a `BodyCalibration` (and the FDTD β for the stub correction)."""
        if hasattr(self.solvers[k], "section_mode_beta"):
            return None                       # an FDTD section measures its own propagation
        x0, x1 = self.boundaries[k], self.boundaries[k + 1]
        self._tapered_reference.pop(k, None)
        self._log_reference_resolution(k)
        try:
            assert_uniform_cross_section(
                geometry, x0, x1,
                what=f"Section {k + 1}/{len(self.solvers)} (calibration_target='mode_solver')",
                why="the section-level reference n_eff propagates one per-mode beta, which "
                    "only describes a uniform cross-section",
                geometry_kwargs=kwargs, samples=self.mirror_check_samples,
                tol=self.mirror_check_tol)
        except ValueError:
            if self.cell_neff_fn is not None:
                return None                   # the per-cell hook handles a tapered body
            solver = self.solvers[k]
            if not hasattr(solver, "_mode_reference"):
                raise
            # Tapered body: the real multi-cell EME, every cell's modes from the reference
            # solve resampled onto the EME mesh (EMESolver._reference_modes_on).
            self._tapered_reference[k] = {"mode_solver": self.reference_mode_solver,
                                          "res": self.reference_resolution}
            logger.info("Section %d/%d: tapered body -- multi-cell EME on reference modes "
                        "(%s, res %g) resampled onto the EME mesh", k + 1, len(self.solvers),
                        self.reference_mode_solver, self.reference_resolution)
            self.last_calibrations[k] = BodyCalibration(
                target="mode_solver", beta_ref=None, beta_fdtd=None, stub_dbeta=None,
                stub_lengths={}, reference_mode_solver=self.reference_mode_solver,
                reference_resolution=self.reference_resolution, tapered=True)
            return None
        wavelengths = np.asarray(wavelengths, dtype=float)
        beta_ref = self._reference_beta(geometry, wavelengths, k, n_modes, kwargs)
        order, match_eta = self._reference_order(geometry, wavelengths, k, n_modes, kwargs)
        if order is not None:
            beta_ref = beta_ref[:, order]
        beta_fdtd, cal, mc = None, None, None
        source = self._calibration_source(k) if self.stub_correction else None
        if source is not None:
            beta_fdtd, cal = self._fdtd_beta(source, geometry, wavelengths, k, n_modes,
                                             kwargs, save_dir, cache_only)
            mc = getattr(source, "material_correction", None)
        self.last_calibrations[k] = BodyCalibration(
            target="mode_solver", beta_ref=beta_ref, beta_fdtd=beta_fdtd,
            stub_dbeta=None if beta_fdtd is None else beta_ref - beta_fdtd, stub_lengths={},
            reference_mode_solver=self.reference_mode_solver,
            reference_resolution=self.reference_resolution, fdtd_calibration=cal,
            material_correction=mc, reference_order=order, reference_match_overlap=match_eta)
        return beta_ref * wavelengths[:, None] / (2.0 * np.pi)

    @contextlib.contextmanager
    def _mode_reference_for(self, k: int):
        """While solving tapered body `k` under "mode_solver", point its EMESolver at the
        reference solve (EMESolver._mode_reference); restored afterwards, so a solver shared
        with other sections is unaffected."""
        spec = self._tapered_reference.get(k)
        solver = self.solvers[k]
        if spec is None or not hasattr(solver, "_mode_reference"):
            yield
            return
        previous = solver._mode_reference
        solver._mode_reference = dict(spec)
        try:
            yield
        finally:
            solver._mode_reference = previous

    def _log_reference_resolution(self, k: int) -> None:
        res = getattr(self.solvers[k], "res", None)
        if res is not None and self.reference_resolution <= float(res):
            logger.info("Section %d/%d: reference_resolution %g is not above the body's own "
                        "resolution %g, so the reference is not a converged one",
                        k + 1, len(self.solvers), self.reference_resolution, float(res))

    def _reference_order(self, geometry, wavelengths, k, n_modes, kwargs):
        """(order, eta) putting section `k`'s reference modes in its interface order.

        The reference modes (n_eff-sorted) are matched to the port modes of the neighbouring
        section the body is contracted with -- the FDTD side's eigenmode monitors when there
        is one -- by transverse-E overlap: Hungarian on -eta (`best_correspondence`), with
        the reference fields solved at `reference_resolution` and resampled onto the body
        solver's mesh, at the band ends and centre. Raises when an assigned overlap is below
        _REFERENCE_MATCH_MIN_OVERLAP or the assignment changes across the band. Returns
        (None, None) when no neighbour samples fields (then the n_eff order is kept)."""
        from .eme import remesh_cross_section, resample_mode
        body = self.solvers[k]
        K = len(self.solvers)
        has = lambda s: hasattr(s, "section_mode_fields") or hasattr(s, "section_modes")  # noqa: E731
        side = next((j for j in (k - 1, k + 1) if 0 <= j < K and has(self.solvers[j])
                     and _engine_of(self.solvers[j]) is not None), None)
        if side is None:
            side = next((j for j in (k - 1, k + 1) if 0 <= j < K and has(self.solvers[j])), None)
        if side is None or not hasattr(body, "_reference_solver") or not hasattr(body, "_build_mesh"):
            logger.info("Section %d/%d: no field-sampling neighbour, reference modes kept in "
                        "n_eff order", k + 1, K)
            return None, None
        wl = np.asarray(wavelengths, dtype=float)
        idx = np.unique(np.round(np.linspace(0, len(wl) - 1,
                                             min(_REFERENCE_MATCH_ANCHORS, len(wl)))).astype(int))
        x_iface = self.boundaries[k] if side == k - 1 else self.boundaries[k + 1]
        key = (id(geometry), k, side, tuple(np.round(wl[idx], 12)), n_modes,
               self.reference_mode_solver, self.reference_resolution,
               repr(sorted(kwargs.items())))
        if key in self._reference_order_memo:
            return self._reference_order_memo[key]
        ref = body._reference_solver(self.reference_mode_solver, self.reference_resolution)
        mesh = body._build_mesh()
        gk_body = self._geometry_only_kwargs(body, kwargs)
        x0, x1 = self.boundaries[k], self.boundaries[k + 1]
        mid, half = 0.5 * (x0 + x1), min(0.5, 0.5 * (x1 - x0))
        nb = self.solvers[side]
        kw_nb = self._geometry_only_kwargs(nb, {})
        if hasattr(nb, "section_mode_fields") and _supports_pad(nb.section_mode_fields):
            kw_nb = dict(kw_nb, pad=0.1)   # see _gauge_vector: a mode query needs no PML pad
        dy = float(mesh.x[1] - mesh.x[0])
        dz = float(mesh.y[1] - mesh.y[0])
        orders, etas = [], []
        with _timing.stage("hybrid.reference_match", section=k):
            for i in idx:
                modes, _ = ref.section_modes(geometry, float(wl[i]), mid - half, mid + half,
                                             n_modes, **gk_body)
                coarse = remesh_cross_section(modes[0].cs, mesh)
                f_ref = stack_meow_mode_fields([resample_mode(m, coarse) for m in modes])
                f_nb, _ = self._interface_fields(nb, geometry, float(wl[i]),
                                                 x_iface - _CORR_HALF_SPAN,
                                                 x_iface + _CORR_HALF_SPAN, n_modes, mesh, kw_nb)
                if f_nb is None:
                    return None, None
                m = min(n_modes, f_ref["Ey"].shape[0], f_nb["Ey"].shape[0])
                eta = field_overlap_matrix(f_nb, f_ref, dy=dy, dz=dz)[:m, :m]
                pairing, _ = best_correspondence(eta)
                orders.append(list(pairing))
                etas.append(np.array([eta[r, pairing[r]] for r in range(m)]))
        if any(o != orders[0] for o in orders):
            raise ValueError(
                f"Section {k + 1}/{K}: the reference-mode assignment changes across the band "
                f"({dict(zip(np.round(wl[idx], 4).tolist(), orders))}); a mode crossing "
                "inside the band cannot be propagated on one per-mode order. Narrow the band "
                "or calibrate this body another way")
        eta_min = np.min(np.array(etas), axis=0)
        if float(eta_min.min()) < _REFERENCE_MATCH_MIN_OVERLAP:
            raise ValueError(
                f"Section {k + 1}/{K}: ambiguous reference-mode assignment -- matched overlaps "
                f"{np.round(eta_min, 4).tolist()} (order {orders[0]}), minimum below "
                f"{_REFERENCE_MATCH_MIN_OVERLAP}. The reference modes do not map one-to-one "
                "onto the interface modes")
        order = orders[0]
        if order != list(range(len(order))):
            logger.info("Section %d/%d: reference modes reordered to the interface basis: %s "
                        "(min overlap %.4f)", k + 1, K, order, float(eta_min.min()))
        out = (order, eta_min)
        self._reference_order_memo[key] = out
        return out

    def _straight_run(self, geometry, x_iface: float, x_far: float, kwargs: dict) -> float:
        """See `straight_stub_length` (tolerance = `mirror_check_tol`)."""
        return straight_stub_length(geometry, x_iface, x_far, kwargs, tol=self.mirror_check_tol)

    def _apply_stub_corrections(self, geometry, mats, kwargs_per_section):
        """Per-mode stub phase correction (calibration_target="mode_solver"), applied to
        copies of the FDTD sections' matrices next to each calibrated body."""
        out = list(mats)
        K = len(self.solvers)
        for k, cal in self.last_calibrations.items():
            if not isinstance(cal, BodyCalibration) or cal.stub_dbeta is None:
                continue
            gk = self._geometry_only_kwargs(self.solvers[k], kwargs_per_section[k])
            lengths: Dict[int, float] = {}
            for j, side in ((k - 1, "left"), (k + 1, "right")):
                if not (0 <= j < K) or not hasattr(self.solvers[j], "section_mode_beta"):
                    continue
                if side == "left":    # section j's OUTPUT port faces the body
                    s = self._straight_run(geometry, self.boundaries[k], self.boundaries[j], gk)
                    phase = np.exp(1j * cal.stub_dbeta * s)[:, :, None]
                else:                 # section j's INPUT port faces the body
                    s = self._straight_run(geometry, self.boundaries[k + 1],
                                           self.boundaries[j + 1], gk)
                    phase = np.exp(1j * cal.stub_dbeta * s)[:, None, :]
                out[j] = out[j] * phase
                lengths[j] = float(s)
                logger.info("Section %d/%d: stub correction over %.4f µm of body "
                            "cross-section (max |dbeta| %.4g rad/µm)", j + 1, K, s,
                            float(np.max(np.abs(cal.stub_dbeta))))
            cal.stub_lengths.update(lengths)
        return out

    def _calibration_key(self):
        """What the in-memory section cache needs to know about calibration: the historical
        bool for "none"/"fdtd", the full reference settings for "mode_solver"."""
        if self.calibration_target != "mode_solver":
            # The historical bool, byte-for-byte: existing caches are keyed on it.
            return self._fdtd_calibrated()
        return ("mode_solver", self.reference_mode_solver, self.reference_resolution,
                self.stub_correction)

    # -- port-basis gauge at FDTD <-> EME interfaces -------------------------
    #
    # Every engine fixes each mode's arbitrary sign/phase its own way: meep's
    # get_eigenmode() (FDTD port reads) makes the field mostly real and picks the
    # sign from its largest trailing sample; the EME engine's port modes come from
    # its own solve of the section's first/last cell. The cascade contracts mode i
    # of one section with mode i of the next, so it silently assumes the two gauges
    # agree. A diagonal (single-cell) EME section is immune -- conj(d_i) T_ii d_i =
    # T_ii when both ports share one cell's modes -- but a multi-cell section's T
    # mixes modes, and a sign flip s_i on one side turns T_ij into s_i s_j T_ij.
    # That is the tapered 2x2's bar 0.377 / cross 0.584 (vs 0.483/0.482) after the
    # meep 1.36/numpy update changed which modes come out negated.
    #
    # Fix: at each interface between a non-diagonal EME section and an FDTD-type
    # neighbour, sample both port bases on the EME section's own mesh, take the
    # complex diagonal overlap kappa_i = <FDTD_i | EME_i>, d_i = kappa_i/|kappa_i|,
    # and use T_fdtd = conj(D_out) T_eme D_in. Only well-matched modes (normalized
    # overlap >= mode_correspondence_min_overlap, identity pairing) are re-signed;
    # anything else is left as is and reported.

    def _gauge_vector(self, geometry, wavelength: float, k: int, side: str, n: int,
                      kwargs_k: dict, kwargs_j: dict) -> Tuple[np.ndarray, np.ndarray]:
        """(d, eta) for section k's `side` port at one wavelength: d[i] the unit
        phase taking the neighbour's mode i to section k's mode i, eta[i] the
        normalized |overlap|."""
        solver_k = self.solvers[k]
        j = k - 1 if side == "in" else k + 1
        solver_j = self.solvers[j]
        x_iface = self.boundaries[k] if side == "in" else self.boundaries[k + 1]
        mesh = solver_k._build_mesh() if hasattr(solver_k, "_build_mesh") else \
            self._interface_diagnostic_mesh(*self._interface_domain_size(solver_k),
                                            self._interface_diagnostic_res(solver_k, solver_j))
        x0, x1 = x_iface - _CORR_HALF_SPAN, x_iface + _CORR_HALF_SPAN
        with self._mode_reference_for(k):
            f_k, _ = self._interface_fields(solver_k, geometry, wavelength, x0, x1, n, mesh,
                                            self._geometry_only_kwargs(solver_k, kwargs_k))
        kw_j = self._geometry_only_kwargs(solver_j, kwargs_j)
        if (self.mode_correspondence_pad is None and hasattr(solver_j, "section_mode_fields")
                and _supports_pad(solver_j.section_mode_fields)):
            # The FDTD mode query pads its window by dpml by default, which on a short
            # body stub reaches into the neighbouring taper (MMI._check_cut refuses).
            # A mode solve never time-steps, so a thin clearance is enough; 0.1 um keeps
            # 2*pad*res an even pixel count at res 20/40/80, i.e. the same y grid.
            kw_j = dict(kw_j, pad=0.1)
        f_j, _ = self._interface_fields(solver_j, geometry, wavelength, x0, x1, n, mesh, kw_j)
        if f_k is None or f_j is None:
            return np.ones(n, dtype=complex), np.zeros(n)
        dy = float(mesh.x[1] - mesh.x[0])
        dz = float(mesh.y[1] - mesh.y[0])
        m = min(n, f_k["Ey"].shape[0], f_j["Ey"].shape[0])
        d = np.ones(n, dtype=complex)
        eta_d = np.zeros(n)
        eta = field_overlap_matrix(f_j, f_k, dy=dy, dz=dz)[:m, :m]
        pairing, _ = best_correspondence(eta)
        for i in range(m):
            kap = np.sum(f_j["Ey"][i] * np.conj(f_k["Ey"][i])
                         + f_j["Ez"][i] * np.conj(f_k["Ez"][i]))
            eta_d[i] = eta[i, i]
            if abs(kap) > 0 and eta[i, i] >= self.mode_correspondence_min_overlap \
                    and pairing[i] == i:
                d[i] = kap / abs(kap)
        return d, eta_d

    def _align_interface_gauges(self, geometry, wavelengths, mats, kwargs_per_section,
                                n_in_list, n_out_list):
        """mats with every non-diagonal EME-type section re-expressed in its FDTD-type
        neighbours' port gauges (see the comment block above)."""
        self.last_interface_gauges = {}
        K = len(self.solvers)
        is_eme = lambda s: hasattr(s, "section_modes")  # noqa: E731
        is_fdtd = lambda s: hasattr(s, "section_mode_fields") and not is_eme(s)  # noqa: E731
        out = list(mats)
        wavelengths = np.atleast_1d(np.asarray(wavelengths, dtype=float))
        for k in range(K):
            solver = self.solvers[k]
            if not is_eme(solver):
                continue
            T = np.asarray(mats[k])
            n_o, n_i = T.shape[-2], T.shape[-1]
            off = T * (1 - np.eye(n_o, n_i))
            if not np.any(np.abs(off) > 1e-12 * max(float(np.max(np.abs(T))), 1e-300)):
                continue  # diagonal: conj(d) T d = T, no solve needed
            D = {}
            with _timing.stage("hybrid.interface_gauge", section=k):
                for side, j, n in (("in", k - 1, n_i), ("out", k + 1, n_o)):
                    if not (0 <= j < K) or not is_fdtd(self.solvers[j]):
                        continue
                    vecs, etas = [], []
                    for wl in wavelengths:
                        d, e = self._gauge_vector(geometry, float(wl), k, side, n,
                                                  kwargs_per_section[k], kwargs_per_section[j])
                        vecs.append(d)
                        etas.append(e)
                    D[side] = np.array(vecs)  # [M, n]
                    self.last_interface_gauges[(k, side)] = D[side]
                    eta = np.array(etas)
                    flipped = int(np.sum(np.real(D[side]) < 0))
                    unmatched = int(np.sum(eta < self.mode_correspondence_min_overlap))
                    logger.info(
                        "interface gauge: section %d %s port vs section %d -- %d of %d "
                        "(wavelength, mode) entries re-signed, %d left as is (overlap "
                        "below %.2f or not identity-paired; min overlap %.4f).",
                        k, side, j, flipped, D[side].size, unmatched,
                        self.mode_correspondence_min_overlap, float(np.min(eta)) if eta.size else 1.0)
            if not D:
                continue
            T = T.copy()
            if "in" in D:
                T = T * D["in"][..., None, :] if T.ndim == 3 else T * D["in"][None, :, None, :]
            if "out" in D:
                c = np.conj(D["out"])
                T = T * c[..., :, None] if T.ndim == 3 else T * c[None, :, :, None]
            out[k] = T
        return out

    def _solve_sections(
        self,
        geometry,
        wavelengths: np.ndarray,
        kwargs_per_section: List[dict],
        n_in_list: List[int],
        n_out_list: List[int],
        cache: Optional[Dict[Any, np.ndarray]],
        sweep_section: Optional[int] = None,
        lengths: Optional[np.ndarray] = None,
        save_dir: Optional[str] = None,
        cache_only: bool = False,
    ) -> List[np.ndarray]:
        K = len(self.solvers)
        # Replaced per pass, never accumulated: solve()/solve_length_sweep() may
        # be called repeatedly on one solver (every port of a multi-output
        # device, every geometry_kwargs variant), and a stale entry from an
        # earlier pass plotted as this one's would be worse than no plot.
        #
        # EXCEPT for a section served from the in-memory `cache` below, which is
        # why `previous` is kept. That cache is keyed on the calibration (`_calibration_key`)
        # among everything else that changes the matrix, so a hit means THIS
        # pass is reusing the very matrix the earlier pass's calibration
        # produced — the entry is this pass's measurement, not a stale one, and
        # dropping it loses a real result. Found on mmi_1x2_hybrid.py, which
        # calls solve() once per output port with a shared `cache`: the body
        # section hit on the second call, so `_calibrated_neff()` never ran
        # again, `last_calibrations` came back empty, and the script's
        # plot_beta_calibration() loop silently produced no figures at all
        # (job 11942633_2 — a calibrated run with no calibration diagnostics).
        previous = self.last_calibrations
        self.last_calibrations = {}
        mats = []
        for k, solver in enumerate(self.solvers):
            x0, x1 = self.boundaries[k], self.boundaries[k + 1]
            stub_left, stub_right = self._stubs(k)
            kwargs = kwargs_per_section[k]
            is_swept = k == sweep_section

            # Before the cache short-circuit, not after: a mirror pair's
            # geometric guardrail is only meaningful if it is checked on every
            # solve() call, and the whole point of re-checking it (rather than
            # validating once at construction, as mp.Mirror does) is that
            # geometry_kwargs can change which physical port is live between
            # calls. A cached mirrored section that skipped this would silently
            # reuse a transpose whose symmetry no longer holds for this call's
            # port selection -- exactly the failure the check exists to catch.
            if k in self.mirror_pairs:
                self._validate_mirror_pair(
                    geometry, k, self.mirror_pairs[k], kwargs,
                    kwargs_per_section[self.mirror_pairs[k]],
                    spec=self.mirror_specs[k],
                )

            cache_key = None
            if cache is not None:
                # the calibration belongs in the key for the same reason it
                # belongs in the on-disk config: the same section propagated on
                # a different n_eff is a different matrix, and this dict is
                # shared across the port-by-port solves of one device.
                cache_key = (id(solver), x0, x1, n_in_list[k], n_out_list[k],
                             self._calibration_key(),
                             tuple(sorted(kwargs.items())))
                if is_swept:
                    cache_key = cache_key + (("lengths", tuple(float(L) for L in lengths)),)
                if cache_key in cache:
                    logger.info("Section %d/%d: %s (cached)", k + 1, K, type(solver).__name__)
                    mats.append(cache[cache_key])
                    if k in previous:
                        self.last_calibrations[k] = previous[k]
                    continue

            if k in self.mirror_pairs:
                spec = self.mirror_specs[k]
                j = spec.section
                signs = spec.signs_array
                if spec.is_auto:
                    signs = self._auto_mode_signs(
                        geometry, wavelengths, k, spec, kwargs_per_section[j],
                        n_out_list[j]).astype(float)
                source = mats[j]
                if signs is not None:
                    # Reinterpret the partner's matrix as the OTHER arm's
                    # before transposing: each mode of the partner's output
                    # interface picks up its own parity under the transverse
                    # reflection. Axis 1 is that output-mode axis (the matrix
                    # is [M, n_out, n_in]), which the transpose then turns
                    # into section k's input axis.
                    source = source * signs[None, :, None]
                mat = source.transpose(0, 2, 1).copy()
                logger.info(
                    "Section %d/%d: %s (mirror of section %d%s)",
                    k + 1, K, type(solver).__name__, j + 1,
                    "" if signs is None else
                    f", reinterpreted as {spec.partner_kwargs} via a parity vector",
                )
            elif is_swept:
                logger.info(
                    "Section %d/%d: %s x=[%.3f, %.3f]  modes %s->%s (length sweep, %d lengths)",
                    k + 1, K, type(solver).__name__, x0, x1, n_in_list[k], n_out_list[k], len(lengths),
                )
                sweep_kwargs = dict(kwargs)
                if save_dir and _supports_save_dir(solver.solve_section_length_sweep):
                    sweep_kwargs["save_dir"] = save_dir
                if cache_only and _supports_cache_only(solver.solve_section_length_sweep):
                    sweep_kwargs["cache_only"] = cache_only
                if _supports_neff_override(solver.solve_section_length_sweep):
                    neff = self._calibrated_neff(
                        geometry, wavelengths, k, max(n_in_list[k], n_out_list[k]),
                        kwargs, save_dir, cache_only)
                    if neff is not None:
                        sweep_kwargs["neff_override"] = neff
                with self._mode_reference_for(k):
                    mat = solver.solve_section_length_sweep(
                        geometry, wavelengths, x0, x1, lengths,
                        n_modes_in=n_in_list[k], n_modes_out=n_out_list[k],
                        stub_left=stub_left, stub_right=stub_right,
                        **sweep_kwargs,
                    )
                mat = np.asarray(mat, dtype=complex)  # [n_L, M, out, in]
            else:
                logger.info(
                    "Section %d/%d: %s x=[%.3f, %.3f]  modes %s->%s",
                    k + 1, K, type(solver).__name__, x0, x1, n_in_list[k], n_out_list[k],
                )
                section_kwargs = dict(kwargs)
                if save_dir and _supports_save_dir(solver.solve_section):
                    section_kwargs["save_dir"] = save_dir
                if cache_only and _supports_cache_only(solver.solve_section):
                    section_kwargs["cache_only"] = cache_only
                if _supports_neff_override(solver.solve_section):
                    neff = self._calibrated_neff(
                        geometry, wavelengths, k, max(n_in_list[k], n_out_list[k]),
                        kwargs, save_dir, cache_only)
                    if neff is not None:
                        section_kwargs["neff_override"] = neff
                # PER-CELL calibration, for sections the section-level flag
                # cannot express -- a tapered body. Supplied by the caller
                # rather than measured here, because the beta for an
                # intermediate taper width has no neighbouring FDTD section to
                # come from: it has to be interpolated from a beta(width) curve
                # the caller builds (see FDTDSolver.section_mode_beta). Keeping
                # that out of the library leaves this hook small and lets the
                # curve be cached/reused however the study needs.
                if (self.cell_neff_fn is not None
                        and _supports_cell_neff_override(solver.solve_section)):
                    cell_neff = self.cell_neff_fn(
                        k, geometry, wavelengths,
                        max(n_in_list[k], n_out_list[k]), x0, x1)
                    if cell_neff is not None:
                        if "neff_override" in section_kwargs:
                            raise ValueError(
                                f"section {k} would be calibrated twice: "
                                "calibration_target='fdtd' produced a section-level "
                                "neff_override AND cell_neff_fn returned a "
                                "per-cell array. They are different "
                                "propagation models (diagonal vs multi-cell); "
                                "return None from cell_neff_fn for sections "
                                "the section-level flag already handles.")
                        section_kwargs["cell_neff_override"] = cell_neff
                with self._mode_reference_for(k):
                    mat = solver.solve_section(
                        geometry, wavelengths, x0, x1,
                        n_modes_in=n_in_list[k], n_modes_out=n_out_list[k],
                        stub_left=stub_left, stub_right=stub_right,
                        **section_kwargs,
                    )
                mat = np.asarray(mat, dtype=complex)

            if cache is not None:
                cache[cache_key] = mat
            if np.isnan(mat).any():
                # Failed backward mode reads near cutoff come back NaN (fdtd.
                # _mark_failed_reads). The cached matrix keeps them; the cascade
                # needs numbers, so they enter it as 0, and the count is reported.
                logger.warning(
                    "Section %d/%d: %d of %d transfer entries are NaN (failed mode "
                    "reads, usually a mode at cutoff); they enter the cascade as 0.",
                    k + 1, K, int(np.isnan(mat).sum()), mat.size)
                mat = np.where(np.isnan(mat), 0, mat)
            mats.append(mat)
        # The per-section matrices behind the cascade this pass returned.
        # Without this the only way to inspect them is to re-issue the
        # solve_section() calls by hand, which is precisely the hand-rolled
        # pattern solve() exists to replace -- and a diagnostic that has to
        # reconstruct the call it is diagnosing can silently diagnose a
        # DIFFERENT call. Replaced, not appended to, on every solve, the same
        # lifecycle as last_calibrations.
        if self.align_interface_gauge:
            mats = self._align_interface_gauges(geometry, wavelengths, mats, kwargs_per_section,
                                                n_in_list, n_out_list)
        if self.stub_correction:
            # After the loop, on copies: the raw matrices above stay what the in-memory
            # cache stores and what mirror pairs transpose, so a mirrored section gets
            # its own correction once rather than inheriting its partner's.
            mats = self._apply_stub_corrections(geometry, mats, kwargs_per_section)
        self.last_section_matrices = list(mats)
        return mats
