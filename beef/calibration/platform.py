# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Per-platform correction of the FDTD grid error against a converged reference mode solver.

Meep's Yee grid propagates each mode on a slightly different beta than the continuum
cross-section does. To first order that error looks like a small material change, so a
small change of the FDTD material can cancel it. This module fits that change once per
(platform, resolution, band) and reuses it for every device on the platform:

1. ``delta_beta = beta_FDTD - beta_ref`` per mode, from the FDTD phase-fit calibration
   (`FDTDSolver.section_mode_beta_details`) and a converged reference mode solve
   (`reference_modes`, meow's local Tidy3D solver by default).
2. ``J = d beta_ref / d p`` from the reference solver by central differences
   (`reference_jacobian`); no FDTD is needed for it.
3. A weighted least-squares fit of ``J dp_equiv = delta_beta`` on the beta DIFFERENCES the
   devices use (`mode_targets`: MMI ``beta_0 - beta_m``, coupler ``beta_even - beta_odd``,
   strip ``beta`` and group index), over several cross-sections at once
   (`fit_platform_correction`). The FDTD sees the reference cross-section with ``p +
   dp_equiv``; running it with the material shifted by ``-dp_equiv`` cancels the error.
4. Verification with one or two FDTD calibrations at the corrected material
   (`refine_with_fdtd`), and a leave-one-out check (`held_out_report`).

Parameters (`PARAMETERS`): ``dn_core`` and ``dn_clad`` (index shifts) and ``width_bias``
(full-width change in µm, applied to every core outline). The correction is passed to
`FDTDSolver(material_correction=PlatformCorrection.material_correction())`.

The fitted record (`PlatformCorrection`) is plain JSON. It is a numerical-dispersion
compensation for one grid, not a statement about the real material.
"""
from __future__ import annotations

import dataclasses
import json
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from ..materials.stack import MaterialStack

#: Parameters the fit and `FDTDSolver(material_correction=...)` understand.
PARAMETERS = ("dn_core", "dn_clad", "width_bias")

#: Central-difference steps for `reference_jacobian`.
DEFAULT_STEPS = {"dn_core": 0.01, "dn_clad": 0.01, "width_bias": 0.01}


# ---------------------------------------------------------------------------
# Reference side: perturbed material and width
# ---------------------------------------------------------------------------

def _shift_meow_material(material, dn: float):
    """A meow material with its index shifted by `dn` (same type for SampledMaterial)."""
    import meow as mw
    if dn == 0.0:
        return material
    if isinstance(material, mw.SampledMaterial):
        return mw.SampledMaterial(name=f"{material.name}_dn{dn:+.6g}",
                                  n=np.asarray(material.n) + dn, params=dict(material.params))
    raise NotImplementedError(
        f"PerturbedStack: cannot shift a {type(material).__name__}; only SampledMaterial")


class PerturbedStack(MaterialStack):
    """`base` with its core and cladding indices shifted by `dn_core` / `dn_clad`.

    For the reference (meow) side only: it rewrites the meow extrusion rules, so an
    `EMESolver` built on it solves the perturbed cross-section. The FDTD side takes the
    same perturbation through `FDTDSolver(material_correction=...)` instead.
    Isotropic, vertical-wall stacks only.
    """

    def __init__(self, base: MaterialStack, dn_core: float = 0.0, dn_clad: float = 0.0):
        self.__dict__.update(base.__dict__)
        if not base.is_isotropic() or base.has_slanted_walls():
            raise NotImplementedError("PerturbedStack: isotropic, vertical-wall stacks only")
        self.base = base
        self.dn_core = float(dn_core)
        self.dn_clad = float(dn_clad)

    def extrusion_rules_at(self, wl: Optional[float] = None) -> dict:
        rules = self.base.extrusion_rules_at(wl)
        out = {}
        for layer, layer_rules in rules.items():
            new = []
            for r in layer_rules:
                # the core rule is the (2, 0) mesh_order-1 entry; every other rule is cladding
                is_core = tuple(layer) == (2, 0) and r.mesh_order == 1
                dn = self.dn_core if is_core else self.dn_clad
                new.append(r.model_copy(update={"material": _shift_meow_material(r.material, dn)}))
            out[layer] = new
        return out

    def core_index(self, wl: float) -> float:
        return self.base.core_index(wl) + self.dn_core

    def clad_index(self, wl: float) -> float:
        return self.base.clad_index(wl) + self.dn_clad

    def cache_key(self) -> dict:
        key = dict(self.base.cache_key())
        key.update(dn_core=self.dn_core, dn_clad=self.dn_clad)
        return key


def offset_polygon(vertices, delta: float):
    """Outline `vertices` grown outward by `delta` µm on every edge (mitre joins).

    A straight strip of width w becomes w + 2*delta wide (and 2*delta longer, which is
    harmless at a section cut that already runs into PML or a neighbouring section).
    Returns a list of (x, y) tuples; `delta=0` returns the input unchanged.
    """
    if delta == 0.0:
        return vertices
    from shapely.geometry import Polygon
    poly = Polygon([(float(x), float(y)) for x, y in vertices])
    if not poly.is_valid:
        poly = poly.buffer(0)
    grown = poly.buffer(float(delta), join_style="mitre", mitre_limit=10.0)
    if grown.is_empty:
        raise ValueError(f"offset_polygon: offset {delta} erased the outline")
    if grown.geom_type != "Polygon":
        grown = max(grown.geoms, key=lambda g: g.area)
    return [tuple(map(float, p)) for p in list(grown.exterior.coords)[:-1]]


class _WidthBiased:
    """Proxy for a DeviceGeometry whose (2, 0) core outlines are widened by `bias` (µm, full
    width) in `section_gds()`; everything else is delegated unchanged."""

    def __init__(self, geometry, bias: float):
        self._geometry = geometry
        self._bias = float(bias)

    def __getattr__(self, name):
        return getattr(self._geometry, name)

    def section_gds(self, *args, **kwargs):
        polys = self._geometry.section_gds(*args, **kwargs)
        out = dict(polys)
        if (2, 0) in out:
            out[(2, 0)] = [offset_polygon(p, self._bias / 2.0) for p in out[(2, 0)]]
        return out


def width_biased(geometry, bias: float):
    """`geometry` with every core outline widened by `bias` µm (full width) for EME/meow."""
    return geometry if bias == 0.0 else _WidthBiased(geometry, bias)


def _mode_labels(mode) -> Tuple[float, float]:
    """(TE fraction, transverse parity) of a meow mode. meow x is the device's in-plane
    transverse axis, so TE-like modes are dominated by Ex. Parity is the overlap of the
    dominant component with its y-mirror (+1 even, -1 odd); the mesh is symmetric."""
    ex, ey = np.asarray(mode.Ex), np.asarray(mode.Ey)
    pe, py = float(np.sum(np.abs(ex) ** 2)), float(np.sum(np.abs(ey) ** 2))
    te = pe / (pe + py) if pe + py > 0 else float("nan")
    c = ex if pe >= py else ey
    norm = float(np.sum(np.abs(c) ** 2))
    parity = float(np.real(np.sum(c * np.conj(c[::-1, :])))) / norm if norm > 0 else float("nan")
    return te, parity


def reference_modes(
    geometry, x0: float, x1: float, wavelengths: Sequence[float], n_modes: int, *,
    material_stack: MaterialStack, oxide_width: float, oxide_height: float, res: float,
    mode_solver: str = "tidy3d", dn_core: float = 0.0, dn_clad: float = 0.0,
    width_bias: float = 0.0, geometry_kwargs: Optional[dict] = None,
) -> Dict[str, np.ndarray]:
    """Mode indices of the cross-section at the middle of [x0, x1], one solve per wavelength.

    Uses `EMESolver.section_modes()` (meow; `mode_solver="tidy3d"` is meow's LOCAL Tidy3D
    mode solver and spends no credits). The material and width perturbations are those of
    `PerturbedStack` / `width_biased`.

    Returns ``{"neff": [n_wl, n_modes], "te_fraction": ..., "parity": ..., "beta": ...}``.
    """
    from ..solvers.eme import EMESolver
    stack = material_stack
    if dn_core or dn_clad:
        stack = PerturbedStack(material_stack, dn_core, dn_clad)
    eme = EMESolver(num_modes=[n_modes], num_cells=[1], lengths=[1.0],
                    oxide_width=oxide_width, oxide_height=oxide_height, res=res,
                    material_stack=stack, mode_solver=mode_solver)
    geom = width_biased(geometry, width_bias)
    mid = 0.5 * (x0 + x1)
    half = min(0.5, 0.5 * (x1 - x0))
    wls = np.asarray(wavelengths, dtype=float)
    neff = np.zeros((len(wls), n_modes), dtype=complex)
    te = np.zeros((len(wls), n_modes))
    par = np.zeros((len(wls), n_modes))
    for i, wl in enumerate(wls):
        modes, _ = eme.section_modes(geom, float(wl), mid - half, mid + half, n_modes,
                                     **(geometry_kwargs or {}))
        for m, mode in enumerate(modes):
            neff[i, m] = complex(mode.neff)
            te[i, m], par[i, m] = _mode_labels(mode)
    return {"neff": neff, "beta": 2 * np.pi * neff.real / wls[:, None],
            "te_fraction": te, "parity": par, "wavelengths": wls}


def reference_jacobian(
    geometry, x0: float, x1: float, wavelengths: Sequence[float], n_modes: int, *,
    params: Sequence[str] = PARAMETERS, steps: Optional[Dict[str, float]] = None,
    **reference_kwargs,
) -> np.ndarray:
    """``d beta / d p`` ([n_wl, n_modes, len(params)], rad/µm per unit p) by central differences
    of `reference_modes`. Modes are matched by order (sorted n_eff); keep the steps small
    enough that no two modes cross."""
    steps = {**DEFAULT_STEPS, **(steps or {})}
    wls = np.asarray(wavelengths, dtype=float)
    jac = np.zeros((len(wls), n_modes, len(params)))
    for k, p in enumerate(params):
        if p not in PARAMETERS:
            raise ValueError(f"unknown parameter {p!r}; expected one of {PARAMETERS}")
        h = float(steps[p])
        plus = reference_modes(geometry, x0, x1, wls, n_modes, **{**reference_kwargs, p: +h})
        minus = reference_modes(geometry, x0, x1, wls, n_modes, **{**reference_kwargs, p: -h})
        jac[:, :, k] = (plus["beta"] - minus["beta"]) / (2 * h)
    return jac


# ---------------------------------------------------------------------------
# Targets: linear functionals of beta[n_wl, n_modes]
# ---------------------------------------------------------------------------

@dataclasses.dataclass
class Target:
    """One scalar the fit matches: ``sum(coeffs * beta)`` (rad/µm), with a weight."""

    name: str
    coeffs: np.ndarray          # [n_wl, n_modes]
    weight: float = 1.0

    def __call__(self, beta: np.ndarray) -> float:
        return float(np.sum(self.coeffs * beta))


def _derivative_operator(wavelengths: np.ndarray, degree: int = 2) -> np.ndarray:
    """[n_wl, n_wl] matrix D with ``D @ f ~ df/dlambda`` from a degree-`degree` least-squares
    polynomial (the FP pipeline fits beta(lambda) with degree 2)."""
    wl = np.asarray(wavelengths, dtype=float)
    deg = min(degree, len(wl) - 1)
    if deg < 1:
        raise ValueError("group-index targets need at least two wavelengths")
    x = wl - wl.mean()
    V = np.vander(x, deg + 1)                 # columns x^deg ... x^0
    dV = np.zeros_like(V)
    for j in range(deg):                      # d/dx x^(deg-j) = (deg-j) x^(deg-j-1)
        dV[:, j] = (deg - j) * x ** (deg - j - 1)
    return dV @ np.linalg.pinv(V)


def group_index(beta: np.ndarray, wavelengths: np.ndarray, degree: int = 2) -> np.ndarray:
    """n_g = -lambda^2/(2 pi) d beta/d lambda per mode, from a degree-`degree` fit."""
    wl = np.asarray(wavelengths, dtype=float)
    D = _derivative_operator(wl, degree)
    return -(wl[:, None] ** 2) / (2 * np.pi) * (D @ beta)


def mode_targets(kind: str, wavelengths: Sequence[float], n_modes: int,
                 mode_weights: Optional[Sequence[float]] = None,
                 group_index_weight: float = 1.0, degree: int = 2) -> List[Target]:
    """The beta combinations a device uses, as `Target`s.

    kind:
        ``"mmi"``: ``beta_0 - beta_m`` for m >= 1 (sets the self-imaging length), weight
            ``mode_weights[m]`` (power carried by mode m; default 1).
        ``"coupler"``: ``beta_0 - beta_1`` (sets the coupling length).
        ``"strip"``: ``beta_m`` and the group index as ``beta_g = 2 pi n_g / lambda``
            (sets a resonator's FSR), weight ``mode_weights[m]`` and ``group_index_weight``.
        ``"absolute"``: ``beta_m`` per mode.
    One target per wavelength and combination.
    """
    wl = np.asarray(wavelengths, dtype=float)
    n_wl = len(wl)
    w = np.ones(n_modes) if mode_weights is None else np.asarray(mode_weights, dtype=float)
    out: List[Target] = []

    def unit(i, m, s=1.0):
        c = np.zeros((n_wl, n_modes))
        c[i, m] = s
        return c

    if kind == "mmi":
        for i in range(n_wl):
            for m in range(1, n_modes):
                out.append(Target(f"b0-b{m}@{wl[i]:.4f}", unit(i, 0) - unit(i, m), float(w[m])))
    elif kind == "coupler":
        if n_modes < 2:
            raise ValueError("coupler targets need two modes")
        for i in range(n_wl):
            out.append(Target(f"b0-b1@{wl[i]:.4f}", unit(i, 0) - unit(i, 1), 1.0))
    elif kind in ("strip", "absolute"):
        for i in range(n_wl):
            for m in range(n_modes):
                out.append(Target(f"b{m}@{wl[i]:.4f}", unit(i, m), float(w[m])))
        if kind == "strip" and group_index_weight > 0 and n_wl >= 2:
            D = _derivative_operator(wl, degree)
            for m in range(n_modes):
                for i in range(n_wl):
                    # beta_g = 2 pi n_g / lambda = -lambda * d beta / d lambda
                    c = np.zeros((n_wl, n_modes))
                    c[:, m] = -wl[i] * D[i, :]
                    out.append(Target(f"bg{m}@{wl[i]:.4f}", c, float(w[m]) * group_index_weight))
    else:
        raise ValueError(f"unknown target kind {kind!r}")
    return out


# ---------------------------------------------------------------------------
# Fit
# ---------------------------------------------------------------------------

@dataclasses.dataclass
class CrossSectionData:
    """Everything the fit needs about one training cross-section.

    beta_ref, beta_fdtd: [n_wl, n_modes] rad/µm (same wavelengths, same mode order).
    jac: [n_wl, n_modes, n_params] = d beta_ref / d p for `params` (in that order).
    targets: the `Target`s to match (see `mode_targets`).
    """

    name: str
    wavelengths: np.ndarray
    beta_ref: np.ndarray
    beta_fdtd: np.ndarray
    jac: np.ndarray
    targets: List[Target]

    def rows(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(A [n_t, P], r [n_t], w [n_t]): ``A dp ~ r`` with r = T(beta_fdtd - beta_ref)."""
        d = self.beta_fdtd - self.beta_ref
        A = np.array([np.einsum("ij,ijk->k", t.coeffs, self.jac) for t in self.targets])
        r = np.array([t(d) for t in self.targets])
        w = np.array([t.weight for t in self.targets])
        return A.reshape(len(self.targets), self.jac.shape[-1]), r, w


def _solve_weighted(A: np.ndarray, r: np.ndarray, w: np.ndarray, ridge: float = 0.0) -> np.ndarray:
    """argmin sum w (A dp - r)^2 + ridge |dp_scaled|^2, columns scaled for conditioning."""
    sw = np.sqrt(np.clip(w, 0.0, None))
    As, rs = A * sw[:, None], r * sw
    scale = np.linalg.norm(As, axis=0)
    scale[scale == 0] = 1.0
    An = As / scale
    if ridge > 0:
        An = np.vstack([An, np.sqrt(ridge) * np.eye(An.shape[1])])
        rs = np.concatenate([rs, np.zeros(An.shape[1])])
    x, *_ = np.linalg.lstsq(An, rs, rcond=None)
    return x / scale


def _leftover(data: CrossSectionData, dp_equiv: np.ndarray) -> Dict[str, Any]:
    """Residual of one cross-section after the correction: per target and per mode."""
    A, r, w = data.rows()
    res_t = r - A @ dp_equiv
    per_mode = data.beta_fdtd - data.beta_ref - data.jac @ dp_equiv     # [n_wl, n_modes]
    return {
        "targets_rms_before": float(np.sqrt(np.average(r ** 2, weights=w))) if w.sum() else 0.0,
        "targets_rms_after": float(np.sqrt(np.average(res_t ** 2, weights=w))) if w.sum() else 0.0,
        "targets_max_before": float(np.max(np.abs(r))) if r.size else 0.0,
        "targets_max_after": float(np.max(np.abs(res_t))) if r.size else 0.0,
        "per_mode_rms_before": np.sqrt(np.mean((data.beta_fdtd - data.beta_ref) ** 2, axis=0)).tolist(),
        "per_mode_rms_after": np.sqrt(np.mean(per_mode ** 2, axis=0)).tolist(),
    }


@dataclasses.dataclass
class PlatformCorrection:
    """A fitted grid-error correction for one (platform, resolution, band).

    dp_equiv: the FDTD behaves like the reference cross-section with ``p + dp_equiv``.
    correction: what to apply to the FDTD material, ``-dp_equiv`` after refinement.
    """

    platform: str
    resolution: float
    band: Tuple[float, float]
    params: Tuple[str, ...]
    dp_equiv: List[float]
    correction: List[float]
    training: List[str]
    leftover: Dict[str, Any] = dataclasses.field(default_factory=dict)
    held_out: Dict[str, Any] = dataclasses.field(default_factory=dict)
    iterations: List[Dict[str, Any]] = dataclasses.field(default_factory=list)
    notes: str = ""

    def material_correction(self) -> Dict[str, float]:
        """The dict `FDTDSolver(material_correction=...)` takes."""
        return {p: float(v) for p, v in zip(self.params, self.correction)}

    def to_dict(self) -> Dict[str, Any]:
        d = dataclasses.asdict(self)
        d["band"] = list(self.band)
        d["params"] = list(self.params)
        return json.loads(json.dumps(d, default=_json_default))

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "PlatformCorrection":
        d = dict(d)
        d["band"] = tuple(d["band"])
        d["params"] = tuple(d["params"])
        return cls(**d)

    def save(self, path: str) -> None:
        with open(path, "w") as f:
            json.dump(self.to_dict(), f, indent=2)

    @classmethod
    def load(cls, path: str) -> "PlatformCorrection":
        with open(path) as f:
            return cls.from_dict(json.load(f))


def _json_default(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.generic):
        return o.item()
    raise TypeError(type(o))


def fit_platform_correction(
    data: Sequence[CrossSectionData], *, platform: str, resolution: float,
    band: Tuple[float, float], params: Sequence[str] = PARAMETERS, ridge: float = 0.0,
    cross_section_weights: Optional[Dict[str, float]] = None, notes: str = "",
) -> PlatformCorrection:
    """Weighted least squares for ``dp_equiv`` over every target of every cross-section.

    Each cross-section's rows are normalised by its row count before stacking, so a 16-mode
    MMI does not outvote a single-mode strip by sheer number of targets; pass
    `cross_section_weights` to weight them on purpose.
    """
    params = tuple(params)
    As, rs, ws = [], [], []
    for d in data:
        if d.jac.shape[-1] != len(params):
            raise ValueError(f"{d.name}: jac has {d.jac.shape[-1]} params, expected {len(params)}")
        A, r, w = d.rows()
        cw = (cross_section_weights or {}).get(d.name, 1.0)
        As.append(A)
        rs.append(r)
        ws.append(w * cw / max(w.sum(), 1e-300))
    dp_equiv = _solve_weighted(np.vstack(As), np.concatenate(rs), np.concatenate(ws), ridge)
    return PlatformCorrection(
        platform=platform, resolution=float(resolution), band=tuple(map(float, band)),
        params=params, dp_equiv=dp_equiv.tolist(), correction=(-dp_equiv).tolist(),
        training=[d.name for d in data],
        leftover={d.name: _leftover(d, dp_equiv) for d in data}, notes=notes,
    )


#: Plausibility scale of each parameter: 0.5% of the silicon / silica index and 1 nm of
#: width. The ridge in `fit_constrained_correction` pulls toward 0 in these units, and
#: `is_plausible` uses them as the bound.
PLAUSIBLE_SCALE = {"dn_core": 0.0175, "dn_clad": 0.0072, "width_bias": 0.001}


def differential_targets(kind: str, wavelengths: Sequence[float], n_modes: int,
                         modes: Optional[Sequence[int]] = None) -> List[Target]:
    """Differential beta targets (``beta_0 - beta_m``), the quantities a coupler (`kind`
    ``"coupler"``, m = 1) or an MMI/taper (``"mmi"``, m in `modes`, default all >= 1) uses.
    For `fit_constrained_correction`'s constraints."""
    wl = np.asarray(wavelengths, dtype=float)
    ms = [1] if kind == "coupler" else list(range(1, n_modes) if modes is None else modes)
    out = []
    for m in ms:
        for i in range(len(wl)):
            c = np.zeros((len(wl), n_modes))
            c[i, 0], c[i, m] = 1.0, -1.0
            out.append(Target(f"b0-b{m}@{wl[i]:.4f}", c, 1.0))
    return out


def differential_tolerance(data: CrossSectionData, targets: Sequence[Target],
                           factor: float = 2.0, noise: float = 0.0) -> float:
    """Absolute tolerance (rad/µm) on the corrected differential error:
    ``max(factor * max|before|, noise)``, where ``before`` is the uncorrected FDTD error of
    `targets` and `noise` the reference's own uncertainty on the same differential."""
    d = data.beta_fdtd - data.beta_ref
    before = max((abs(t(d)) for t in targets), default=0.0)
    return max(float(factor) * before, float(noise))


def fit_constrained_correction(
    data: Sequence[CrossSectionData], constraints: Optional[Dict[str, Tuple[Sequence[Target], float]]] = None,
    *, platform: str, resolution: float, band: Tuple[float, float],
    params: Sequence[str] = PARAMETERS, fit_params: Optional[Sequence[str]] = None,
    ridge: float = 1e-6, notes: str = "",
) -> PlatformCorrection:
    """Weighted least squares on the absolute targets of `data` (e.g. ``mode_targets(
    "absolute", ...)``), subject to ``|T(beta_FDTD - beta_ref) - T(J dp)| <= tol`` for every
    differential target T of ``constraints[name] = (targets, tol)``.

    Only `fit_params` (default all) are free; the others stay 0. `ridge` pulls toward 0 in
    `PLAUSIBLE_SCALE` units, which picks the smallest correction among near-equivalent ones.
    Rows are normalised per cross-section as in `fit_platform_correction`. Solved with
    SLSQP (scipy). The leftover records ``diff_max_before/after`` and ``diff_tol`` per
    constrained cross-section."""
    from scipy.optimize import minimize
    params = tuple(params)
    free = np.array([p in (fit_params or params) for p in params])
    sc = np.array([PLAUSIBLE_SCALE.get(p, 1.0) for p in params])[free]
    by_name = {d.name: d for d in data}
    As, rs, ws = [], [], []
    for d in data:
        A, r, w = d.rows()
        As.append(A[:, free]); rs.append(r); ws.append(w / max(w.sum(), 1e-300))
    A, r, w = np.vstack(As), np.concatenate(rs), np.concatenate(ws)
    Cs, cs, ts = [], [], []
    for name, (targets, tol) in (constraints or {}).items():
        d = by_name[name]
        dd = d.beta_fdtd - d.beta_ref
        for t in targets:
            Cs.append(np.einsum("ij,ijk->k", t.coeffs, d.jac)[free])
            cs.append(t(dd))
            ts.append(float(tol))
    cons = []
    if Cs:
        C, c, tol = np.array(Cs) * sc, np.array(cs), np.array(ts)
        cons = [{"type": "ineq", "fun": lambda z: tol - (c - C @ z), "jac": lambda z: C},
                {"type": "ineq", "fun": lambda z: tol + (c - C @ z), "jac": lambda z: -C}]
    As_ = A * sc

    def obj(z):
        e = As_ @ z - r
        return float(np.sum(w * e ** 2) + ridge * np.sum(z ** 2))

    def grad(z):
        return 2 * As_.T @ (w * (As_ @ z - r)) + 2 * ridge * z

    res = minimize(obj, np.zeros(free.sum()), jac=grad, constraints=cons, method="SLSQP",
                   options={"maxiter": 1000, "ftol": 1e-16})
    if not res.success:
        raise RuntimeError(f"fit_constrained_correction: {res.message}")
    dp = np.zeros(len(params))
    dp[free] = res.x * sc
    leftover = {d.name: _leftover(d, dp) for d in data}
    for name, (targets, tol) in (constraints or {}).items():
        d = by_name[name]
        before = d.beta_fdtd - d.beta_ref
        after = before - d.jac @ dp
        leftover[name].update(
            diff_max_before=max(abs(t(before)) for t in targets),
            diff_max_after=max(abs(t(after)) for t in targets), diff_tol=float(tol))
    return PlatformCorrection(
        platform=platform, resolution=float(resolution), band=tuple(map(float, band)),
        params=params, dp_equiv=dp.tolist(), correction=(-dp).tolist(),
        training=[d.name for d in data], leftover=leftover, notes=notes)


def is_plausible(correction: PlatformCorrection, factor: float = 1.0) -> bool:
    """True when every |correction| is within `factor` x `PLAUSIBLE_SCALE` (0.5% of the
    index, 1 nm of width): small enough to read as grid-error compensation, not a new
    material."""
    return all(abs(v) <= factor * PLAUSIBLE_SCALE.get(p, np.inf)
               for p, v in zip(correction.params, correction.correction))


def held_out_report(data: Sequence[CrossSectionData], **fit_kwargs) -> Dict[str, Any]:
    """Leave-one-out: for each cross-section, fit on the others and report its leftover.

    ``ratio`` = held-out targets rms after / before; near 0 means the correction transfers
    to a geometry it was not fitted on, near (or above) 1 means it does not.
    """
    out: Dict[str, Any] = {}
    for k, held in enumerate(data):
        rest = [d for j, d in enumerate(data) if j != k]
        if not rest:
            continue
        fit = fit_platform_correction(rest, **fit_kwargs)
        lo = _leftover(held, np.asarray(fit.dp_equiv))
        before = lo["targets_rms_before"]
        lo["ratio"] = lo["targets_rms_after"] / before if before > 0 else float("nan")
        lo["dp_equiv"] = fit.dp_equiv
        lo["trained_on"] = fit.training
        out[held.name] = lo
    return out


def stub_phase(beta_ref, beta_fdtd, length) -> np.ndarray:
    """Per-mode stub phase correction ``exp(i (beta_ref - beta_FDTD) * length)``.

    Multiplying an FDTD-measured coefficient by this moves `length` µm of straight guide
    (constant cross-section) from the FDTD grid's beta onto the reference beta; same sign
    as meow's ``exp(+2j pi n L / lambda)``. Shapes broadcast ([n_wl], [n_wl, n_modes]...).
    """
    return np.exp(1j * (np.asarray(beta_ref) - np.asarray(beta_fdtd)) * np.asarray(length))


def predict_fdtd_beta(beta_ref: np.ndarray, jac: np.ndarray, dp_equiv: Sequence[float]) -> np.ndarray:
    """Grid-error model, linear form: ``beta_FDTD ~ beta_ref + J dp_equiv``. The nonlinear
    form is `reference_modes(..., **dict(zip(params, dp_equiv)))`."""
    return np.asarray(beta_ref) + np.asarray(jac) @ np.asarray(dp_equiv, dtype=float)


def refine_with_fdtd(
    correction: PlatformCorrection, data: Sequence[CrossSectionData],
    measure: Callable[[Dict[str, float]], Dict[str, np.ndarray]], max_iter: int = 2,
    tol: float = 0.0,
) -> PlatformCorrection:
    """Verify (and secant-update) a correction with real FDTD calibrations.

    `measure(material_correction)` runs the FDTD calibration of (some of) the training
    cross-sections with that correction and returns ``{name: beta_fdtd [n_wl, n_modes]}``.
    With the reference Jacobian as the secant slope, each iteration sets
    ``correction -= lstsq(A, T(beta_fdtd_corrected - beta_ref))``. Stops after `max_iter`
    FDTD rounds or when the weighted target rms drops below `tol`.
    """
    corr = np.asarray(correction.correction, dtype=float)
    by_name = {d.name: d for d in data}
    iterations = list(correction.iterations)
    for _ in range(max_iter):
        measured = measure({p: float(v) for p, v in zip(correction.params, corr)})
        As, rs, ws = [], [], []
        for name, beta in measured.items():
            d = by_name[name]
            dd = dataclasses.replace(d, beta_fdtd=np.asarray(beta))
            A, r, w = dd.rows()
            As.append(A)
            rs.append(r)
            ws.append(w / max(w.sum(), 1e-300))
        A, r, w = np.vstack(As), np.concatenate(rs), np.concatenate(ws)
        rms = float(np.sqrt(np.average(r ** 2, weights=w)))
        iterations.append({"correction": corr.tolist(), "targets_rms": rms,
                           "measured": sorted(measured)})
        if rms <= tol:
            break
        corr = corr - _solve_weighted(A, r, w)
    return dataclasses.replace(correction, correction=corr.tolist(), iterations=iterations)
