# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Flexcompute Tidy3D as a BEEF FDTD section solver (`Tidy3DFDTDSolver`).

A fourth FDTD backend next to the MEEP `FDTDSolver`, the JAX `FDTDXSolver` and Ansys
`LumericalFDTDSolver`, with the same `solve_section()` contract and section layout, so
`HybridSolver` can mix them and sections can be cross-checked solver against solver. The
FDTD runs on Flexcompute's servers and is billed in FlexCredits (FC) to the account whose
API key tidy3d finds: `tidy3d configure --apikey=...` (the user's own tidy3d config) or the
`SIMCLOUD_APIKEY` environment variable. BEEF never stores, logs or caches the key.

Costs: every run is uploaded, its estimated cost checked against `max_credits_per_run`
(over it the task is deleted unrun and `Tidy3DCostError` raised), then started; the
estimated and billed credits of each task are kept in `Tidy3DFDTDSolver.tasks`. Cached
results (BEEF's result cache, `save_dir=`) cost nothing.

Supports 3-D FDTD and planar 2-D FDTD, uniform and automatic grids, and frozen or
dispersive materials. The section, full-device and reflection methods share the same
scene builder. `section_mode_neff` and `section_mode_fields` use Tidy3D's local mode solver.

Conventions: entries are a_measured / a_norm of tidy3d `ModeMonitor` amplitudes (forward
"+" or backward "-" by launch direction) at BEEF's normalization plane (`monitor_margin`
from the launch edge) and measure plane, each mode put into one fixed phase convention
(FDTDX's `_mode_gauge`: every monitor solves its own modes, whose sign is arbitrary), in
the caller's wavelength order; no conjugate (`CONJUGATE`, checked on a straight strip).
"""
from __future__ import annotations

import contextlib
import math
import os
import tempfile
import time
from functools import lru_cache
from typing import Any, Dict, List, Optional, Sequence

import numpy as np

from ..geometry.sidewall import (check_lean_symmetry, is_vertical, sheared_prism_mesh, stack_has_leaning_walls,
                                 stack_has_slanted_walls, tilt_radians)
from ..materials.stack import DiagEps, FullEps, MaterialStack, SOI_160, layered_stack_key
from .._log import get_logger
from .fdtdx_solver import _WG_LAYER, FDTDXSolver
from .lumerical_solver import LumericalFDTDSolver

logger = get_logger(__name__)


class Tidy3DCostError(RuntimeError):
    """A run's estimated cost is above the solver's `max_credits_per_run`."""


def _td():
    try:
        import tidy3d as td
    except ImportError as exc:          # pragma: no cover - depends on the environment
        raise ImportError("Tidy3DFDTDSolver needs tidy3d: pip install 'beef[tidy3d]'") from exc
    return td


def _web():
    """tidy3d.web (a function, so tests can replace the server with a fake)."""
    from tidy3d import web
    return web


@lru_cache(maxsize=128)
def _frozen_medium(eps):
    """Non-dispersive tidy3d medium of one layer-table permittivity: a float, a `DiagEps`
    (diagonal anisotropy along the device = simulation axes, BEEF #29) or a `FullEps`
    (td.FullyAnisotropicMedium, BEEF #30)."""
    td = _td()
    if isinstance(eps, FullEps):        # rotated crystal (BEEF #30): the device-frame tensor
        return td.FullyAnisotropicMedium(permittivity=eps.matrix().tolist())
    if isinstance(eps, DiagEps):
        return td.AnisotropicMedium(**{a: td.Medium(permittivity=float(np.real(v)))
                                       for a, v in zip(("xx", "yy", "zz"), eps)})
    return td.Medium(permittivity=float(np.real(eps)))


def _fit_medium(wavelengths, eps_values):
    """Fit the stack's sampled permittivity to a native Tidy3D medium."""
    td = _td()
    eps = np.asarray(eps_values, complex)
    if not np.all(np.isfinite(eps)) or np.any(eps.imag < 0):
        raise ValueError("Tidy3DFDTDSolver: dispersive permittivity samples must be finite and passive")
    if np.all(eps == eps[0]) and eps[0].imag == 0:
        return td.Medium(permittivity=float(eps[0].real))
    from tidy3d.plugins.dispersion import AdvancedFastFitterParam, FastDispersionFitter

    wl = np.asarray(wavelengths)
    n_complex = np.sqrt(eps)
    fitter = FastDispersionFitter(wvl_um=wl, n_data=n_complex.real, k_data=n_complex.imag)
    medium, _ = fitter.fit(max_num_poles=4, tolerance_rms=1e-5,
                           advanced_param=AdvancedFastFitterParam(show_progress=False))
    freqs = td.C_0 / wl
    error = float(np.max(np.abs(np.sqrt(medium.eps_model(freqs)) - n_complex)))
    if not np.isfinite(error) or error > 5e-4:
        raise ValueError(f"Tidy3DFDTDSolver: dispersive material fit over {wl[0]:.4g}–{wl[-1]:.4g} um "
                         f"has max complex-index error {error:.3g} (limit 5e-4)")
    return medium.updated_copy(frequency_range=(float(freqs.min()), float(freqs.max())))


def check_tidy3d(verbose: bool = True) -> Dict[str, Any]:
    """Setup check for the Tidy3D backend: tidy3d version, whether an API key is found (never
    the key itself) and the account's FlexCredit balance. Costs nothing."""
    out: Dict[str, Any] = {}
    td = _td()
    out["tidy3d_version"] = td.__version__
    try:
        from tidy3d.web.core.http_util import api_key
        out["api_key_found"] = bool(api_key())
    except Exception:                    # noqa: BLE001 - key lookup moved between versions
        out["api_key_found"] = None
    try:
        acc = _web().account(verbose=False)
        for f in ("credit", "credit_expiration", "allowance_current_cycle_amount",
                  "allowance_current_cycle_end_date", "daily_free_simulation_counts"):
            if hasattr(acc, f):
                out[f] = getattr(acc, f)
    except Exception as exc:             # noqa: BLE001 - report, do not raise
        out["account_error"] = f"{type(exc).__name__}: {exc}"
    if verbose:
        for k, v in out.items():
            print(f"{k}: {v}")
        if not out.get("api_key_found"):
            print("No API key: run `tidy3d configure --apikey=YOUR_KEY` (or set SIMCLOUD_APIKEY).")
    return out


class Tidy3DFDTDSolver:
    """Tidy3D FDTD section solver. Same role, units and section layout as ``FDTDSolver``.

    Args:
        res: cells per um. ``mesh="uniform"`` (default): cubic cells of 1/res um everywhere,
            comparable with MEEP / FDTDX / Lumerical at the same res; ``mesh="auto"``:
            tidy3d's non-uniform auto grid at ``min_steps_per_wvl``.
        sim_width, sim_height: y / z span of the domain inside the PML (um).
        dpml: PML thickness (um), converted to PML layers at `res` (tidy3d puts the PML
            outside the simulation box, as Lumerical).
        source_margin, monitor_margin: as ``FDTDSolver``.
        num_input_modes, num_output_modes, output_monitor_centers, output_monitor_widths:
            full-device ``solve()`` ports, as ``FDTDSolver``.
        three_d: False uses an x-y plane with a z-invariant core and cladding.
        material_stack: plain stack, or for 3-D a layered one (``fdtdx_layers``). A diagonally
            anisotropic core (BEEF #29; a ``DiagEps`` layer) is a ``td.AnisotropicMedium``, a rotated
            crystal (BEEF #30; a ``FullEps``) a ``td.FullyAnisotropicMedium``.
        dispersive: fit passive pole-residue media from the stack's wavelength-dependent
            permittivity. False or None freezes the indices at the band mean. Isotropic stacks
            only.
        subpixel: tidy3d's subpixel averaging at material edges; False draws staircase edges.
        y_symmetry, z_symmetry: None (default), "symmetric" or "anti-symmetric": a symmetry plane
            at y = 0 (z = 0), halving the domain (and the cost) each, as LumericalFDTDSolver. Only for
            geometries, stacks, ports and modes mirror-symmetric about that plane. For an
            x-propagating TE mode (Ey dominant): y_symmetry="anti-symmetric", z_symmetry="symmetric"
            (z only for a z-symmetric stack).
        min_steps_per_wvl: grid density of ``mesh="auto"``.
        run_time, run_time_factor, group_index_guess: run time, as the other solvers
            (``run_time_factor * (pulse + transit)`` unless `run_time` is given, in s).
        shutoff: tidy3d's early stop (field energy decay), default 1e-5 (Lumerical's
            auto shutoff default). The billed cost is pro-rated when it stops early.
        source_num_freqs: frequencies tidy3d solves the source mode at (1: the centre).
        mode_subpixel: subpixel averaging in the LOCAL mode solver of the mode methods
            (section_mode_neff / _fields; the server's FDTD always has it with subpixel=True). Needs
            the `tidy3d-extras` package (same version as tidy3d). Off by default: on macOS conda
            envs tidy3d-extras' OpenMP runtime can clash with the env's ("OMP: Error #15", the
            worker aborts). Off forces tidy3d's local staircase solve even when tidy3d-extras is
            installed. On a 0.5 x 0.16 um strip at res 25 it moves n_eff from 2.239 (staircase) to
            2.212; the FDTD's own beta (2.219) differs from both by grid dispersion.
        max_credits_per_run: largest estimated FlexCredit cost of one run that is started
            (None: no limit). Above it the task is deleted unrun and Tidy3DCostError raised.
        task_folder: folder of the tasks in the tidy3d web account.
        keep_data: folder to keep each run's .hdf5 results in (None: a temp dir, deleted).
        verbose: tidy3d's own progress output.
    """

    SECTION_PAD = LumericalFDTDSolver.SECTION_PAD
    SOURCE_GAP_CELLS = LumericalFDTDSolver.SOURCE_GAP_CELLS
    MIN_SOURCE_BANDWIDTH = LumericalFDTDSolver.MIN_SOURCE_BANDWIDTH
    # tidy3d's a_mea / a_norm vs BEEF's exp(+i beta L). Checked 2026-12-07 (tidy3d 2.12, server
    # run, res 20): a straight 0.5 x 0.16 um strip gives |T| 0.9997-1.0002 forward and reverse
    # and a phase growing as +beta L (group index 4.03 from the phase slope over 1.5-1.6 um),
    # so no conjugate (as MEEP and Lumerical; FDTDX needs one)
    CONJUGATE = False

    def __init__(
        self,
        res: float = 25.0,
        sim_width: float = 3.0,
        sim_height: float = 2.0,
        dpml: float = 0.5,
        source_margin: float = 0.25,
        monitor_margin: float = 0.25,
        num_input_modes: int = 1,
        num_output_modes: int = 1,
        output_monitor_centers: Optional[Sequence[float]] = None,
        output_monitor_widths: Optional[Sequence[float]] = None,
        three_d: bool = True,
        material_stack: MaterialStack = SOI_160,
        dispersive: Optional[bool] = False,
        mesh: str = "uniform",
        min_steps_per_wvl: int = 20,
        subpixel: bool = True,
        y_symmetry: Optional[str] = None,
        z_symmetry: Optional[str] = None,
        half_domain_aperture: bool = False,
        run_time: Optional[float] = None,
        run_time_factor: float = 3.0,
        group_index_guess: float = 4.5,
        shutoff: float = 1e-5,
        source_num_freqs: int = 1,
        mode_subpixel: bool = False,
        max_credits_per_run: Optional[float] = 5.0,
        task_folder: str = "beef",
        keep_data: Optional[str] = None,
        verbose: bool = False,
    ):
        for name, v in (("y_symmetry", y_symmetry), ("z_symmetry", z_symmetry)):
            if v not in (None, "symmetric", "anti-symmetric"):
                raise ValueError(f"{name} must be None, 'symmetric' or 'anti-symmetric', got {v!r}")
        if not three_d:
            if z_symmetry is not None:
                raise NotImplementedError("Tidy3DFDTDSolver: z_symmetry requires three_d=True")
            if getattr(material_stack, "fdtdx_layers", None) is not None:
                raise NotImplementedError("Tidy3DFDTDSolver: layered material stacks require three_d=True")
            if stack_has_slanted_walls(material_stack):
                raise NotImplementedError("Tidy3DFDTDSolver: angled or leaning sidewalls require three_d=True")
        check_lean_symmetry(material_stack, y=y_symmetry is not None, z=z_symmetry is not None,
                            where="Tidy3DFDTDSolver")
        if mesh not in ("uniform", "auto"):
            raise ValueError(f"mesh must be 'uniform' or 'auto', got {mesh!r}")
        if source_margin <= 0:
            raise ValueError("source_margin must be > 0 (the mode source cannot sit on the PML).")
        self.res = float(res)
        self.d = 1.0 / self.res
        self.sim_width, self.sim_height, self.dpml = float(sim_width), float(sim_height), float(dpml)
        self.source_margin, self.monitor_margin = float(source_margin), float(monitor_margin)
        self.num_input_modes, self.num_output_modes = int(num_input_modes), int(num_output_modes)
        self.output_monitor_centers = list(output_monitor_centers) if output_monitor_centers is not None else []
        self.output_monitor_widths = list(output_monitor_widths) if output_monitor_widths is not None else None
        self.three_d = bool(three_d)
        self.material_stack = material_stack
        if dispersive and hasattr(material_stack, "require_isotropic"):
            # diagonal anisotropy (BEEF #29): frozen td.AnisotropicMedium only
            material_stack.require_isotropic("Tidy3DFDTDSolver(dispersive=True)")
        self.dispersive = bool(dispersive)
        self.mesh, self.min_steps_per_wvl, self.subpixel = mesh, int(min_steps_per_wvl), bool(subpixel)
        self.y_symmetry, self.z_symmetry = y_symmetry, z_symmetry
        self.half_domain_aperture = bool(half_domain_aperture)
        self.run_time, self.run_time_factor = run_time, float(run_time_factor)
        self.group_index_guess, self.shutoff = float(group_index_guess), float(shutoff)
        self.source_num_freqs = int(source_num_freqs)
        self.mode_subpixel = bool(mode_subpixel)
        self.max_credits_per_run = None if max_credits_per_run is None else float(max_credits_per_run)
        self.task_folder, self.keep_data, self.verbose = task_folder, keep_data, bool(verbose)
        self.waveguide_length = max(self.source_margin, self.monitor_margin) + 0.25
        self.tasks: List[Dict[str, Any]] = []     # one entry per server run: id, name, credits

    # ------------------------------------------------------------------
    # Layout, materials, run time: shared with LumericalFDTDSolver / FDTDXSolver
    # ------------------------------------------------------------------
    section_layout = LumericalFDTDSolver.section_layout
    _port_layout = FDTDXSolver._port_layout
    _check_port = staticmethod(FDTDXSolver._check_port)
    _cached = staticmethod(FDTDXSolver._cached)
    _measure_width = FDTDXSolver._measure_width
    _eps = LumericalFDTDSolver._eps
    _layers_at = LumericalFDTDSolver._layers_at
    _section_polygons = LumericalFDTDSolver._section_polygons
    _resolved_run_time = LumericalFDTDSolver._resolved_run_time
    _whole = LumericalFDTDSolver._whole

    def _grid_key(self) -> Dict[str, Any]:
        return {"pad_cells": int(round(self._whole(self.SECTION_PAD) / self.d)), "whole_spans": True,
                "source_gap_cells": self.SOURCE_GAP_CELLS, "mode_gauge": "fdtdx"}

    def _version_key(self, wavelengths=1.55) -> Dict[str, Any]:
        """What the cache key adds: settings that change results, and the tidy3d version (not
        the account or the key)."""
        try:
            version = _td().__version__
        except ImportError:
            version = "unknown"
        key = {"mesh": self.mesh, "min_steps_per_wvl": self.min_steps_per_wvl, "subpixel": self.subpixel,
               "shutoff": self.shutoff, "source_num_freqs": self.source_num_freqs, "tidy3d": version,
               "material_stack": layered_stack_key(self.material_stack)}
        if self.dispersive:
            key["dispersion"] = "sampled-pole-residue-v1"
        if not self.three_d:
            key["dimensions"] = 2
        if stack_has_slanted_walls(self.material_stack, float(np.mean(wavelengths))):
            key["sidewall_geometry"] = "union-before-extrusion-v1"
            if stack_has_leaning_walls(self.material_stack, float(np.mean(wavelengths))):
                key["wall_lean_geometry"] = "sheared-mesh-v1"
        return key

    @staticmethod
    def _freqs(wavelengths) -> np.ndarray:
        return _td().C_0 / np.asarray(wavelengths, float)          # um / s over um: Hz

    # ------------------------------------------------------------------
    # Scene
    # ------------------------------------------------------------------
    def _domain(self, x0, x1, stub_left, stub_right, pad=None):
        """(lo, x_min, x_max): the layout origin and the domain's x-extent inside the PML,
        padded by whole cells so planes at whole-cell offsets from lo sit on grid lines."""
        lo, hi = x0 - stub_left, x1 + stub_right
        pad = self._whole(self.SECTION_PAD) if pad is None else pad
        x_min = lo - pad
        return lo, x_min, x_min + self._whole(hi + pad - x_min)

    def _dispersion_wavelengths(self, wl) -> tuple:
        """Cover the requested frequencies and the significant bandwidth of the pulse."""
        lo, hi = self._source_time(wl).frequency_range(num_fwidth=2)
        if lo <= 0:
            raise ValueError("Tidy3DFDTDSolver: dispersive source band must stay above zero frequency")
        c = _td().C_0
        return tuple(np.linspace(c / hi, c / lo, 31))

    def _fit_index_medium(self, index_at, wl):
        samples = self._dispersion_wavelengths(wl)
        return _fit_medium(samples, tuple(complex(index_at(w) ** 2) for w in samples))

    def _effective_material_index(self, band, wl, kind):
        """Index of the core or cladding model actually used by the solver."""
        if not self.dispersive:
            return float(np.sqrt(np.real(self._eps(band)[0 if kind == "si" else 1])))
        index_at = self.material_stack.core_index if kind == "si" else self.material_stack.clad_index
        return float(np.sqrt(self._fit_index_medium(index_at, band).eps_model(_td().C_0 / wl)).real)

    def _layer_media(self, wl, background, extrusions):
        if not self.dispersive:
            td = _td()
            return [_frozen_medium(e) for e in [b[2] for b in background] + [x.eps for x in extrusions]]
        samples = self._dispersion_wavelengths(wl)
        expected_geometry = ([b[:2] for b in background], [x._replace(eps=None) for x in extrusions])
        values = []
        for w in samples:
            bg, ex = self._layers_at(w)
            if ([b[:2] for b in bg], [x._replace(eps=None) for x in ex]) != expected_geometry:
                raise ValueError("Tidy3DFDTDSolver: fdtdx_layers geometry must be wavelength independent")
            values.append([complex(b[2]) for b in bg] + [complex(x.eps) for x in ex])
        return [_fit_medium(samples, eps) for eps in zip(*values)]

    @property
    def _port_z_span(self):
        # Tidy3D still requires a planar port in a 2-D simulation. The solver
        # intersects this span with the single cell along the invariant axis.
        return self._whole(self.sim_height) if self.three_d else _td().inf

    def _structures(self, geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs, polys=None) -> list:
        td = _td()
        background, extrusions = self._layers_at(float(np.mean(wl)))
        media = iter(self._layer_media(wl, background, extrusions))
        lo, hi = x0 - stub_left, x1 + stub_right
        big = 10 * max(self.sim_width, self.sim_height) + (hi - lo)
        out = []
        for z0, z1, _ in background:
            z0c, z1c = max(z0, -big), min(z1, big)
            out.append(td.Structure(
                geometry=td.Box(center=(0.5 * (lo + hi), 0, 0.5 * (z0c + z1c)), size=(td.inf, td.inf, z1c - z0c)),
                medium=next(media)))
        if polys is None:
            polys = self._section_polygons(geometry, x0, x1, stub_left, stub_right, geometry_kwargs)
        for ext in extrusions:
            layer, z0, z1, _, angle, ref = ext[:6]
            medium = next(media)
            slab_bounds = (z0, z1) if self.three_d else (-td.inf, td.inf)
            layer_polys = polys.get(layer, [])
            if not layer_polys:
                continue
            if ext.lean:
                # leaning wall (BEEF #28): PolySlab's sidewall_angle tilts every wall alike, so
                # each joined outline is the exact sheared solid as one TriangleMesh (stacked
                # PolySlab slices read n_eff 0.01-0.03 low in tidy3d's subpixel averaging)
                import shapely

                outline = shapely.union_all([shapely.Polygon(p).buffer(0) for p in layer_polys],
                                            grid_size=1e-9)
                if outline.is_empty:
                    raise ValueError(f"Tidy3DFDTDSolver: empty leaning sidewall polygon on layer {layer}")
                parts = list(getattr(outline, "geoms", [outline]))
                if any(len(g.interiors) for g in parts):
                    raise NotImplementedError("Tidy3DFDTDSolver: a leaning wall on an outline with holes "
                                              f"(layer {layer}) is not supported")
                for g in parts:
                    verts, faces = sheared_prism_mesh(list(g.exterior.coords)[:-1], z0, z1, ext.profile)
                    out.append(td.Structure(geometry=td.TriangleMesh.from_vertices_faces(verts, faces),
                                            medium=medium))
                continue
            if not is_vertical(angle):
                import shapely

                # Repair stitched GDS rings and join abutting edges before applying the taper.
                # Snap sub-femtometre roundoff at intended polygon joins.
                outlines = [shapely.Polygon(p).buffer(0) for p in layer_polys]
                outline = shapely.union_all(outlines, grid_size=1e-9)
                if any(p.is_empty for p in outlines) or outline.is_empty:
                    raise ValueError(f"Tidy3DFDTDSolver: empty angled sidewall polygon on layer {layer}")
                slab = td.Geometry.from_shapely(outline, axis=2, slab_bounds=slab_bounds,
                                               sidewall_angle=tilt_radians(angle), reference_plane=ref)
                out.append(td.Structure(geometry=slab, medium=medium))
                continue
            for p in layer_polys:
                v = [tuple(map(float, q)) for q in p]
                if len(v) > 1 and np.allclose(v[0], v[-1]):
                    v = v[:-1]                                     # PolySlab wants an open ring
                out.append(td.Structure(geometry=td.PolySlab(vertices=v, slab_bounds=slab_bounds, axis=2),
                                        medium=medium))
        return out

    def _simulation(self, structures, wl, x_min, x_max, sources=(), monitors=(), run_length=None,
                    y_bounds=None):
        td = _td()
        cladding = (self._fit_index_medium(self.material_stack.clad_index, wl) if self.dispersive
                    else td.Medium(permittivity=float(np.real(self._eps(wl)[1]))))
        if self.mesh == "uniform":
            grid = td.GridSpec.uniform(dl=self.d)
        else:
            grid = td.GridSpec.auto(min_steps_per_wvl=self.min_steps_per_wvl, wavelength=float(np.mean(wl)))
        pml = td.Boundary.pml(num_layers=max(4, int(round(self.dpml * self.res))))
        if y_bounds is None:
            y_c, y_span = 0.0, self._whole(self.sim_width)
        else:                         # y-bounded section (y-normal ports): [y0, y1], whole cells
            y_span = self._whole(y_bounds[1] - y_bounds[0])
            y_c = y_bounds[0] + 0.5 * y_span
        return td.Simulation(
            center=(0.5 * (x_min + x_max), y_c, 0.0),
            size=(x_max - x_min, y_span, self._whole(self.sim_height) if self.three_d else 0),
            medium=cladding, structures=list(structures),
            sources=list(sources), monitors=list(monitors), grid_spec=grid,
            boundary_spec=td.BoundarySpec(x=pml, y=pml, z=pml if self.three_d else td.Boundary.periodic()),
            subpixel=self.subpixel,
            symmetry=self._symmetry(y_bounds),
            shutoff=self.shutoff,
            run_time=self._resolved_run_time(run_length if run_length is not None else x_max - x_min, wl))

    # BEEF / Lumerical naming -> tidy3d's symmetry value: "anti-symmetric" = PEC (tangential E zero
    # on the plane, -1; keeps an x-propagating TE mode with Ey dominant for the y plane), "symmetric"
    # = PMC (+1). Checked on a straight strip (TE0: y anti-symmetric = no symmetry; y symmetric
    # removes it).
    _SYMMETRY = {None: 0, "symmetric": 1, "anti-symmetric": -1}

    def _symmetry(self, y_bounds=None):
        """tidy3d Simulation.symmetry: the y / z planes through the domain centre (y = 0, z = 0)."""
        if self.y_symmetry is not None and y_bounds is not None:
            raise ValueError("y_symmetry needs a domain centred on y = 0 (not a y-bounded section)")
        return (0, self._SYMMETRY[self.y_symmetry], self._SYMMETRY[self.z_symmetry])

    def _source_time(self, wl):
        td = _td()
        f = self._freqs(wl)
        fc = 0.5 * (f.max() + f.min())
        fwidth = 0.5 * max(float(np.ptp(f)), self.MIN_SOURCE_BANDWIDTH * fc)
        return td.GaussianPulse(freq0=float(fc), fwidth=float(fwidth))

    def _build(self, geometry, wl, x0, x1, stub_left, stub_right, layout, ports, excite_mode,
               n_measure, geometry_kwargs, monitor_size=None, mea_positions=None):
        """One excitation's td.Simulation and its plane names / launch direction.
        `mea_positions` (section-local x): one measure plane per entry ("mea0", "mea1", ...)
        instead of the single one at layout.mea_x (solve_section_multi_length)."""
        td = _td()
        lo, x_min, x_max = self._domain(x0, x1, stub_left, stub_right)
        structures = self._structures(geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs)
        direction = "-" if layout.alpha_idx == 1 else "+"
        step = -1 if layout.alpha_idx == 1 else 1
        x_src, x_norm = lo + layout.src_x, lo + layout.norm_x
        gap = self.SOURCE_GAP_CELLS * self.d
        if (x_norm - x_src) * step < gap:      # source upstream of the norm plane, out of its near field
            x_src = x_norm - step * gap
        Z = self._port_z_span
        src = td.ModeSource(center=(x_src, layout.src_c, 0.0), size=(0, layout.src_width, Z),
                            source_time=self._source_time(wl), direction=direction,
                            mode_spec=td.ModeSpec(num_modes=int(excite_mode)), mode_index=int(excite_mode) - 1,
                            num_freqs=self.source_num_freqs, name="source")
        mea_w = self._measure_width(geometry, layout, lo, monitor_size, geometry_kwargs)
        planes = [("norm", x_norm, layout.src_c, layout.src_width, int(excite_mode))]
        if mea_positions is not None:
            planes += [(f"mea{i}", lo + px, layout.mea_c, mea_w, int(n_measure))
                       for i, px in enumerate(mea_positions)]
        else:
            windows = ([(f"mea_p{j}", p.center, p.width) for j, p in enumerate(ports)] if ports
                       else [("mea", layout.mea_c, mea_w)])
            planes += [(name, lo + layout.mea_x, c, w, int(n_measure)) for name, c, w in windows]
        freqs = [float(v) for v in self._freqs(wl)]
        monitors = [td.ModeMonitor(center=(x, c, 0.0), size=(0, w, Z), freqs=freqs, name=name,
                                   mode_spec=td.ModeSpec(num_modes=n), store_fields_direction=direction)
                    for name, x, c, w, n in planes]
        sim = self._simulation(structures, wl, x_min, x_max, [src], monitors,
                               run_length=(x1 + stub_right) - (x0 - stub_left))
        return sim, {"planes": [p[0] for p in planes], "direction": direction}

    # ------------------------------------------------------------------
    # Amplitudes
    # ------------------------------------------------------------------
    @staticmethod
    def _mode_gauge(mode_data, direction: str = "+", axis: str = "x") -> np.ndarray:
        """[n_f, n_modes] unit phase factors putting each stored mode into FDTDX's fixed phase
        convention (`FDTDXSolver._mode_gauge`: dominant transverse E, sum(c |c| w) real > 0), for
        an `axis`-normal plane ("x": Ey, Ez transverse; "y": Ex, Ez)."""
        comps = ("Ey", "Ez") if axis == "x" else ("Ex", "Ez")
        order = ("x", "y", "z", "f", "mode_index") if axis == "x" else ("y", "x", "z", "f", "mode_index")
        Ey, Ez = (np.asarray(getattr(mode_data, k).transpose(*order).values)[0]
                  for k in comps)                # [transverse, z, f, mode]: one sample along the normal
        n_f, n_m = Ey.shape[-2], Ey.shape[-1]
        g = np.ones((n_f, n_m), complex)
        for i in range(n_f):
            for m in range(n_m):
                stacked = np.stack([Ey[:, :, i, m], Ez[:, :, i, m]])[None]     # (1, 2, ny, nz)
                full = np.concatenate([np.zeros_like(stacked[:, :1]), stacked], axis=1)  # (1, 3, ...)
                g[i, m] = FDTDXSolver._mode_gauge(full, propagation_axis=0)[0]
        return g

    def _amplitudes(self, mode_data, direction: str, axis: str = "x") -> np.ndarray:
        """[n_f, n_modes] amplitudes of the wave travelling in `direction`, in the fixed mode
        phase convention, in the monitor's frequency order (the caller's wavelength order)."""
        amps = mode_data.amps.sel(direction=direction)
        amps = np.asarray(amps.transpose("f", "mode_index").values)
        return amps * self._mode_gauge(mode_data, direction, axis)

    # ------------------------------------------------------------------
    # Server runs
    # ------------------------------------------------------------------
    @contextlib.contextmanager
    def _data_dir(self):
        if self.keep_data:
            os.makedirs(self.keep_data, exist_ok=True)
            yield self.keep_data
        else:
            with tempfile.TemporaryDirectory(prefix="beef_td_", ignore_cleanup_errors=True) as d:
                yield d

    def estimate_cost(self, sim, task_name: str = "beef_estimate") -> float:
        """Estimated FlexCredits of one simulation (uploads it, then deletes the task unrun)."""
        web = _web()
        tid = web.upload(sim, task_name=task_name, folder_name=self.task_folder, verbose=self.verbose)
        try:
            return float(web.estimate_cost(tid, verbose=self.verbose))
        finally:
            with contextlib.suppress(Exception):
                web.delete(tid)

    def _run_all(self, sims: Dict[str, Any], data_dir: str) -> Dict[str, Any]:
        """Upload every simulation, check each estimate against max_credits_per_run (all before
        any starts), start them all (they run in parallel on the server), load the results."""
        web = _web()
        ids, rec = {}, {}
        try:
            for name, sim in sims.items():
                tid = web.upload(sim, task_name=name, folder_name=self.task_folder, verbose=self.verbose)
                ids[name] = tid
                est = web.estimate_cost(tid, verbose=self.verbose)
                rec[name] = {"task_id": tid, "task_name": name,
                             "estimated_credits": None if est is None else float(est)}
                if (self.max_credits_per_run is not None and est is not None
                        and float(est) > self.max_credits_per_run):
                    raise Tidy3DCostError(
                        f"{name}: estimated {float(est):.3g} FlexCredits > max_credits_per_run "
                        f"{self.max_credits_per_run:g}; nothing was run. Raise the limit to run it.")
        except Exception:
            for tid in ids.values():           # nothing started yet: leave no tasks behind
                with contextlib.suppress(Exception):
                    web.delete(tid)
            raise
        logger.info("Tidy3D: starting %d task(s), estimated %.3g FlexCredits in total", len(ids),
                    sum(r["estimated_credits"] or 0.0 for r in rec.values()))
        for tid in ids.values():
            web.start(tid)
        out = {}
        for name, tid in ids.items():
            web.monitor(tid, verbose=self.verbose)
            out[name] = web.load(tid, path=os.path.join(data_dir, f"{name}.hdf5"), verbose=self.verbose)
        for name, tid in ids.items():
            rec[name]["billed_credits"] = self._real_cost(tid)
            self.tasks.append(rec[name])
        return out

    @staticmethod
    def _real_cost(task_id, tries: int = 8, wait: float = 3.0) -> Optional[float]:
        """Billed FlexCredits of a finished task. The server posts it a little after the task
        ends and reports 0 (or None) until then, so 0 is retried; a task still at 0 after the
        retries is recorded as None (unknown), not as free."""
        web = _web()
        for k in range(tries):
            with contextlib.suppress(Exception):
                c = web.real_cost(task_id, verbose=False)
                if c:
                    return float(c)
            if k + 1 < tries:
                time.sleep(wait)
        return None

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------
    def solve_section(self, geometry, wavelengths, x0, x1, n_modes_in=1, n_modes_out=1,
                      stub_left=0.0, stub_right=0.0, monitor_center=None, monitor_size=None,
                      excite_port=None, measure_port=None, save_dir: Optional[str] = None,
                      cache_only: bool = False, measure_diagonal_only: bool = False,
                      y0: Optional[float] = None, y1: Optional[float] = None,
                      **geometry_kwargs) -> np.ndarray:
        """Modal transfer matrix T[n_wl, n_modes_out, n_modes_in] of the section [x0, x1], as
        ``FDTDSolver.solve_section`` (same layout and excitation side; one server run per
        excited mode, all started together). `measure_diagonal_only` is accepted for signature
        compatibility; every entry is measured."""
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        if (y0 is None) != (y1 is None):
            raise ValueError("solve_section: y0 and y1 must both be given or both omitted.")
        if any(getattr(p, "axis", "x") == "y" for p in (excite_port, measure_port) if p is not None):
            if y0 is None:
                raise ValueError("solve_section: a PortSpec with axis='y' requires y0 and y1 "
                                 "(there is no y-extent to place a y-normal plane in otherwise).")
            return self._solve_section_ports(geometry, wl, x0, x1, n_modes_in, n_modes_out, stub_left,
                                             stub_right, excite_port, measure_port, y0, y1, save_dir,
                                             cache_only, geometry_kwargs)
        ports = [measure_port] if measure_port is not None else []
        layout = self.section_layout(geometry, x0, x1, n_modes_in, n_modes_out, stub_left, stub_right,
                                     monitor_center, monitor_size, **geometry_kwargs)
        layout = self._port_layout(layout, excite_port, ports, n_modes_in, n_modes_out)

        def compute():
            T = np.zeros((len(wl), n_modes_out, n_modes_in), complex)
            built = {f"section_exc{k}": self._build(geometry, wl, x0, x1, stub_left, stub_right, layout,
                                                    ports, k, layout.n_measure, geometry_kwargs,
                                                    monitor_size=monitor_size)
                     for k in range(1, layout.n_excite + 1)}
            with self._data_dir() as d:
                data = self._run_all({n: b[0] for n, b in built.items()}, d)
                for k in range(1, layout.n_excite + 1):
                    name = f"section_exc{k}"
                    names = built[name][1]
                    sd = data[name]
                    a_norm = self._amplitudes(sd["norm"], names["direction"])[:, k - 1]
                    a_mea = self._amplitudes(sd[names["planes"][1]], names["direction"])
                    ratio = a_mea / a_norm[:, None]
                    if self.CONJUGATE:
                        ratio = np.conj(ratio)
                    for m in range(layout.n_measure):
                        if layout.reverse:
                            T[:, k - 1, m] = ratio[:, m]
                        else:
                            T[:, m, k - 1] = ratio[:, m]
            return T

        def config():
            from dataclasses import asdict
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, wavelengths=wl, n_modes_in=n_modes_in, n_modes_out=n_modes_out,
                        stub_left=stub_left, stub_right=stub_right, monitor_center=monitor_center,
                        monitor_size=monitor_size, geometry_kwargs=geometry_kwargs,
                        resolved_layout=asdict(layout), section_pad=self.SECTION_PAD,
                        excite_port=None if excite_port is None else asdict(excite_port),
                        measure_port=None if measure_port is None else asdict(measure_port),
                        resolved_measure_width=self._measure_width(geometry, layout, x0 - stub_left,
                                                                   monitor_size, geometry_kwargs),
                        resolved_grid=self._grid_key(), tidy3d=self._version_key(wl))
            return build_run_config(self, "solve_section", call, geometry)

        return self._cached("solve_section", save_dir, cache_only, compute, config)

    _port_planes = LumericalFDTDSolver._port_planes

    def _plane(self, axis, along, c, w):
        """(center, size) of an x- or y-normal plane at `along`, transverse centre c, width w."""
        Z = self._port_z_span
        if axis == "x":
            return (along, c, 0.0), (0, w, Z)
        return (c, along, 0.0), (w, 0, Z)

    def _solve_section_ports(self, geometry, wl, x0, x1, n_in, n_out, stub_left, stub_right,
                             excite_port, measure_port, y0, y1, save_dir, cache_only, geometry_kwargs):
        """solve_section with explicit PortSpecs, at least one y-normal (e.g. a ring coupler), as
        LumericalFDTDSolver: the domain spans [y0, y1] in y (and the padded section in x); the
        excited side carries n_in modes, the measured side n_out; a side given no PortSpec is the
        x-normal port at its section edge spanning [y0, y1]."""
        from .fdtd import PortSpec
        td = _td()
        lo, hi = x0 - stub_left, x1 + stub_right
        full = dict(center=0.5 * (y0 + y1), width=(y1 - y0) - 2 * self.d)
        if excite_port is None:
            excite_port = PortSpec(axis="x", sign=1, **full)
        if measure_port is None:
            measure_port = PortSpec(axis="x", sign=1, **full)
        ex, me = self._port_planes(excite_port, measure_port, lo, hi, y0, y1)
        for side, (axis, c, w) in (("excite", (ex["axis"], ex["c"], ex["w"])),
                                   ("measure", (me["axis"], me["c"], me["w"]))):
            t0, t1 = (y0, y1) if axis == "x" else (lo - self.SECTION_PAD, hi + self.SECTION_PAD)
            if c - w / 2 < t0 - 1e-9 or c + w / 2 > t1 + 1e-9:
                raise ValueError(f"{side} port aperture [{c - w / 2:.4f}, {c + w / 2:.4f}] runs out of the "
                                 f"domain [{t0:.4f}, {t1:.4f}] across its {axis}-normal plane")
        d_ex = "+" if ex["direction"] == "Forward" else "-"
        d_me = "+" if me["direction"] == "Forward" else "-"

        def build(k):
            _, x_min, x_max = self._domain(x0, x1, stub_left, stub_right)
            structures = self._structures(geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs)
            freqs = [float(v) for v in self._freqs(wl)]
            c_src, s_src = self._plane(ex["axis"], ex["src"], ex["c"], ex["w"])
            src = td.ModeSource(center=c_src, size=s_src, source_time=self._source_time(wl), direction=d_ex,
                                mode_spec=td.ModeSpec(num_modes=int(k)), mode_index=int(k) - 1,
                                num_freqs=self.source_num_freqs, name="source")
            c_n, s_n = self._plane(ex["axis"], ex["norm"], ex["c"], ex["w"])
            c_m, s_m = self._plane(me["axis"], me["pos"], me["c"], me["w"])
            mons = [td.ModeMonitor(center=c_n, size=s_n, freqs=freqs, name="norm",
                                   mode_spec=td.ModeSpec(num_modes=int(k)), store_fields_direction=d_ex),
                    td.ModeMonitor(center=c_m, size=s_m, freqs=freqs, name="mea",
                                   mode_spec=td.ModeSpec(num_modes=int(n_out)), store_fields_direction=d_me)]
            return self._simulation(structures, wl, x_min, x_max, [src], mons, run_length=(hi - lo) + (y1 - y0),
                                    y_bounds=(y0, y1))

        def compute():
            T = np.zeros((len(wl), n_out, n_in), complex)
            sims = {f"ports_exc{k}": build(k) for k in range(1, n_in + 1)}
            with self._data_dir() as d:
                data = self._run_all(sims, d)
                for k in range(1, n_in + 1):
                    sd = data[f"ports_exc{k}"]
                    a_norm = self._amplitudes(sd["norm"], d_ex, ex["axis"])[:, k - 1]
                    ratio = self._amplitudes(sd["mea"], d_me, me["axis"]) / a_norm[:, None]
                    if self.CONJUGATE:
                        ratio = np.conj(ratio)
                    T[:, :, k - 1] = ratio[:, :n_out]
            return T

        def config():
            from dataclasses import asdict
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, y0=y0, y1=y1, wavelengths=wl, n_modes_in=n_in, n_modes_out=n_out,
                        stub_left=stub_left, stub_right=stub_right, geometry_kwargs=geometry_kwargs,
                        excite_port=asdict(excite_port), measure_port=asdict(measure_port),
                        resolved_planes=dict(excite=ex, measure=me), section_pad=self.SECTION_PAD,
                        resolved_grid=self._grid_key(), tidy3d=self._version_key(wl))
            return build_run_config(self, "solve_section", call, geometry)

        return self._cached("solve_section", save_dir, cache_only, compute, config)

    def solve_section_multi_length(self, geometry, wavelengths, mid: float, lengths: Sequence[float],
                                   n_modes: int, monitor_center=None, monitor_size=None,
                                   measure_diagonal_only: bool = False, save_dir: Optional[str] = None,
                                   cache_only: bool = False, **geometry_kwargs) -> np.ndarray:
        """Modal transfer matrices at several lengths from one server run per excited mode, as
        ``FDTDSolver.solve_section_multi_length``: one domain sized to max(lengths) with the shared
        layout, one measure plane per length at ``merged_mea_positions``.
        Returns complex [len(lengths), len(wavelengths), n_modes, n_modes]."""
        from dataclasses import asdict
        from .fdtd import merged_mea_positions

        wl = np.atleast_1d(np.asarray(wavelengths, float))
        lengths = [float(L) for L in lengths]
        if not lengths or any(L <= 0 for L in lengths):
            raise ValueError(f"solve_section_multi_length: lengths must be non-empty and > 0, got {lengths}")
        L_dom = max(lengths)
        x0, x1 = mid - L_dom / 2.0, mid + L_dom / 2.0
        layout = self.section_layout(geometry, x0, x1, n_modes, n_modes, 0.0, 0.0,
                                     monitor_center, monitor_size, **geometry_kwargs)
        layout = self._port_layout(layout, None, [], n_modes, n_modes)
        positions = merged_mea_positions(layout, lengths)
        for L, p in zip(lengths, positions):
            if abs(p - layout.norm_x) < self.d:
                raise ValueError(f"solve_section_multi_length: length {L} um puts its measure plane "
                                 f"on the normalization plane; use longer lengths.")

        def compute():
            T = np.zeros((len(lengths), len(wl), n_modes, n_modes), complex)
            built = {f"multi_exc{k}": self._build(geometry, wl, x0, x1, 0.0, 0.0, layout, [], k,
                                                  layout.n_measure, geometry_kwargs, monitor_size=monitor_size,
                                                  mea_positions=positions)
                     for k in range(1, layout.n_excite + 1)}
            with self._data_dir() as d:
                data = self._run_all({n: b[0] for n, b in built.items()}, d)
                for k in range(1, layout.n_excite + 1):
                    name = f"multi_exc{k}"
                    direction, sd = built[name][1]["direction"], data[name]
                    a_norm = self._amplitudes(sd["norm"], direction)[:, k - 1]
                    for i in range(len(lengths)):
                        ratio = self._amplitudes(sd[f"mea{i}"], direction) / a_norm[:, None]
                        if self.CONJUGATE:
                            ratio = np.conj(ratio)
                        for m in range(layout.n_measure):
                            if layout.reverse:
                                T[i, :, k - 1, m] = ratio[:, m]
                            else:
                                T[i, :, m, k - 1] = ratio[:, m]
            return T

        def config():
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, mid=mid, lengths=lengths, wavelengths=wl, n_modes=n_modes,
                        monitor_center=monitor_center, monitor_size=monitor_size,
                        geometry_kwargs=geometry_kwargs, resolved_layout=asdict(layout),
                        resolved_mea_positions=list(positions), section_pad=self.SECTION_PAD,
                        resolved_measure_width=self._measure_width(geometry, layout, x0, monitor_size,
                                                                   geometry_kwargs),
                        resolved_grid=self._grid_key(), tidy3d=self._version_key(wl))
            return build_run_config(self, "solve_section_multi_length", call, geometry)

        return self._cached("solve_section_multi_length", save_dir, cache_only, compute, config)

    def section_mode_beta(self, geometry, wavelengths, x0, x1, n_modes, lengths=None,
                          monitor_center=None, monitor_size=None, save_dir=None,
                          cache_only=False, use_merged_domain=True, seed_anchors=3,
                          **geometry_kwargs) -> np.ndarray:
        """Propagation constants (rad/um) [n_wl, n_modes] this solver's FDTD accumulates through
        the section's cross-section; see ``section_mode_beta_details``."""
        return self.section_mode_beta_details(
            geometry, wavelengths, x0, x1, n_modes, lengths=lengths, monitor_center=monitor_center,
            monitor_size=monitor_size, save_dir=save_dir, cache_only=cache_only,
            use_merged_domain=use_merged_domain, seed_anchors=seed_anchors, **geometry_kwargs).beta

    def section_mode_beta_details(self, geometry, wavelengths, x0, x1, n_modes, lengths=None,
                                  monitor_center=None, monitor_size=None, save_dir=None,
                                  cache_only=False, use_merged_domain=True, seed_anchors=3,
                                  strict=True, **geometry_kwargs):
        """beta calibration of a uniform cross-section, as ``FDTDSolver.section_mode_beta_details``,
        run on this solver: seeded by the local mode solver (``section_mode_neff``), then a
        phase-vs-length fit at `lengths` from one merged-domain server run
        (``solve_section_multi_length``) or, with use_merged_domain=False, one ``solve_section`` run
        per length. FDTDXSolver's version (whole-cell lengths), shared with LumericalFDTDSolver.
        Returns a ``BetaCalibration``."""
        return FDTDXSolver.section_mode_beta_details(
            self, geometry, wavelengths, x0, x1, n_modes, lengths=lengths,
            monitor_center=monitor_center, monitor_size=monitor_size, save_dir=save_dir,
            cache_only=cache_only, use_merged_domain=use_merged_domain, seed_anchors=seed_anchors,
            strict=strict, **geometry_kwargs)

    _grid_lengths = FDTDXSolver._grid_lengths

    def solve_reflection(self, geometry, wavelengths, port: str = "top", input_mode: int = 1,
                         edge_clearance: float = 0.0, extend_input_waveguide: bool = False,
                         save_dir: Optional[str] = None, cache_only: bool = False, **kwargs):
        """Broadband reflection of a single-port device, as ``FDTDSolver.solve_reflection``: one
        server run, a forward mode source and one ModeMonitor downstream of it reading the incident
        ("+") and reflected ("-") amplitudes of `input_mode` (same monitor, same mode: the mode
        phase cancels in b / a). Returns an SMatrix with one entry, port "in", in_mode = out_mode =
        input_mode: r = b / a at the monitor (the reference plane)."""
        from ..results.smatrix import SMatrix
        from .fdtd import check_reflection_layout
        from .lumerical_solver import _WG_LAYER
        td = _td()

        wl = np.atleast_1d(np.asarray(wavelengths, float))
        input_ys = list(getattr(geometry, "input_ys", [0.0]))
        y_src = input_ys[len(input_ys) - 1 if port == "top" else 0]
        stub = (edge_clearance + self.dpml + self.SECTION_PAD) if extend_input_waveguide else 0.0
        L_in = geometry.total_length + 2 * edge_clearance
        x_lo = -L_in / 2
        src_x = x_lo + self.source_margin
        mon_x = max(x_lo + self.monitor_margin, src_x + self.SOURCE_GAP_CELLS * self.d)   # downstream
        src_w = self.sim_width
        aperture_at = getattr(geometry, "source_aperture_at", None)
        if aperture_at is not None:
            ap = aperture_at(src_x, **kwargs)
            if ap is not None:
                src_w = min(ap, self.sim_width - 2.0 * abs(y_src))

        def compute():
            polys_all = geometry.polygons(stub_length=stub)
            check_reflection_layout(polys_all.get(_WG_LAYER, []), src_x, mon_x, y_src,
                                    extend_input_waveguide=extend_input_waveguide,
                                    domain_x_edge=x_lo - self.dpml)
            polys = {layer: [[tuple(map(float, v)) for v in p] for p in ps]
                     for layer, ps in polys_all.items() if layer != (1, 0)}
            structures = self._structures(geometry, wl, x_lo, -x_lo, 0.0, 0.0, kwargs, polys=polys)
            _, x_min, x_max = self._domain(x_lo, -x_lo, 0.0, 0.0, pad=0.0)
            Z = self._port_z_span
            src = td.ModeSource(center=(src_x, y_src, 0.0), size=(0, src_w, Z), source_time=self._source_time(wl),
                                direction="+", mode_spec=td.ModeSpec(num_modes=int(input_mode)),
                                mode_index=int(input_mode) - 1, num_freqs=self.source_num_freqs, name="source")
            mon = td.ModeMonitor(center=(mon_x, y_src, 0.0), size=(0, src_w, Z), name="refl",
                                 freqs=[float(v) for v in self._freqs(wl)],
                                 mode_spec=td.ModeSpec(num_modes=int(input_mode)))
            # the reflection has to come back: two transits
            sim = self._simulation(structures, wl, x_min, x_max, [src], [mon], run_length=2 * L_in)
            with self._data_dir() as d:
                sd = self._run_all({"reflection": sim}, d)["reflection"]
                amps = sd["refl"].amps
                a = np.asarray(amps.sel(direction="+").transpose("f", "mode_index").values)[:, int(input_mode) - 1]
                b = np.asarray(amps.sel(direction="-").transpose("f", "mode_index").values)[:, int(input_mode) - 1]
            r = b / a
            if self.CONJUGATE:
                r = np.conj(r)
            smat = SMatrix(wavelengths=wl)
            smat.set(r, port="in", in_mode=input_mode, out_mode=input_mode)
            return smat

        def config():
            from ..cache import build_whole_device_config
            call = dict(port=port, input_mode=input_mode, edge_clearance=edge_clearance,
                        extend_input_waveguide=extend_input_waveguide, wavelengths=wl, kwargs=kwargs,
                        resolved_source_width=src_w, tidy3d=self._version_key(wl))
            return build_whole_device_config(self, "solve_reflection", call, geometry,
                                             geometry.polygons(stub_length=stub))

        return self._cached("solve_reflection", save_dir, cache_only, compute, config)

    _output_widths = LumericalFDTDSolver._output_widths

    def _solve_planes(self, geometry, port, input_mode, input_idx, kwargs):
        """Resolved full-device positions: (idx, y_src, src_w, half, x_src, x_norm, x_out)."""
        if not self.output_monitor_centers:
            raise ValueError("Tidy3DFDTDSolver.output_monitor_centers is empty: set the output "
                             "waveguide y-positions (um).")
        if not 1 <= input_mode <= self.num_input_modes:
            raise ValueError(f"input_mode {input_mode} outside 1..{self.num_input_modes}")
        input_ys = list(getattr(geometry, "input_ys", [0.0]))
        idx = input_idx if input_idx is not None else (len(input_ys) - 1 if port == "top" else 0)
        y_src = input_ys[idx]
        half = geometry.total_length / 2 + self.waveguide_length
        src_w = self.sim_width - 2 * abs(y_src)
        aperture_at = getattr(geometry, "source_aperture_at", None)
        if aperture_at is not None:
            ap = aperture_at(-half + self.source_margin, input_idx=idx, **kwargs)
            if ap is not None:
                src_w = min(ap, src_w)
        x_norm = -half + self.monitor_margin
        x_src = min(-half + self.source_margin, x_norm - self.SOURCE_GAP_CELLS * self.d)
        if x_src < -half + self.d:
            logger.warning("Tidy3DFDTDSolver.solve: monitor_margin %.3f um leaves less than %d cells "
                           "for the source; it sits one cell inside the PML edge.",
                           self.monitor_margin, self.SOURCE_GAP_CELLS)
            x_src = -half + self.d
        return idx, y_src, src_w, half, x_src, x_norm, half - self.monitor_margin

    def build_solve(self, geometry, wavelengths, port: str = "top", input_mode: int = 1,
                    input_idx: Optional[int] = None, **kwargs):
        """The td.Simulation ``solve()`` would run (e.g. for ``estimate_cost``), no server call."""
        td = _td()
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        idx, y_src, src_w, half, x_src, x_norm, x_out = self._solve_planes(geometry, port, input_mode,
                                                                            input_idx, kwargs)
        stub = self.waveguide_length + self.dpml + self.SECTION_PAD
        polys = {layer: [[tuple(map(float, v)) for v in p] for p in ps]
                 for layer, ps in geometry.polygons(stub_length=stub).items() if layer != (1, 0)}
        structures = self._structures(geometry, wl, -half, half, 0.0, 0.0, kwargs, polys=polys)
        _, x_min, x_max = self._domain(-half, half, 0.0, 0.0, pad=0.0)
        Z = self._port_z_span
        freqs = [float(v) for v in self._freqs(wl)]
        src = td.ModeSource(center=(x_src, y_src, 0.0), size=(0, src_w, Z), source_time=self._source_time(wl),
                            direction="+", mode_spec=td.ModeSpec(num_modes=int(input_mode)),
                            mode_index=int(input_mode) - 1, num_freqs=self.source_num_freqs, name="source")
        monitors = [td.ModeMonitor(center=(x_norm, y_src, 0.0), size=(0, src_w, Z), freqs=freqs, name="norm",
                                   mode_spec=td.ModeSpec(num_modes=int(input_mode)), store_fields_direction="+")]
        for i, (yc, w) in enumerate(zip(self.output_monitor_centers, self._output_widths())):
            monitors.append(td.ModeMonitor(center=(x_out, yc, 0.0), size=(0, w, Z), freqs=freqs, name=f"out{i}",
                                           mode_spec=td.ModeSpec(num_modes=self.num_output_modes),
                                           store_fields_direction="+"))
        return self._simulation(structures, wl, x_min, x_max, [src], monitors, run_length=2 * half)

    def solve(self, geometry, wavelengths, port: str = "top", input_mode: int = 1,
              input_idx: Optional[int] = None, save_dir: Optional[str] = None,
              cache_only: bool = False, **kwargs):
        """Broadband full-device run from one input port, as ``FDTDSolver.solve`` (and
        ``LumericalFDTDSolver.solve``: same domain, planes and source aperture).

        Returns an SMatrix with ports "out_0", "out_1", ... (order of output_monitor_centers):
        entry (out_i, input_mode, k) = a_k(out_i) / a_input(norm), so |entry|^2 is the power
        transmission into mode k, in BEEF's exp(+i beta x) phase convention.
        """
        from ..results.smatrix import SMatrix

        wl = np.atleast_1d(np.asarray(wavelengths, float))
        idx, y_src, src_w, half, x_src, x_norm, x_out = self._solve_planes(geometry, port, input_mode,
                                                                            input_idx, kwargs)
        stub = self.waveguide_length + self.dpml + self.SECTION_PAD

        def compute():
            sim = self.build_solve(geometry, wl, port, input_mode, input_idx, **kwargs)
            name = f"device_in{idx}_m{input_mode}"
            smat = SMatrix(wavelengths=wl)
            with self._data_dir() as d:
                sd = self._run_all({name: sim}, d)[name]
                a_in = self._amplitudes(sd["norm"], "+")[:, int(input_mode) - 1]
                for i in range(len(self.output_monitor_centers)):
                    a = self._amplitudes(sd[f"out{i}"], "+") / a_in[:, None]
                    if self.CONJUGATE:
                        a = np.conj(a)
                    for m in range(self.num_output_modes):
                        smat.set(a[:, m], port=f"out_{i}", in_mode=input_mode, out_mode=m + 1)
            return smat

        def config():
            from ..cache import build_whole_device_config
            call = dict(port=port, input_mode=input_mode, input_idx=idx, resolved_source_width=src_w,
                        wavelengths=wl, kwargs=kwargs, resolved_output_widths=self._output_widths(),
                        resolved_planes=dict(src=x_src, norm=x_norm, out=x_out), tidy3d=self._version_key(wl))
            return build_whole_device_config(self, "solve", call, geometry, geometry.polygons(stub_length=stub))

        return self._cached("solve", save_dir, cache_only, compute, config)

    # ------------------------------------------------------------------
    # Mode methods: tidy3d's local mode solver (no server, no credits)
    # ------------------------------------------------------------------
    _cut_polygons = LumericalFDTDSolver._cut_polygons

    @contextlib.contextmanager
    def _local_subpixel(self):
        """tidy3d's config.simulation.use_local_subpixel set explicitly for the duration: True with
        mode_subpixel, else False. Explicit both ways: with tidy3d-extras installed, tidy3d's
        default (None) turns local subpixel on by itself, so results would depend on whether the
        package happens to be installed (and on macOS conda envs it can crash, see mode_subpixel)."""
        if self.mode_subpixel:
            try:
                import tidy3d_extras  # noqa: F401
            except ImportError as exc:
                raise ImportError("Tidy3DFDTDSolver(mode_subpixel=True) needs tidy3d-extras "
                                  f"(pip install 'tidy3d-extras=={_td().__version__}')") from exc
        from tidy3d.config import config
        prev = config.simulation.use_local_subpixel
        config.simulation.use_local_subpixel = bool(self.mode_subpixel)
        try:
            yield
        finally:
            config.simulation.use_local_subpixel = prev

    def _mode_solver(self, geometry, wl, x0, x1, n_modes, monitor_center, monitor_size, geometry_kwargs):
        from tidy3d.plugins.mode import ModeSolver
        td = _td()
        _, x_min, x_max = self._domain(x0, x1, 0.0, 0.0)
        structures = self._structures(geometry, wl, x0, x1, 0.0, 0.0, geometry_kwargs,
                                      polys=self._cut_polygons(geometry, x0, x1, geometry_kwargs))
        sim = self._simulation(structures, wl, x_min, x_max, run_length=x1 - x0)
        c = 0.0 if monitor_center is None else float(monitor_center)
        w = self._whole(self.sim_width) if monitor_size is None else float(monitor_size)
        plane = td.Box(center=(0.5 * (x0 + x1), c, 0.0), size=(0, w, self._port_z_span))
        return ModeSolver(simulation=sim, plane=plane, mode_spec=td.ModeSpec(num_modes=int(n_modes)),
                          freqs=[float(v) for v in self._freqs(wl)])

    def section_mode_neff(self, geometry, wavelengths, x0, x1, n_modes, monitor_center=None,
                          monitor_size=None, pad=None, save_dir=None, cache_only=False,
                          **geometry_kwargs) -> np.ndarray:
        """Effective indices [n_wl, n_modes] (real) at the section's mid cross-section, from
        tidy3d's mode solver on the section's own grid (local, free), as
        ``FDTDSolver.section_mode_neff``. `pad` is accepted for signature compatibility."""
        wl = np.atleast_1d(np.asarray(wavelengths, float))

        def compute():
            with self._local_subpixel():
                data = self._mode_solver(geometry, wl, x0, x1, n_modes, monitor_center, monitor_size,
                                         geometry_kwargs).solve()
            return np.asarray(data.n_eff.transpose("f", "mode_index").values, float)

        def config():
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, wavelengths=wl, n_modes=n_modes, monitor_center=monitor_center,
                        monitor_size=monitor_size, geometry_kwargs=geometry_kwargs,
                        tidy3d=self._version_key(wl))
            return build_run_config(self, "section_mode_neff", call, geometry)

        return self._cached("section_mode_neff", save_dir, cache_only, compute, config)

    def section_mode_fields(self, geometry, wavelength, x0, x1, n_modes, y_grid, z_grid,
                            monitor_center=None, monitor_size=None, pad=None,
                            **geometry_kwargs) -> Dict[str, np.ndarray]:
        """neff and fields of the first n_modes modes at the section's mid cross-section,
        sampled at the caller's (y_grid, z_grid), as ``FDTDSolver.section_mode_fields``:
        {"neff": [n_modes], "Ex".."Hz": [n_modes, len(y_grid), len(z_grid)]}, 0 outside the
        mode plane. Normalization is tidy3d's; consumers use the field shape only."""
        from scipy.interpolate import RegularGridInterpolator
        wl = np.atleast_1d(float(wavelength))
        with self._local_subpixel():
            data = self._mode_solver(geometry, wl, x0, x1, n_modes, monitor_center, monitor_size,
                                     geometry_kwargs).solve()
        Y, Zg = np.meshgrid(np.asarray(y_grid, float), np.asarray(z_grid, float), indexing="ij")
        out = {"neff": np.asarray(data.n_eff.values, float).reshape(-1)[:n_modes]}
        for k in ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz"):
            arr = getattr(data, k)
            y = np.asarray(arr.coords["y"].values, float)
            z = np.asarray(arr.coords["z"].values, float)
            # A mode of a planar simulation is invariant in z. Interpolate
            # in y and repeat its single z sample across the requested grid.
            sample_z = Zg if self.three_d else np.full_like(Zg, z[0])
            pts = np.stack([Y.ravel(), sample_z.ravel()], axis=-1)
            v = np.asarray(arr.transpose("x", "y", "z", "f", "mode_index").values)[0, :, :, 0, :]
            res = np.zeros((n_modes, *Y.shape), complex)
            for m in range(n_modes):
                parts = [RegularGridInterpolator((y, z), p, bounds_error=False, fill_value=0.0)
                         for p in (v[..., m].real, v[..., m].imag)]
                res[m] = (parts[0](pts) + 1j * parts[1](pts)).reshape(Y.shape)
            out[k] = res
        return out
