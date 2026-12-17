# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""FDTDX-based FDTD solver (JAX; CPU, GPU or TPU).

An alternative to the MEEP ``FDTDSolver`` with the same ``solve()`` return
type (an ``SMatrix``), so the two can be swapped and cross-checked. MEEP stays
the reference implementation. It implements the ``FDTDSolver`` surface that
``HybridSolver`` uses, with the same signatures: ``solve``, ``solve_section``,
``solve_section_multi_length``, ``section_mode_beta`` /
``section_mode_beta_details``, ``section_mode_neff``, ``section_mode_fields``
and ``solve_reflection``, all with the result cache (``save_dir`` /
``cache_only``). Options: ``dispersive`` (single-Lorentzian fit per band),
``subpixel_smoothing`` (fractional-fill permittivity, diagonal tensor) and
layered stacks. Not supported: 2-D, and in ``solve_section`` y-normal PortSpecs,
y0,y1 ports, measure margins and field capture.

Conventions (checked by ``tests/test_fdtdx_*.py``):

* **Phase sign.** BEEF, MEEP and meow write a forward mode as
  ``exp(+i beta x)`` (``S_ii(L) = exp(2j pi neff L / wl)``, see
  ``eme._propagate_diagonal``). FDTDX phasors use the opposite time
  convention: a straight waveguide of length L returns ``exp(-i beta L)``. Every
  amplitude this solver returns is therefore **conjugated**,
  ``conj(a_out / a_in)``.
* **Mode phase.** Every detector's mode is put into a fixed phase convention
  (``_mode_gauge``), because an eigenmode's sign is arbitrary and FDTDX solves
  each detector's mode separately. Without it, port phases flip by pi between
  runs (seen at res 30 on the 2x2 MMI).
* **Normalization.** As in ``FDTDSolver.solve``: the output mode overlap divided
  by the forward overlap of the launched mode on a detector one cell past the
  source, so ``|coeff|^2`` is the power transmission into that mode.
* **Mode solver.** FDTDX's ``ModePlaneSource`` and ``ModeOverlapDetector`` call
  tidy3d's finite-difference mode solver on the FDTD grid's own (staircased)
  permittivity. On grid-aligned geometry, neff agrees with
  ``EMESolver(mode_solver="tidy3d")`` to about 1e-2 at 20 nm cells and 3e-3 at
  10 nm cells. Off-grid layers (e.g. a 160 nm core at 25 nm cells) rasterize to
  a different thickness and shift neff by up to 0.1, which is why
  ``grid_alignment()`` exists.
* **Devices.** FDTDX runs on ``backend`` explicitly (``jax.default_device``);
  JAX's process-wide default stays on the CPU, which meow/sax's CPU-only KLU
  solver needs in hybrid chains (``_on_fdtdx_device``).
* **Device frame.** Same as ``FDTDSolver``: the device's polygons() frame with
  the body centered at x = 0, y = 0 on the domain axis, and the core centered
  on z = 0. The domain spans total_length + 2*waveguide_length in x (inside
  the PML), sim_width in y and sim_height in z.

* **Layered stacks.** A ``material_stack`` with an ``fdtdx_layers(wavelength)``
  method (e.g. to-tools-beef's QPICS partial-etch stack with a conformal coat)
  is drawn as uniform background slabs plus per-layer GDS extrusions, rasterized
  at cell centres in absolute coordinates (FDTDX ``GDSLayerObject``); see
  ``_layer_spec``. Plain stacks keep the single-core ``ExtrudedPolygon`` path.
  A layer whose eps is a ``DiagEps`` (diagonally anisotropic core, e.g. an x-cut
  LiNbO3 ``RibStack``, BEEF #29) is an FDTDX ``Material`` with an
  (eps_x, eps_y, eps_z) permittivity.

* **Dispersion.** ``dispersive=False`` (default) freezes the index at the band
  centre. ``True`` (or ``None`` with a dispersive stack) uses the same
  single-Lorentzian re-fit over the run's band as ``FDTDSolver``
  (``reparam_lorentz``), as an FDTDX ``LorentzPole``; plain stacks only.
* **Result cache.** ``save_dir`` / ``cache_only`` work as in ``FDTDSolver``
  (``beef.cache``); the key adds the fdtdx version, the source spectrum, the
  resolved materials and, for layered stacks, the layer table.

Not supported (raise ``NotImplementedError``): 2-D runs (``three_d=False``) and,
in ``solve_section``, y-normal PortSpecs, y0,y1 ports, measure margins and field capture.
"""
from __future__ import annotations

import contextlib
import functools
import logging
import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .. import timing as _timing

from ..geometry.base import DeviceGeometry
from ..geometry.sidewall import (as_extrusion, offset_polygons, profile_slices, shift_polygons,
                                 stack_has_slanted_walls, stack_wall_profile)
from ..materials.stack import FullEps, MaterialStack, SOI_160
from ..results.smatrix import SMatrix
from .._log import get_logger

logger = get_logger(__name__)

C0 = 299_792_458.0      # m/s
UM = 1e-6               # BEEF lengths are in µm, FDTDX works in metres
_WG_LAYER = (2, 0)      # the layer FDTDSolver extrudes (see DeviceGeometry.to_meep_prisms)


def _eps_key(e):
    """Dict key of a layer-table permittivity: a rounded float, a rounded (x, y, z) tuple for a
    diagonal one (`DiagEps`, BEEF #29), or the rounded row-major 9-tuple of a full tensor
    (`FullEps`, BEEF #30); each is also what fdtdx.Material takes."""
    if isinstance(e, FullEps):
        return tuple(round(float(v), 12) for v in e.row_major())
    if isinstance(e, tuple):
        return tuple(round(float(v), 12) for v in e)
    return round(float(e), 12)


def _n_components(e) -> int:
    """Permittivity components FDTDX stores for a layer-table entry: 1, 3 (diagonal) or 9."""
    return 9 if isinstance(e, FullEps) else 3 if isinstance(e, tuple) else 1


def _components(e, n: int) -> np.ndarray:
    """A layer-table permittivity as `n` (1, 3 or 9; >= its own) FDTDX components: (x, y, z)
    for 3, row-major (xx, xy, ..., zz) for 9."""
    if isinstance(e, FullEps):
        return np.asarray(e.row_major(), float)
    diag = np.broadcast_to(np.asarray(e, float), (3,)) if n > 1 else np.asarray([float(e)])
    return np.diag(diag).ravel() if n == 9 else diag


def _invert_eps(eps: np.ndarray) -> np.ndarray:
    """Per-cell inverse of a [1 | 3 | 9, ...] permittivity raster (FDTDX's component layout)."""
    if eps.shape[0] != 9:
        return 1.0 / eps
    m = np.moveaxis(eps.reshape(3, 3, *eps.shape[1:]), (0, 1), (-2, -1))
    return np.moveaxis(np.linalg.inv(m), (-2, -1), (0, 1)).reshape(eps.shape)


def _import_fdtdx():
    try:
        import fdtdx
    except ImportError as exc:      # pragma: no cover - depends on the environment
        raise ImportError(
            "FDTDXSolver needs the optional fdtdx dependency: pip install 'beef[fdtdx]'"
        ) from exc
    return fdtdx


def _enable_tensorial_modes() -> None:
    """Route FDTDX's mode solves (sources, detectors, mode_neff) through tidy3d-extras'
    tensorial eigen solver, which off-diagonal permittivity needs (BEEF #30): base tidy3d
    (>= 2.10) moved it there and raises for an off-diagonal eps. Only FDTDX's module-level
    `_compute_modes` is replaced, and extras' solver differs from tidy3d's only in the tensorial
    branch, so scalar and diagonal media solve exactly as before."""
    import fdtdx.core.physics.modes as fm
    try:
        from tidy3d_extras import extension
        from tidy3d_extras.mode import EigSolver
    except ImportError as exc:
        raise NotImplementedError(
            "FDTDXSolver: a full permittivity tensor (off-diagonal eps, BEEF #30) needs tidy3d's "
            "tensorial mode solver for FDTDX's mode sources / detectors, which tidy3d ships in "
            "tidy3d-extras (pip install 'tidy3d-extras==<your tidy3d version>', with a tidy3d API "
            "key configured; the solve is local)") from exc
    if extension is None:
        raise NotImplementedError("FDTDXSolver: tidy3d-extras did not initialize (no valid tidy3d API "
                                  "key?), so its tensorial mode solver is unavailable (BEEF #30)")
    fm._compute_modes = EigSolver.compute_modes


def _on_fdtdx_device(method):
    """Run an FDTDXSolver entry point on the solver's device without changing
    JAX's process-wide default device.

    FDTDX's SimulationConfig(backend=...) calls jax.config.update(
    "jax_platform_name", backend) as a side effect. With backend="gpu" that
    left the whole process defaulting to the GPU, and the EME side of a hybrid
    chain then failed: meow assembles its S-matrix with sax's KLU solver
    (klujax), which only has a CPU implementation ("No FFI handler registered
    for analyze on a platform CUDA", PACE job 15827105). This wrapper places
    FDTDX's arrays on the solver's device with jax.default_device and restores
    the global platform setting afterwards. Nested calls are fine.

    A float32 solver also runs with jax_enable_x64 off inside the call. meow
    (via sax) switches x64 on for the whole process at import, and under x64
    FDTDX would build part of its state (PML) in float64 next to float32
    fields; _resolved_dtype() then had to run everything in float64, which
    doubles memory (QPICS 4x4 input-section gradient: 85 GiB instead of 43 GiB,
    an OOM at 107.5 GiB on an H100). The setting is thread-local and restored on
    exit, so meow's EME side keeps x64. Results come back as numpy arrays.
    """
    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        import contextlib
        import jax
        prev = jax.config.read("jax_platform_name")
        x64 = jax.enable_x64(False) if self.dtype == "float32" else contextlib.nullcontext()
        try:
            with jax.default_device(self._jax_device()), x64:
                return method(self, *args, **kwargs)
        finally:
            jax.config.update("jax_platform_name", prev)
    return wrapper



@dataclass(frozen=True)
class FDTDXGrid:
    """Grid of one FDTDX run, in the BEEF device frame (µm).

    Index i on axis a covers [lo[a] + i*d, lo[a] + (i+1)*d), counted over the
    whole volume including PML. `n_inner` excludes the PML.

    z_edges (optional): explicit z cell edges (µm, len shape[2] + 1) of a layer-aligned
    z axis (FDTDXSolver(z_align_faces=True)): the line nearest each layer face moved onto it,
    the lines between consecutive aligned faces spread evenly. x and y stay uniform.
    """
    d: float                            # cell size (µm)
    npml: int                           # PML cells on every face
    n_inner: Tuple[int, int, int]       # cells inside the PML, per axis
    lo: Tuple[float, float, float]      # device-frame coordinate of the volume's low corner (µm)
    z_edges: Optional[Tuple[float, ...]] = None

    @property
    def shape(self) -> Tuple[int, int, int]:
        return tuple(n + 2 * self.npml for n in self.n_inner)

    @property
    def uniform(self) -> bool:
        return self.z_edges is None

    def edges(self, axis: int) -> np.ndarray:
        """Cell edges (µm) along `axis`, whole volume incl. PML."""
        if axis == 2 and self.z_edges is not None:
            return np.asarray(self.z_edges, float)
        return self.lo[axis] + np.arange(self.shape[axis] + 1) * self.d

    def span(self, axis: int, i0: int, i1: int) -> float:
        """Physical length (µm) of cells [i0, i1) along `axis`."""
        e = self.edges(axis)
        return float(e[i1] - e[i0])

    def index(self, axis: int, coord: float) -> int:
        """Grid line nearest to `coord` (µm) on `axis`."""
        if axis == 2 and self.z_edges is not None:
            return int(np.argmin(np.abs(np.asarray(self.z_edges) - coord)))
        return int(round((coord - self.lo[axis]) / self.d))

    def off_grid(self, axis: int, coord: float) -> float:
        """Distance (in nominal cells) from `coord` to the nearest grid line."""
        if axis == 2 and self.z_edges is not None:
            return float(np.min(np.abs(np.asarray(self.z_edges) - coord)) / self.d)
        u = (coord - self.lo[axis]) / self.d
        return abs(u - round(u))


class FDTDXSolver:
    """FDTDX-based FDTD solver. Same role and units as ``FDTDSolver``.

    Args:
        res: grid resolution (cells/µm). Uniform cubic cells of 1/res µm.
            Pick it so the core thickness and the waveguide edges fall on
            grid lines (``grid_alignment()`` reports how far off they are).
            FDTDX has no subpixel averaging for these objects, so an off-grid
            layer is rasterized at a different thickness.
        sim_width: y-span inside the PML (µm), as in ``FDTDSolver``.
        sim_height: z-span inside the PML (µm), as in ``FDTDSolver``.
        dpml: PML thickness (µm). Rounded to whole cells.
        source_margin: x-offset of the mode source from the left PML inner
            edge (µm). The default is 0.25 µm, not 0 as in ``FDTDSolver``:
            FDTDX's mode source is a TFSF plane and must not sit on the PML.
        monitor_margin: x-offset of the output detectors from the right PML
            inner edge (µm).
        num_input_modes / num_output_modes: modes launched (1-based index in
            ``solve(input_mode=...)``) and measured per output port.
        output_monitor_centers / output_monitor_widths: as in ``FDTDSolver``
            (y-centres and y-spans of the output detectors, µm). Widths default
            to ``min(sim_width - 2|yc|, gap to the nearest other port)``, the
            same clamp ``FDTDSolver.solve()`` applies.
        half_domain_aperture: as in ``FDTDSolver`` (solve_section's single-mode
            excited side spans half the domain); passed to the shared
            ``section_fdtd_layout()``.
        three_d: only True is supported for now (see module docstring).
        material_stack: Si / SiO2 index source (``MaterialStack``).
        dispersive: False (default) freezes the index at the band centre.
            True uses ``FDTDSolver``'s single-Lorentzian fit over each run's
            band (``reparam_lorentz``) as an FDTDX Lorentz pole; None inherits
            the stack's own setting, as ``FDTDSolver(dispersive=None)``. Plain
            stacks only (a layered ``fdtdx_layers`` stack raises). Mode solves
            (``section_mode_neff``, ``mode_neff``) then use the fitted index at
            each wavelength.
        run_time: total simulated time (s). None picks
            ``run_time_factor * (pulse delay + transit time)``, with the transit
            time from a group index of ``group_index_guess``.
        run_time_factor / group_index_guess: see run_time.
        energy_threshold: if set, stop early once the total field energy
            (FDTDX units, absolute) falls below this value, after the pulse and
            one transit (``fdtdx.EnergyThresholdCondition``).
        source_bandwidth_factor: Gaussian spectral sigma as a multiple of the
            requested frequency span. For a single wavelength it multiplies 10%
            of the centre frequency instead.
        filter_pol: FDTDX's mode polarization filter ("te", "tm" or None).
            None (default) orders modes by Re(neff) only, the same ordering
            meow uses, so band k means the same mode in both engines.
        subpixel_smoothing: Farjadpour subpixel smoothing (MEEP's method) of
            the waveguide. Plain stacks are then drawn as an FDTDX
            ``GDSLayerObject`` with a fractional fill (8x8 supersampled in
            x-y, exact in z), and the z grid is shifted so the core's bottom
            face is a grid line (only the top face may then be fractional).
            Removes the staircase error of off-grid widths and thicknesses
            (``tests/test_fdtdx_solver.py::test_subpixel_smoothing_*``). For
            layered stacks only the x-y edges are smoothed (layer faces still
            snap). Off by default, which keeps earlier results unchanged.
        subpixel_full_tensor: with subpixel_smoothing, keep FDTDX's full 3x3
            smoothing tensor (accurate for tilted or curved walls, ~3x heavier
            update) instead of its default diagonal one (exact only for walls
            along the grid axes). Needs the ``tidy3d-extras`` package: the mode
            sources and detectors then see an anisotropic permittivity, which
            tidy3d's base mode solver refuses (fdtdx 0.6.3, tidy3d 2.12).
        z_align_faces: layer-aligned z grid. The z line nearest each layer face
            (the core faces of a plain stack, every finite face of a layered
            ``fdtdx_layers`` stack) is moved onto the face and the lines between
            consecutive aligned faces are spread evenly, so all faces are exact at
            any resolution and each layer has equal cells (a cell thinner than 0.25
            nominal cells raises; the time step shrinks with the smallest cell).
            x and y stay uniform. The run uses FDTDX's
            ``RectilinearGrid``. With angled walls the faces of every wall slice
            are aligned too, so each cell holds exactly one slice of the staircase
            (on a plain uniform grid the slice faces fall between lines and the
            n_eff of a 65 deg strip scattered +-0.03 with resolution, BEEF #44).
            None (default): on for stacks with angled walls, off otherwise (uniform
            grid, faces snapped to the nearest line, as before). Complements
            subpixel_smoothing, which for layered stacks smooths only the x-y edges.
        backend: FDTDX backend, "gpu" (default; falls back to CPU when no GPU
            is found), "cpu", "tpu" or "METAL".
        dtype: "float32" (default) or "float64". float64 needs
            ``jax.config.update("jax_enable_x64", True)`` before the first JAX call.
            float32 runs with x64 switched off inside each solver call, also
            when meow has switched it on for the process.
    """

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
        output_monitor_centers: Optional[List[float]] = None,
        output_monitor_widths: Optional[List[float]] = None,
        half_domain_aperture: bool = False,
        three_d: bool = True,
        material_stack: MaterialStack = SOI_160,
        dispersive: Optional[bool] = False,
        run_time: Optional[float] = None,
        run_time_factor: float = 3.0,
        group_index_guess: float = 4.5,
        energy_threshold: Optional[float] = None,
        source_bandwidth_factor: float = 2.0,
        filter_pol: Optional[str] = None,
        subpixel_smoothing: bool = False,
        subpixel_full_tensor: bool = False,
        z_align_faces: Optional[bool] = None,
        backend: str = "gpu",
        dtype: str = "float32",
    ):
        if not three_d:
            raise NotImplementedError("FDTDXSolver: only three_d=True is implemented so far.")
        if filter_pol not in (None, "te", "tm"):
            raise ValueError(f"filter_pol must be None, 'te' or 'tm', got {filter_pol!r}")
        if backend not in ("gpu", "cpu", "tpu", "METAL"):
            raise ValueError(f"backend must be 'gpu', 'cpu', 'tpu' or 'METAL', got {backend!r}")
        if dtype not in ("float32", "float64"):
            raise ValueError(f"dtype must be 'float32' or 'float64', got {dtype!r}")
        if source_margin <= 0:
            raise ValueError("source_margin must be > 0: the TFSF mode source cannot sit on the PML.")
        self.res = float(res)
        self.sim_width = float(sim_width)
        self.sim_height = float(sim_height)
        self.dpml = float(dpml)
        self.source_margin = float(source_margin)
        self.monitor_margin = float(monitor_margin)
        self.num_input_modes = int(num_input_modes)
        self.num_output_modes = int(num_output_modes)
        self.output_monitor_centers = list(output_monitor_centers or [])
        self.output_monitor_widths = output_monitor_widths
        self.half_domain_aperture = bool(half_domain_aperture)
        self.three_d = True
        self.material_stack = material_stack
        if not getattr(material_stack, "is_isotropic", lambda: True)():
            # Diagonal core (BEEF #29), plain, angled-wall and layered stacks alike (a layer
            # table entry is then a DiagEps). FDTDX's subpixel smoothing keeps only eps_xx of
            # the media at a smoothed interface (fdtdx#400).
            if subpixel_smoothing:
                raise NotImplementedError("FDTDXSolver: subpixel_smoothing with an anisotropic core "
                                          "drops eps_yy/eps_zz and off-diagonal terms at the "
                                          "interfaces (fdtdx#400); "
                                          "pass subpixel_smoothing=False.")
            if dispersive:
                material_stack.require_isotropic("FDTDXSolver(dispersive=True)")
        self.dispersive = None if dispersive is None else bool(dispersive)
        self.run_time = run_time
        self.run_time_factor = float(run_time_factor)
        self.group_index_guess = float(group_index_guess)
        self.energy_threshold = energy_threshold
        self.source_bandwidth_factor = float(source_bandwidth_factor)
        self.filter_pol = filter_pol
        self.subpixel_smoothing = bool(subpixel_smoothing)
        self.subpixel_full_tensor = bool(subpixel_full_tensor)
        if z_align_faces is None:             # angled walls: exact slice faces (BEEF #44)
            z_align_faces = stack_has_slanted_walls(material_stack)
        self.z_align_faces = bool(z_align_faces)
        if self.subpixel_full_tensor:
            try:
                import tidy3d_extras  # noqa: F401
            except ImportError as exc:
                raise ImportError(
                    "FDTDXSolver(subpixel_full_tensor=True): the mode sources/detectors then need "
                    "tidy3d's tensorial mode solver, which is in the separate tidy3d-extras package "
                    "(pip install 'tidy3d[extras]'). Use the diagonal tensor (the default).") from exc
        self.backend = backend
        self.dtype = dtype
        # Same derived stub as FDTDSolver: source and monitors sit in straight waveguide.
        self.waveguide_length = max(source_margin, monitor_margin) + 0.25
        self._pin_cpu_default()

    # ------------------------------------------------------------------
    # Device handling (see _on_fdtdx_device)
    # ------------------------------------------------------------------
    def _jax_device(self):
        """The JAX device FDTDX runs on: the first device of `backend`, or the
        CPU if that platform is not available (FDTDX's own fallback)."""
        import jax
        platform = {"gpu": "gpu", "tpu": "tpu", "METAL": "METAL", "cpu": "cpu"}[self.backend]
        try:
            return jax.devices(platform)[0]
        except RuntimeError:
            if platform != "cpu":
                logger.warning("FDTDXSolver: no %s device found, running on CPU.", platform)
            return jax.devices("cpu")[0]

    def _pin_cpu_default(self) -> None:
        """Keep JAX's process-wide default device on the CPU when FDTDX runs on
        an accelerator. BEEF's other JAX user, meow (via sax's CPU-only KLU
        solver), must stay on the CPU, and on a GPU node an unset default
        means GPU. FDTDX itself is placed on its device explicitly."""
        if self.backend == "cpu":
            return
        import jax
        if jax.config.read("jax_platform_name") in ("", None) and jax.default_backend() != "cpu":
            jax.config.update("jax_platform_name", "cpu")
            logger.info("FDTDXSolver: JAX default device pinned to CPU (meow/sax need it); "
                        "FDTDX runs on %s explicitly.", self._jax_device())

    # ------------------------------------------------------------------
    # Grid
    # ------------------------------------------------------------------
    @property
    def d(self) -> float:
        return 1.0 / self.res

    def _n_cells(self, span: float, parity: Optional[int] = None) -> int:
        """Cells covering `span` µm (rounded up), with the requested parity so the
        axis centre lands on a grid line (even) or a cell centre (odd)."""
        n = int(math.ceil(span / self.d - 1e-9))
        if parity is not None and n % 2 != parity:
            n += 1
        return n

    def build_grid(self, length: float) -> FDTDXGrid:
        """Grid for a device of body length `length` (µm).

        x and y use an even cell count so x = 0 and y = 0 are grid lines. z
        takes the parity of the core thickness in cells, so both core faces
        (±wg_height/2) fall on grid lines whenever wg_height is a whole number
        of cells.
        """
        npml = max(1, int(round(self.dpml / self.d)))
        nx = self._n_cells(length + 2 * self.waveguide_length, parity=0)
        ny = self._n_cells(self.sim_width, parity=0)
        nz, z_lo = self._z_axis(npml)
        lo = tuple(-(n / 2 + npml) * self.d for n in (nx, ny)) + (z_lo,)
        return self._align_z(FDTDXGrid(d=self.d, npml=npml, n_inner=(nx, ny, nz), lo=lo))

    def _z_faces(self) -> List[float]:
        """Every finite layer face (µm, device frame) the z grid should resolve: the core
        faces of a plain stack, all background / extrusion faces of a layered one."""
        spec = self._layer_spec(None)
        h = self.material_stack.wg_height
        faces = {-h / 2, h / 2}
        if spec is not None:
            faces = {z for b in spec["background"] for z in b[:2]}
            faces |= {z for e in spec["extrusions"] for z in e[1:3]}
            faces -= set(spec.get("exempt", ()))
            # every angled-wall slice face too (spaced ~1 cell): each cell then holds one slice
            faces |= {z for e in spec["extrusions"] if isinstance(e[0], tuple) and "sw" in e[0]
                      for z in e[1:3]}
        return sorted(z for z in faces if np.isfinite(z))

    def _align_z(self, grid: FDTDXGrid) -> FDTDXGrid:
        """With z_align_faces: the grid with the z line nearest each layer face moved onto
        it (PML lines and the inner-region boundary lines stay put), then the lines between
        consecutive fixed lines spread evenly, so every layer has equal cells. A face that would
        take an already-moved line goes to the neighbouring line on its side; cells thinner than
        0.25 nominal cells raise (raise res or move the faces apart)."""
        if not self.z_align_faces:
            return grid
        import dataclasses
        e = grid.edges(2).copy()
        lo_i, hi_i = grid.npml + 1, grid.npml + grid.n_inner[2] - 1      # movable lines
        used = set()
        for z in self._z_faces():
            if not (e[lo_i] - 0.5 * grid.d <= z <= e[hi_i] + 0.5 * grid.d):
                continue                                   # outside the inner region
            order = np.argsort(np.abs(e - z))
            for k in order[:3]:
                k = int(k)
                if lo_i <= k <= hi_i and k not in used:
                    e[k] = z
                    used.add(k)
                    break
            else:
                raise ValueError(f"z_align_faces: no free grid line near face z = {z:.4f} um")
        # Spread the lines evenly between consecutive fixed lines (aligned faces and the
        # inner-region boundaries), so each layer has equal cells instead of one 0.6-1.4 cell
        # next to each face: a single moved line gave a first-order n_eff error whose sign
        # followed the cell (shrunk core edge cells read high, stretched ones low; BEEF #44).
        fixed = sorted(used | {lo_i - 1, hi_i + 1})
        for k0, k1 in zip(fixed[:-1], fixed[1:]):
            if k1 - k0 > 1:
                e[k0:k1 + 1] = np.linspace(e[k0], e[k1], k1 - k0 + 1)
        w = np.diff(e)
        if np.any(w < 0.25 * grid.d):
            k = int(np.argmin(w))
            raise ValueError(f"z_align_faces: cell {k} would be {w[k] * 1000:.2f} nm thick "
                             f"(< 0.25 x {grid.d * 1000:.1f} nm); layer faces too close for res {self.res:g}")
        return dataclasses.replace(grid, z_edges=tuple(float(v) for v in e))

    def _smooth_plain(self) -> bool:
        """Subpixel smoothing of a plain (single-core) stack: see subpixel_smoothing."""
        return self.subpixel_smoothing and self._layer_spec(None) is None

    def _z_axis(self, npml: int) -> Tuple[int, float]:
        """(inner z cell count, z of the volume's low corner incl. PML).

        Default: z = 0 centred, with the parity of the core thickness in cells, so
        both core faces are grid lines when wg_height is a whole number of cells.
        With subpixel smoothing on a plain stack and a fractional core thickness, the
        bottom face -wg_height/2 is put on a grid line instead (the smoothed
        GDSLayerObject fills fractionally only from its bottom grid line up)."""
        h = self.material_stack.wg_height
        h_cells = h / self.d
        if self._smooth_plain() and not self.z_align_faces and abs(h_cells - round(h_cells)) > 1e-6:
            n_below = int(math.ceil((self.sim_height - h) / 2 / self.d - 1e-9))
            n_core = int(math.ceil(h_cells - 1e-9))
            return 2 * n_below + n_core, -h / 2 - (n_below + npml) * self.d
        nz = self._n_cells(self.sim_height, parity=int(round(h_cells)) % 2)
        return nz, -(nz / 2 + npml) * self.d

    def grid_alignment(self, geometry: DeviceGeometry) -> Dict[str, float]:
        """Worst distance (in cells) of the device's layer faces from a grid line.

        Keys: "z" for the core faces, "y" and "x" for the waveguide polygon
        vertices. 0 means that axis rasterizes exactly; 0.5 is the worst case,
        where a face is shifted by half a cell and the waveguide comes out up
        to one cell wider or narrower.
        """
        grid = self.build_grid(geometry.total_length)
        h = self.material_stack.wg_height
        out = {"z": max(grid.off_grid(2, -h / 2), grid.off_grid(2, h / 2)), "y": 0.0, "x": 0.0}
        x_in = grid.n_inner[0] * grid.d / 2
        spec = self._layer_spec(None)
        if spec is not None:
            # every finite layer face inside the domain (not counted: the conformal coat's
            # rounded-top slices, which approximate a curve anyway)
            out["z"] = max([out["z"]] + [grid.off_grid(2, z) for z in self._layer_faces(spec, grid)])
        for poly in self._polygons(geometry, grid):
            for x, y in poly:
                if abs(x) < x_in:       # vertices inside the PML (stub ends) do not matter
                    out["x"] = max(out["x"], grid.off_grid(0, x))
                out["y"] = max(out["y"], grid.off_grid(1, y))
        return out

    def _polygons(self, geometry: DeviceGeometry, grid: FDTDXGrid) -> List[List[Tuple[float, float]]]:
        """Waveguide polygons, extended half the PML into it (FDTDX's
        extend_material_to_pml carries them the rest of the way)."""
        stub = self.waveguide_length + 0.5 * grid.npml * grid.d
        return [list(map(tuple, p)) for p in geometry.polygons(stub_length=stub).get(_WG_LAYER, [])]

    # ------------------------------------------------------------------
    # Layered stacks (material_stack.fdtdx_layers)
    # ------------------------------------------------------------------
    def _layer_spec(self, wavelengths):
        """(background, extrusions) of a layered material stack, or None for a plain
        single-core, vertical-wall stack.

        Protocol: ``material_stack.fdtdx_layers(wavelength) -> {"background": [(z0, z1,
        eps)], "extrusions": [(layer, z0, z1, eps[, sidewall_angle[, reference_plane]])]}``,
        device frame (µm, core centred on z = 0), eps frozen at `wavelength` (a run's band
        mean). Drawn in order over the volume's cladding, later entries winning: each
        background entry fills the whole x-y cross-section between z0 and z1 (±inf
        allowed); each extrusion fills the geometry's polygons on `layer` (geometry.polygons
        / section_gds) between z0 and z1. Optional key "coat_faces_exempt": z values left
        out of grid_alignment().

        Angled walls (an extrusion's sidewall_angle != 90, or a plain stack's
        ``sidewall_angle``; a plain slanted stack is drawn as a one-layer layered stack):
        the extrusion is split into ``round((z1 - z0) / d)`` z slices, about one per z
        cell, each filling the layer's polygons offset to the wall's outline at the slice's
        mid-height (``beef/geometry/sidewall.py``, the offset every solver shares). Slice
        layers are keyed ``(layer[0], layer[1], "sw", k)``; ``spec["slices"]`` maps them to
        ``(layer, offset_um)`` for ``_layer_polygons`` (``(layer, offset_um, (dx, dy))``
        for a leaning wall, BEEF #28: the slice is also translated by the lean), and their
        inner faces are exempt from grid alignment.
        """
        fn = getattr(self.material_stack, "fdtdx_layers", None)
        wl0 = 1.55 if wavelengths is None else float(np.mean(np.atleast_1d(wavelengths)))
        if fn is not None:
            spec = fn(wl0)
            background = [tuple(b) for b in spec.get("background", [])]
            extrusions = [as_extrusion(e) for e in spec.get("extrusions", [])]
            exempt = list(spec.get("coat_faces_exempt", ()))
        elif getattr(self.material_stack, "has_slanted_walls", lambda: False)():
            ms = self.material_stack
            h = ms.wg_height
            background, exempt = [], []
            core_eps = ms.core_eps(wl0) if hasattr(ms, "core_eps") else ms.core_index(wl0) ** 2
            extrusions = [as_extrusion((_WG_LAYER, -h / 2, h / 2, core_eps, stack_wall_profile(ms)))]
        else:
            return None
        out, slices = [], {}
        for e in extrusions:
            if e.vertical:
                out.append(tuple(e[:4]))
                continue
            for k, (za, zb, off, shift) in enumerate(profile_slices(e.z0, e.z1, e.profile, self.d)):
                key = (e.layer[0], e.layer[1], "sw", len(slices))
                # (layer, offset) as before; a leaning wall (BEEF #28) adds its (dx, dy)
                slices[key] = (tuple(e.layer), off) + ((shift,) if e.lean else ())
                out.append((key, za, zb, e.eps))
                if k:
                    exempt.append(za)
        return {"background": background, "extrusions": out, "exempt": tuple(exempt),
                "slices": slices}

    @staticmethod
    def _layer_faces(spec, grid: FDTDXGrid) -> List[float]:
        z_lo, z_hi = grid.edges(2)[0], grid.edges(2)[-1]
        faces = [z for b in spec["background"] for z in b[:2]]
        faces += [z for e in spec["extrusions"] for z in e[1:3]]
        return [z for z in faces if np.isfinite(z) and z_lo < z < z_hi
                and not any(abs(z - x) < 1e-9 for x in spec["exempt"])]

    TIE_GROW = 1e-6     # µm: layered polygons are grown by this (1 pm) before rasterizing

    def _layer_polygons(self, spec, polys_by_layer, shift: float = 0.0) -> Dict:
        """{layer: [polygon]} for the stack's extrusion layers, x shifted by `shift`.

        Each polygon is grown by TIE_GROW (miter joins). A vertex or edge exactly on a cell
        centre (e.g. a 460 nm rib at 20 nm cells) is otherwise a tie that FDTDX's
        object-frame rasterization and cross_section_eps / _plane_eps resolve differently
        on float noise; grown, every tie lands inside, symmetrically, in both."""
        import gdstk
        layers = {e[0] for e in spec["extrusions"]}
        slices = spec.get("slices", {})
        out = {}
        for k in layers:
            grown = []
            src = polys_by_layer.get(k, [])
            if k in slices:                   # angled-wall slice: the wall's outline there
                layer, off = slices[k][:2]
                src = offset_polygons(polys_by_layer.get(layer, []), off)
                if len(slices[k]) > 2:        # leaning wall: the slice's lateral shift
                    src = shift_polygons(src, *slices[k][2])
            for p in src:
                q = [(x + shift, y) for x, y in p]
                grown += [list(map(tuple, g.points)) for g in
                          gdstk.offset(gdstk.Polygon(q), self.TIE_GROW, join="miter",
                                                      precision=1e-9)]
            out[k] = grown
        return out

    def _all_polygons(self, geometry: DeviceGeometry, grid: FDTDXGrid, spec):
        stub = self.waveguide_length + 0.5 * grid.npml * grid.d
        return self._layer_polygons(spec, geometry.polygons(stub_length=stub))

    @staticmethod
    def _z_cells(grid: FDTDXGrid, z0: float, z1: float) -> Tuple[int, int]:
        """[i0, i1) global z cell range of a layer, faces snapped to the nearest grid line
        (the rule the FDTDX objects are placed by), clipped to the volume."""
        n = grid.shape[2]
        i0 = 0 if not np.isfinite(z0) else min(max(grid.index(2, z0), 0), n)
        i1 = n if not np.isfinite(z1) else min(max(grid.index(2, z1), 0), n)
        return i0, max(i0, i1)

    @classmethod
    def _raster_layers(cls, spec, polys, x: float, yc, iz, grid: FDTDXGrid, eps_clad) -> np.ndarray:
        """eps[ny, nz] of the cross-section at x: y cell centres yc, global z cell indices iz,
        exactly as _layered_objects draws it. A table with a diagonal entry (`DiagEps`,
        BEEF #29) gives eps[3, ny, nz], components x, y, z (isotropic entries on all three); one
        with a full tensor (`FullEps`, BEEF #30) eps[9, ny, nz], row-major components."""
        from matplotlib.path import Path
        iz = np.asarray(iz)
        entries = [b[2] for b in spec["background"]] + [e[3] for e in spec["extrusions"]]
        nc = max(_n_components(e) for e in [float(eps_clad)] + entries)
        eps = np.empty((nc, len(yc), len(iz)))
        eps[:] = _components(float(eps_clad), nc).reshape(-1, 1, 1)

        def comp(e):
            return _components(e, nc).reshape(-1, 1, 1) if nc > 1 else float(e)

        def zsel(z0, z1):
            i0, i1 = cls._z_cells(grid, z0, z1)
            return (iz >= i0) & (iz < i1)

        for z0, z1, e in spec["background"]:
            eps[:, :, zsel(z0, z1)] = comp(e)
        pts = np.column_stack([np.full(len(yc), x), yc])
        for layer, z0, z1, e in spec["extrusions"]:
            in_y = np.zeros(len(yc), bool)
            for poly in polys.get(layer, []):
                in_y |= Path(np.asarray(poly)).contains_points(pts)
            sel = np.ix_(np.arange(eps.shape[0]), in_y, zsel(z0, z1))
            eps[sel] = comp(e)
        return eps if nc > 1 else eps[0]

    def _layered_objects(self, grid: FDTDXGrid, spec, polys, vol, clad_eps):
        """FDTDX objects + constraints for a layered stack (see _layer_spec)."""
        fdtdx = self._fdtdx()
        eps_list = [float(clad_eps)] + [b[2] for b in spec["background"]] + [e[3] for e in spec["extrusions"]]
        names = {}
        for e in eps_list:
            names.setdefault(_eps_key(e), f"m{len(names)}")
        # a DiagEps (anisotropic core, BEEF #29) is FDTDX's (eps_x, eps_y, eps_z) = device x, y, z,
        # a FullEps (rotated crystal, BEEF #30) its row-major 9-tuple (the _eps_key)
        mats = {n: fdtdx.Material(permittivity=e) for e, n in names.items()}

        def z_cells(z0, z1):
            i0, i1 = self._z_cells(grid, z0, z1)
            return i0, i1 - i0

        objs, cons, order = [], [], 0
        for k, (z0, z1, e) in enumerate(spec["background"]):
            iz0, nzc = z_cells(z0, z1)
            if nzc <= 0:
                continue
            order += 1
            o = fdtdx.UniformMaterialObject(name=f"bg{k}", material=mats[names[_eps_key(e)]],
                                            partial_grid_shape=(None, None, nzc), placement_order=order)
            objs.append(o)
            cons += [o.same_size(vol, axes=(0, 1)),
                     self._at(o, grid, (0, 0, iz0))]
        # GDS coordinates are the device frame; the objects span the whole x-y cross-section,
        # so the device-frame point at the volume centre maps to the object centre.
        centre = tuple((grid.lo[a] + 0.5 * grid.shape[a] * grid.d) * UM for a in (0, 1))
        for k, (layer, z0, z1, e) in enumerate(spec["extrusions"]):
            iz0, nzc = z_cells(z0, z1)
            pl = [np.asarray(p, float) * UM for p in polys.get(layer, [])]
            if nzc <= 0 or not pl:
                continue
            order += 1
            o = fdtdx.GDSLayerObject(name=f"layer{k}_{layer[0]}_{layer[1]}", polygons=pl, gds_center=centre,
                                     material_name=names[_eps_key(e)], materials=mats, axis=2,
                                     thickness=grid.span(2, iz0, iz0 + nzc) * UM, partial_grid_shape=(None, None, nzc),
                                     placement_order=order, subpixel_smoothing=self.subpixel_smoothing,
                                     subpixel_full_tensor=self.subpixel_full_tensor)
            objs.append(o)
            cons += [o.same_size(vol, axes=(0, 1)),
                     self._at(o, grid, (0, 0, iz0))]
        return objs, cons

    # ------------------------------------------------------------------
    # Materials and source spectrum
    # ------------------------------------------------------------------
    def _fdtdx(self):
        """The fdtdx module; with a full-tensor core (BEEF #30) also its tensorial mode solver."""
        fdtdx = _import_fdtdx()
        if getattr(self.material_stack, "has_full_tensor", lambda: False)():
            _enable_tensorial_modes()
        return fdtdx

    def _eps(self, wavelengths) -> Tuple[float, float]:
        """(core, clad) permittivity frozen at the band mean (non-dispersive runs). An
        anisotropic core gives a (eps_x, eps_y, eps_z) tuple in the device frame, a rotated
        crystal (BEEF #30) a `FullEps`."""
        wl0 = float(np.mean(wavelengths))
        ms = self.material_stack
        if getattr(ms, "has_full_tensor", lambda: False)():
            return ms.core_eps(wl0), ms.clad_index(wl0) ** 2
        if not getattr(ms, "is_isotropic", lambda: True)():
            return tuple(n ** 2 for n in ms.core_indices(wl0)), ms.clad_index(wl0) ** 2
        return (ms.core_index(wl0) ** 2, ms.clad_index(wl0) ** 2)

    def _is_dispersive(self, wavelengths) -> bool:
        """Dispersion is on for this band: the flag (None inherits the stack) and a
        real band (a single wavelength has nothing to disperse over)."""
        on = self.material_stack.resolve_dispersive(self.dispersive) if hasattr(
            self.material_stack, "resolve_dispersive") else bool(self.dispersive)
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        return bool(on) and wl.size > 1 and float(np.ptp(wl)) > 0

    def _lorentz_fits(self, wavelengths):
        """{"core"|"clad": (eps_inf, sigma, lam0)} of FDTDSolver's single-Lorentzian fit
        eps(wl) = eps_inf + sigma*wl^2/(wl^2 - lam0^2) over this band."""
        from ..materials.stack import reparam_lam0, reparam_lorentz
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        lam0 = reparam_lam0(wl)
        out = {}
        for name, kind in (("core", getattr(self.material_stack, "core_kind", "si")),
                           ("clad", getattr(self.material_stack, "clad_kind", "sio2"))):
            eps_inf, sigma, _ = reparam_lorentz(kind, wl, lam0=lam0)
            out[name] = (eps_inf, sigma, lam0)
        return out

    def _eps_at(self, wavelength: float, band) -> Tuple[float, float]:
        """(core, clad) permittivity a run over `band` sees at `wavelength`: the
        Lorentzian fit when dispersive, else the band-mean index."""
        if not self._is_dispersive(band):
            return self._eps(band)
        if hasattr(self.material_stack, "require_isotropic"):
            self.material_stack.require_isotropic("FDTDXSolver(dispersive=True)")
        wl = float(wavelength)
        return tuple(e + s * wl ** 2 / (wl ** 2 - l0 ** 2)
                     for e, s, l0 in (self._lorentz_fits(band)[k] for k in ("core", "clad")))

    def _materials(self, wavelengths):
        """(core, clad) fdtdx.Material for a run over `wavelengths`."""
        fdtdx = self._fdtdx()
        if not self._is_dispersive(wavelengths):
            e_core, e_clad = self._eps(wavelengths)
            if isinstance(e_core, FullEps):     # rotated crystal: row-major 9 components
                e_core = e_core.row_major()
            elif isinstance(e_core, tuple):     # diagonal core, (x, y, z) = FDTDX's axes
                e_core = tuple(float(e) for e in e_core)
            return fdtdx.Material(permittivity=e_core), fdtdx.Material(permittivity=e_clad)
        if hasattr(self.material_stack, "require_isotropic"):
            self.material_stack.require_isotropic("FDTDXSolver(dispersive=True)")
        from fdtdx.dispersion import DispersionModel, LorentzPole
        mats = []
        for k in ("core", "clad"):
            eps_inf, sigma, lam0 = self._lorentz_fits(wavelengths)[k]
            pole = LorentzPole(resonance_frequency=2 * math.pi * C0 / (lam0 * UM), damping=0.0,
                               delta_epsilon=float(sigma))
            mats.append(fdtdx.Material(permittivity=float(eps_inf),
                                       dispersion=DispersionModel(poles=(pole,))))
        return tuple(mats)

    SMOOTH_SUPERSAMPLE = 8     # in-plane fill-fraction samples per axis (GDSLayerObject default)

    def _raster_plain(self, polys, x: float, y_edges, z_edges, eps_core,
                      eps_clad: float) -> np.ndarray:
        """eps[ny, nz] of a plain-stack cross-section at device-frame x on the cells
        between y_edges / z_edges, as the FDTD scene draws it: binary at cell centres,
        or, with subpixel smoothing, the fill fraction (y supersampled, z exact) times
        the contrast (the arithmetic mean; the mode solve takes one isotropic eps).
        A diagonal core (eps_core a 3-tuple) gives eps[3, ny, nz], components x, y, z; a full
        tensor (`FullEps`) eps[9, ny, nz], row-major (the cladding has zero off-diagonals)."""
        if isinstance(eps_core, FullEps):
            diag = (0, 4, 8)
            return np.stack([self._raster_plain(polys, x, y_edges, z_edges, float(e),
                                                eps_clad if k in diag else 0.0)
                             for k, e in enumerate(eps_core.row_major())])
        if isinstance(eps_core, tuple):
            return np.stack([self._raster_plain(polys, x, y_edges, z_edges, float(e), eps_clad)
                             for e in eps_core])
        from matplotlib.path import Path
        y_edges, z_edges = np.asarray(y_edges, float), np.asarray(z_edges, float)
        h = self.material_stack.wg_height
        smooth = self._smooth_plain()
        n_s = self.SMOOTH_SUPERSAMPLE if smooth else 1
        dy = np.diff(y_edges)
        ys = (y_edges[:-1, None] + (np.arange(n_s)[None, :] + 0.5) / n_s * dy[:, None]).ravel()
        inside = np.zeros(ys.size, bool)
        pts = np.column_stack([np.full(ys.size, x), ys])
        for poly in polys:
            inside |= Path(np.asarray(poly)).contains_points(pts)
        f_y = inside.reshape(-1, n_s).mean(axis=1)
        if smooth:
            lo, hi = np.maximum(z_edges[:-1], -h / 2), np.minimum(z_edges[1:], h / 2)
            f_z = np.clip(hi - lo, 0.0, None) / np.diff(z_edges)
        else:
            f_z = (np.abs(0.5 * (z_edges[1:] + z_edges[:-1])) < h / 2).astype(float)
        return eps_clad + (eps_core - eps_clad) * np.outer(f_y, f_z)

    def _spectrum(self, wavelengths) -> Tuple[float, float]:
        """(centre frequency, Gaussian spectral sigma) in Hz."""
        f = C0 / (np.asarray(wavelengths, float) * UM)
        f0 = 0.5 * (f.max() + f.min())
        span = f.max() - f.min()
        sigma = self.source_bandwidth_factor * (span if span > 0 else 0.1 * f0)
        edge = np.exp(-0.5 * ((f - f0) / sigma) ** 2).min()
        if edge < 0.1:
            logger.warning("FDTDXSolver: source spectrum at the band edges is %.3f of peak; "
                           "raise source_bandwidth_factor.", edge)
        return float(f0), float(sigma)

    def _resolved_run_time(self, length: float, sigma_f: float) -> float:
        if self.run_time is not None:
            return float(self.run_time)
        sigma_t = 1.0 / (2 * math.pi * sigma_f)
        pulse = 12.0 * sigma_t                              # FDTDX delays the peak by 6 sigma_t
        transit = (length + 2 * self.waveguide_length) * UM * self.group_index_guess / C0
        return self.run_time_factor * (pulse + transit)

    # ------------------------------------------------------------------
    # Mode solve on the FDTDX grid
    # ------------------------------------------------------------------
    def cross_section_eps(self, geometry: DeviceGeometry, x: float, wavelength,
                          grid: Optional[FDTDXGrid] = None, at: Optional[float] = None) -> np.ndarray:
        """Relative permittivity [ny, nz] of the cross-section at device-frame x
        (inner region, no PML), rasterized the way FDTDX draws it (cell centres, or
        fill fractions with subpixel smoothing). `wavelength` may be a band: the
        index is frozen at its mean, as in a run, or, for a dispersive solver,
        taken from the band's Lorentzian fit at `at` (default: the band mean)."""
        grid = grid or self.build_grid(geometry.total_length)
        band = np.atleast_1d(np.asarray(wavelength, float))
        eps_core, eps_clad = self._eps_at(float(np.mean(band)) if at is None else at, band)
        ny, nz = grid.n_inner[1], grid.n_inner[2]
        y_edges = grid.edges(1)[grid.npml:grid.npml + ny + 1]
        z_edges = grid.edges(2)[grid.npml:grid.npml + nz + 1]
        spec = self._layer_spec(wavelength)
        if spec is not None:
            yc = 0.5 * (y_edges[1:] + y_edges[:-1])
            return self._raster_layers(spec, self._all_polygons(geometry, grid, spec), x, yc,
                                       grid.npml + np.arange(nz), grid, eps_clad)
        return self._raster_plain(self._polygons(geometry, grid), x, y_edges, z_edges,
                                  eps_core, eps_clad)

    @_on_fdtdx_device
    def mode_neff(self, geometry: DeviceGeometry, x: float, wavelength: float,
                  n_modes: int = 1, material_wavelengths=None) -> np.ndarray:
        """neff of the first `n_modes` modes at device-frame x, from FDTDX's own
        mode solver (tidy3d) on the FDTD grid. The same modes the source and
        detectors of a run at this resolution use, ordered by Re(neff) unless
        filter_pol is set.

        material_wavelengths: band whose mean sets the material index. None
        uses `wavelength` itself. Pass a run's wavelengths to get the modes
        that run actually sees, since a run freezes the index at the band
        centre."""
        fdtdx = self._fdtdx()
        import jax.numpy as jnp

        mat_wl = wavelength if material_wavelengths is None else material_wavelengths
        eps = self.cross_section_eps(geometry, x, mat_wl, at=wavelength)
        if self.z_align_faces:                    # non-uniform z: tidy3d on the explicit edges
            grid = self.build_grid(geometry.total_length)
            ny, nz = grid.n_inner[1], grid.n_inner[2]
            ye = grid.edges(1)[grid.npml:grid.npml + ny + 1]
            ze = grid.edges(2)[grid.npml:grid.npml + nz + 1]
            return np.asarray([m[0] for m in self._plane_modes(eps, ye, ze, wavelength, n_modes)])
        # (components, x, y, z): 1 isotropic component, x / y / z of a diagonal core, or the
        # row-major 9 of a full tensor (BEEF #30; FDTDX inverts each cell's 3x3 back)
        inv = jnp.asarray(_invert_eps(eps)[:, None] if eps.ndim == 3 else (1.0 / eps)[None, None])
        dt = jnp.float64 if self.dtype == "float64" else jnp.float32
        out = []
        for k in range(n_modes):
            _, _, neff = fdtdx.compute_mode(
                frequency=C0 / (wavelength * UM), inv_permittivities=inv, inv_permeabilities=1.0,
                resolution=self.d * UM, mode_index=k, filter_pol=self.filter_pol, dtype=dt)
            out.append(complex(np.asarray(neff)))
        return np.asarray(out)

    # ------------------------------------------------------------------
    # Full-device solve
    # ------------------------------------------------------------------
    def _output_widths(self) -> List[float]:
        if self.output_monitor_widths is not None:
            return list(self.output_monitor_widths)
        centers = self.output_monitor_centers
        out = []
        for i, yc in enumerate(centers):
            gaps = [abs(yc - oc) for j, oc in enumerate(centers) if j != i]
            out.append(min(self.sim_width - 2 * abs(yc), min(gaps) if gaps else self.sim_width))
        return out

    def _y_window(self, grid: FDTDXGrid, yc: float, width: float,
                  strict: bool = False) -> Tuple[int, int]:
        """(first index, cell count) of a detector/source window, clipped to the
        inner (non-PML) region. strict=True raises instead of clipping, as
        FDTDSolver.solve_section()'s _check_aperture does."""
        a, b = grid.index(1, yc - width / 2), grid.index(1, yc + width / 2)
        lo_i, hi_i = grid.npml, grid.npml + grid.n_inner[1]
        if strict and (a < lo_i or b > hi_i):
            raise ValueError(
                f"aperture y=[{yc - width / 2:.4f}, {yc + width / 2:.4f}] crosses the PML "
                f"(inner y span +/-{grid.n_inner[1] * grid.d / 2:.4f} um); the missing power "
                f"would read as loss. Narrow it or widen sim_width.")
        i0, i1 = max(a, lo_i), min(b, hi_i)
        if i1 - i0 < 2:
            raise ValueError(f"window centred at y={yc} with width {width} um is under 2 cells")
        return i0, i1 - i0

    # ------------------------------------------------------------------
    # Scene building, shared by solve() and solve_section()
    # ------------------------------------------------------------------
    def _resolved_dtype(self) -> str:
        import jax
        if self.dtype == "float32" and jax.config.jax_enable_x64:
            # Only reached outside the _on_fdtdx_device entry points, which switch
            # x64 off for float32. Under x64 FDTDX builds part of its state (PML) in
            # float64 while the fields are float32, and the time loop fails on the
            # dtype mismatch, so run in float64 here.
            logger.info("FDTDXSolver: jax_enable_x64 is on (e.g. meow was imported); "
                        "running in float64 instead of float32.")
            return "float64"
        return self.dtype

    def _scene(self, grid: FDTDXGrid, polygons, wavelengths, length: float, gradient_config=None):
        """Volume, PML, waveguide polygons (device frame, µm) and the source
        spectrum. Returns (objs, constraints, config, ctx); ctx carries the
        pulse profile and the detector wave characters. gradient_config (an
        fdtdx.GradientConfig) goes into the SimulationConfig before placement, as
        the reversible method's recorder is allocated by fdtdx.place_objects."""
        fdtdx = self._fdtdx()
        import jax.numpy as jnp

        eps_core, eps_clad = self._eps(wavelengths)
        f0, sigma_f = self._spectrum(wavelengths)
        cfg = fdtdx.SimulationConfig(
            time=self._resolved_run_time(length, sigma_f),
            grid=(fdtdx.UniformGrid(spacing=grid.d * UM) if grid.uniform else
                  fdtdx.RectilinearGrid.custom(*(jnp.asarray(grid.edges(a) * UM) for a in range(3)))),
            backend=self.backend,
            dtype=jnp.float64 if self._resolved_dtype() == "float64" else jnp.float32,
            gradient_config=gradient_config)
        if isinstance(polygons, dict) and self._is_dispersive(wavelengths):
            raise NotImplementedError("FDTDXSolver: dispersive=True is not supported for layered "
                                      "(fdtdx_layers) stacks or angled sidewalls (sidewall_angle != 90, "
                                      "drawn as layers); their layer table is frozen per run: pass "
                                      "dispersive=False.")
        core, clad = self._materials(wavelengths)
        vol = fdtdx.SimulationVolume(partial_grid_shape=grid.shape, material=clad, name="volume")
        objs, cons = [vol], []
        bounds, bcons = fdtdx.boundary_objects_from_config(
            fdtdx.BoundaryConfig(**{f"thickness_grid_{s}": grid.npml
                                    for s in ("minx", "maxx", "miny", "maxy", "minz", "maxz")}), vol)
        objs += list(bounds.values())
        cons += bcons
        # Waveguide polygons, each placed by grid index: its bounding box's low
        # corner on the nearest grid line, so on-grid vertices rasterize exactly.
        if isinstance(polygons, dict):         # layered stack: {layer: [polygon]}
            o, c = self._layered_objects(grid, self._layer_spec(wavelengths), polygons, vol, eps_clad)
            objs += o
            cons += c
            polygons = []
        h = self.material_stack.wg_height
        iz0, nzc = grid.index(2, -h / 2), max(1, int(round(h / grid.d)))
        if not grid.uniform:                     # faces are grid lines: exact cell range
            nzc = max(1, grid.index(2, h / 2) - iz0)
        if polygons and self._smooth_plain():
            # Fractional fill (in-plane supersampled, z from the exact thickness above the
            # bottom face, which _z_axis put on a grid line), Farjadpour-smoothed by FDTDX.
            if grid.uniform:
                nzc = int(math.ceil(h / grid.d - 1e-6))
            centre = tuple((grid.lo[a] + 0.5 * grid.shape[a] * grid.d) * UM for a in (0, 1))
            obj = fdtdx.GDSLayerObject(
                name="wg", polygons=[np.asarray(p, float) * UM for p in polygons], gds_center=centre,
                material_name="core", materials={"clad": clad, "core": core}, axis=2,
                thickness=h * UM, partial_grid_shape=(None, None, nzc), placement_order=1,
                subpixel_smoothing=True, subpixel_full_tensor=self.subpixel_full_tensor,
                fill_supersample=self.SMOOTH_SUPERSAMPLE)
            objs.append(obj)
            cons += [obj.same_size(vol, axes=(0, 1)),
                     self._at(obj, grid, (0, 0, iz0))]
            polygons = []
        for k, poly in enumerate(polygons):
            v = np.asarray(poly, float)
            lo_xy = v.min(axis=0)
            centred = (v - 0.5 * (v.min(axis=0) + v.max(axis=0))) * UM
            obj = fdtdx.ExtrudedPolygon(
                name=f"wg{k}", axis=2, vertices=centred, material_name="core",
                materials={"clad": clad, "core": core},
                partial_grid_shape=(None, None, nzc),
                subpixel_smoothing=self.subpixel_smoothing)
            objs.append(obj)
            cons.append(self._at(obj, grid, (max(0, grid.index(0, lo_xy[0])), max(0, grid.index(1, lo_xy[1])), iz0)))
        wc0 = fdtdx.WaveCharacter(frequency=f0)
        ctx = dict(
            wc0=wc0,
            profile=fdtdx.GaussianPulseProfile(center_wave=wc0,
                                               spectral_width=fdtdx.WaveCharacter(frequency=sigma_f)),
            wcs=tuple(fdtdx.WaveCharacter(wavelength=float(wl) * UM) for wl in wavelengths),
        )
        return objs, cons, cfg, ctx

    def _plane(self, kind: str, name: str, grid: FDTDXGrid, ix: int, iy: int, ny: int,
               direction: str, mode: int, ctx: dict):
        """(object, constraint) for an x-normal mode source ("source") or mode
        overlap detector ("detector") spanning the inner z range; mode is 1-based."""
        fdtdx = self._fdtdx()
        shape = (1, ny, grid.n_inner[2])
        if kind == "source":
            obj = fdtdx.ModePlaneSource(
                name=name, partial_grid_shape=shape, direction=direction, mode_index=mode - 1,
                filter_pol=self.filter_pol, temporal_profile=ctx["profile"],
                wave_character=ctx["wc0"])
        else:
            obj = fdtdx.ModeOverlapDetector(
                name=name, partial_grid_shape=shape, direction=direction, mode_index=mode - 1,
                filter_pol=self.filter_pol, wave_characters=ctx["wcs"])
        return obj, self._at(obj, grid, (ix, iy, grid.npml))

    @staticmethod
    def _at(obj, grid: "FDTDXGrid", idx):
        """Constraint putting obj's low corner on grid lines idx = (ix, iy, iz): by index on a
        uniform grid, by the lines' physical coordinates on a layer-aligned (non-uniform) one,
        where FDTDX rejects index-space placement."""
        idx = tuple(int(i) for i in idx)
        if grid.uniform:
            return obj.set_grid_coordinates(axes=(0, 1, 2), sides=("-", "-", "-"), coordinates=idx)
        from fdtdx.objects.object import RealCoordinateConstraint
        return RealCoordinateConstraint(object=obj.name, axes=(0, 1, 2), sides=("-", "-", "-"),
                                        coordinates=tuple(float(grid.edges(a)[i]) * UM for a, i in enumerate(idx)))

    @staticmethod
    def _norm_and_source(grid: FDTDXGrid, x_norm: float, x_src: float, step: int):
        """Grid indices (norm detector, source). The normalization plane is
        FDTDSolver's (monitor_margin from the boundary), since every amplitude
        is referenced to it. The TFSF source must sit strictly upstream of it,
        so it goes at source_margin or one cell upstream of the norm plane,
        whichever is further upstream."""
        ix_norm = grid.index(0, x_norm)
        ix_src = grid.index(0, x_src)
        ix_src = min(ix_src, ix_norm - 1) if step > 0 else max(ix_src, ix_norm + 1)
        if ix_src < grid.npml or ix_src >= grid.npml + grid.n_inner[0]:
            raise ValueError("mode source would sit in the PML: increase source/monitor_margin")
        return ix_norm, ix_src

    @staticmethod
    def _place(objs, cons, cfg):
        fdtdx = _import_fdtdx()
        import jax
        objects, arrays, params, cfg, _ = fdtdx.place_objects(
            object_list=objs, config=cfg, constraints=cons, key=jax.random.PRNGKey(0))
        arrays = fdtdx.extend_material_to_pml(objects=objects, arrays=arrays)
        return objects, arrays, params, cfg

    def _run(self, objects, arrays, params, cfg, min_time: Optional[float] = None,
             show_progress: bool = False):
        """Run one scene; returns (objects, detector_states)."""
        fdtdx = self._fdtdx()
        import jax
        arrays, objects, _ = fdtdx.apply_params(arrays, objects, params, jax.random.PRNGKey(1))
        stop = None
        if self.energy_threshold is not None:
            from fdtdx.fdtd.stop_conditions import EnergyThresholdCondition
            stop = EnergyThresholdCondition(
                threshold=float(self.energy_threshold),
                min_steps=int((min_time or 0.0) / cfg.time_step_duration))
        run = jax.jit(fdtdx.run_fdtd, static_argnames=["show_progress", "progress_callback"])
        _, final = run(arrays=arrays, objects=objects, config=cfg, key=jax.random.PRNGKey(2),
                       show_progress=show_progress, stopping_condition=stop)
        return objects, final.detector_states

    @staticmethod
    def _mode_gauge(mode_E: np.ndarray, propagation_axis: int = 0) -> np.ndarray:
        """Per-frequency unit phase factors that put a detector's modes into one
        fixed phase convention.

        An eigenmode is defined only up to a complex factor, and FDTDX solves
        every detector's mode separately (per detector and per frequency), so
        each port's amplitude carries an arbitrary phase, in practice a random
        sign. Measured: mmi_2x2 inter-port phase -1.598 rad at res 20 but
        +1.565 rad at res 30, while MEEP gave -1.598 / -1.581.

        Convention: of the two transverse E components, take the dominant one,
        c(y, z), and require s = sum(c |c| w) to be real and positive, with
        w = 1 + 0.5 u + 0.25 v (u, v the plane coordinates scaled to [-1, 1]).
        For a mode even in both directions the odd terms of w drop out and this
        is "dominant E positive in the core". The odd terms pin the sign of
        modes that are odd in y or z, where sum(c |c|) alone vanishes.

        mode_E: (n_freq, 3, *spatial) as FDTDX stores it. Returns g with shape
        (n_freq,) such that overlap * g is the overlap with the canonical mode
        (the overlap is linear in the stored mode, so mode -> mode * e^{i t}
        scales it by e^{i t}, and g = conj(s) / |s| undoes that).
        """
        E = np.asarray(mode_E)
        transverse = [a for a in range(3) if a != propagation_axis]
        g = np.ones(E.shape[0], complex)
        for i in range(E.shape[0]):
            comps = [np.squeeze(E[i, a]) for a in transverse]
            c = max(comps, key=lambda f: float(np.sum(np.abs(f) ** 2)))
            c = np.atleast_2d(c)
            u = np.linspace(-1.0, 1.0, c.shape[0])[:, None]
            v = np.linspace(-1.0, 1.0, c.shape[1])[None, :]
            ssum = np.sum(c * np.abs(c) * (1.0 + 0.5 * u + 0.25 * v))
            if abs(ssum) > 0:
                g[i] = np.conj(ssum) / abs(ssum)
        return g

    @classmethod
    def _overlap(cls, objects, states, name) -> np.ndarray:
        """Mode overlap of detector `name` per frequency, in the canonical mode
        phase convention of _mode_gauge (so port phases are reproducible)."""
        obj = objects[name]
        a = np.asarray(obj.compute_overlap(states[name]))
        return a * cls._mode_gauge(obj._mode_E, obj.propagation_axis)

    @_on_fdtdx_device
    def build_simulation(self, geometry: DeviceGeometry, wavelengths, input_mode: int = 1,
                         input_idx: int = 0, source_width: Optional[float] = None):
        """Placed FDTDX scene for one input port of solve(): (objects, arrays,
        params, config, grid).

        Detector names: "norm" (forward overlap of the launched mode at
        FDTDSolver's input-monitor plane, monitor_margin from the PML) and
        "out{i}_m{k}" (port i, 1-based mode k).
        """
        if not self.output_monitor_centers:
            raise ValueError("FDTDXSolver.output_monitor_centers is empty: set the output "
                             "waveguide y-positions (um).")
        if not 1 <= input_mode <= self.num_input_modes:
            raise ValueError(f"input_mode {input_mode} outside 1..{self.num_input_modes}")
        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))
        grid = self.build_grid(geometry.total_length)
        spec = self._layer_spec(wavelengths)
        polys = (self._polygons(geometry, grid) if spec is None
                 else self._all_polygons(geometry, grid, spec))
        objs, cons, cfg, ctx = self._scene(grid, polys, wavelengths, geometry.total_length)

        # Source and its normalization detector at the input port.
        input_ys = list(getattr(geometry, "input_ys", [0.0]))
        y_src = input_ys[input_idx]
        # Positions in the device frame, as FDTDSolver: the domain inside the PML
        # nominally spans +/-(total_length/2 + waveguide_length); the grid may be a
        # little wider (whole, even cell counts) but the planes stay where MEEP has them.
        half = geometry.total_length / 2 + self.waveguide_length
        w_src = source_width if source_width is not None else self.sim_width - 2 * abs(y_src)
        iy, ny = self._y_window(grid, y_src, w_src)
        ix_norm, ix_src = self._norm_and_source(grid, -half + self.monitor_margin,
                                                -half + self.source_margin, +1)
        for kind, name, ix in (("source", "source", ix_src), ("detector", "norm", ix_norm)):
            o, c = self._plane(kind, name, grid, ix, iy, ny, "+", input_mode, ctx)
            objs.append(o)
            cons.append(c)

        # Output detectors: one per (port, mode).
        ix_out = grid.index(0, half - self.monitor_margin)
        for i, (yc, w) in enumerate(zip(self.output_monitor_centers, self._output_widths())):
            iy, ny = self._y_window(grid, yc, w)
            for m in range(1, self.num_output_modes + 1):
                o, c = self._plane("detector", f"out{i}_m{m}", grid, ix_out, iy, ny, "+", m, ctx)
                objs.append(o)
                cons.append(c)
        objects, arrays, params, cfg = self._place(objs, cons, cfg)
        return objects, arrays, params, cfg, grid

    @_timing.timed("fdtdx.solve")
    @_on_fdtdx_device
    def solve(self, geometry: DeviceGeometry, wavelengths: np.ndarray, port: str = "top",
              input_mode: int = 1, input_idx: Optional[int] = None,
              save_dir: Optional[str] = None, cache_only: bool = False,
              show_progress: bool = False, **kwargs) -> SMatrix:
        """Broadband run from one input port, like ``FDTDSolver.solve``.

        Returns an SMatrix with ports "out_0", "out_1", ... (order of
        output_monitor_centers). Entry (out_i, input_mode, k) is the complex
        amplitude of mode k, normalized so |coeff|^2 is the power transmission,
        in BEEF's exp(+i beta x) phase convention.

        `port`/`input_idx` select the excited entry of ``geometry.input_ys``
        exactly as in ``FDTDSolver.solve``. The geometry's
        ``source_aperture_at()`` window, when it has one, narrows the source the
        same way. save_dir/cache_only: see beef.cache.
        """
        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))
        input_ys = list(getattr(geometry, "input_ys", [0.0]))
        idx = input_idx if input_idx is not None else (len(input_ys) - 1 if port == "top" else 0)
        src_w = self.sim_width - 2 * abs(input_ys[idx])
        aperture_at = getattr(geometry, "source_aperture_at", None)
        if aperture_at is not None:
            L_in = geometry.total_length + 2 * self.waveguide_length
            ap = aperture_at(-L_in / 2 + self.source_margin, input_idx=idx, **kwargs)
            if ap is not None:
                src_w = min(ap, src_w)

        def compute():
            objects, arrays, params, cfg, _ = self.build_simulation(
                geometry, wavelengths, input_mode=input_mode, input_idx=idx, source_width=src_w)
            _, sigma_f = self._spectrum(wavelengths)
            min_t = self._resolved_run_time(geometry.total_length, sigma_f) / self.run_time_factor
            objects, states = self._run(objects, arrays, params, cfg, min_time=min_t,
                                        show_progress=show_progress)
            a_in = self._overlap(objects, states, "norm")
            smat = SMatrix(wavelengths=wavelengths)
            for i in range(len(self.output_monitor_centers)):
                for m in range(1, self.num_output_modes + 1):
                    a = self._overlap(objects, states, f"out{i}_m{m}")
                    smat.set(np.conj(a / a_in), port=f"out_{i}", in_mode=input_mode, out_mode=m)
            return smat

        def config():
            from ..cache import build_whole_device_config
            grid = self.build_grid(geometry.total_length)
            call = dict(port=port, input_mode=input_mode, input_idx=idx, resolved_source_width=src_w,
                        wavelengths=wavelengths, kwargs=kwargs,
                        resolved_output_widths=self._output_widths(),
                        **self._cache_extras(wavelengths))
            stub = self.waveguide_length + 0.5 * grid.npml * grid.d
            return build_whole_device_config(self, "solve", call, geometry,
                                             geometry.polygons(stub_length=stub))

        return self._cached("solve", save_dir, cache_only, compute, config)

    # ------------------------------------------------------------------
    # Sections (HybridSolver interface)
    # ------------------------------------------------------------------
    SECTION_PAD = 2     # uniform cells added past each section end, see build_section_grid

    def build_section_grid(self, x0: float, x1: float, stub_left: float = 0.0,
                           stub_right: float = 0.0) -> FDTDXGrid:
        """Grid for the section [x0 - stub_left, x1 + stub_right] (device frame).

        FDTDSolver measures at the section boundary itself, the PML inner edge.
        An FDTDX detector cannot sit in the PML, so the domain gets SECTION_PAD
        extra cells of the (uniform) end cross-section on each side, and the
        measure plane is the grid line at the boundary. The low boundary is
        always a grid line; the high one is one only if the section length is
        a whole number of cells (solve_section warns otherwise).
        """
        npml = max(1, int(round(self.dpml / self.d)))
        lo, hi = x0 - stub_left, x1 + stub_right
        nx = int(math.ceil((hi - lo) / self.d - 1e-9)) + 2 * self.SECTION_PAD
        ny = self._n_cells(self.sim_width, parity=0)
        nz, z_lo = self._z_axis(npml)
        x_lo = lo - (self.SECTION_PAD + npml) * self.d
        return self._align_z(FDTDXGrid(d=self.d, npml=npml, n_inner=(nx, ny, nz),
                                       lo=(x_lo, -(ny / 2 + npml) * self.d, z_lo)))

    def _section_polygons(self, geometry, x0, x1, stub_left, stub_right, grid, geometry_kwargs):
        """Section waveguide polygons in the device frame, extended through the
        pad cells and half the PML (extend_material_to_pml does the rest)."""
        ext = (self.SECTION_PAD + 0.5 * grid.npml) * grid.d
        gds = geometry.section_gds(x0, x1, self.sim_width, stub_left=stub_left + ext,
                                   stub_right=stub_right + ext, **geometry_kwargs)
        shift = x0 - stub_left - ext        # section_gds puts x0 - stub_left - ext at x = 0
        spec = self._layer_spec(None)
        if spec is not None:
            return self._layer_polygons(spec, gds, shift)
        return [[(x + shift, y) for x, y in p] for p in gds.get(_WG_LAYER, [])]

    def section_layout(self, geometry, x0, x1, n_modes_in=1, n_modes_out=1, stub_left=0.0,
                       stub_right=0.0, monitor_center=None, monitor_size=None, **geometry_kwargs):
        """The shared FDTDSolver layout (section_fdtd_layout) for this section."""
        from .fdtd import section_fdtd_layout
        return section_fdtd_layout(
            geometry, x0, x1, stub_left, stub_right, n_modes_in, n_modes_out, self.sim_width,
            self.source_margin, self.monitor_margin, self.half_domain_aperture, geometry_kwargs,
            monitor_center=monitor_center, monitor_size=monitor_size)

    def _measure_width(self, geometry, layout, lo, monitor_size, geometry_kwargs) -> float:
        """y-span of the measured side's detector.

        section_fdtd_layout() sizes a single-mode measured side to the bare
        local waveguide width. That is too narrow for FDTDX: tidy3d solves the
        detector's mode with PEC walls at the window edges, so the mode is
        squeezed and its overlap with the real field drops (|T| = 0.94 for a
        straight 0.48 um SOI_160 strip at res 25, against 1.000 with a full
        window). Unless monitor_size was given explicitly, a single-mode
        measured side therefore gets the same window rule as a launch: the
        geometry's own source_aperture_at() at that cross-section when it has
        one (the widest window clear of neighbouring waveguides), else the
        full domain clamped to stay off the PML (sim_width - 2|yc|).
        """
        if layout.n_measure > 1 or monitor_size is not None:
            return layout.mea_w
        eps = min(1e-3, layout.L * 0.01)
        x_dev = lo + (layout.mea_x + eps if layout.mea_x == 0.0 else layout.mea_x - eps)
        full = self.sim_width - 2.0 * abs(layout.mea_c)
        aperture_at = getattr(geometry, "source_aperture_at", None)
        ap = aperture_at(x_dev, **geometry_kwargs) if aperture_at is not None else None
        return min(ap, full) if ap is not None else full

    def _port_layout(self, layout, excite_port, measure_ports, n_modes_in, n_modes_out):
        """The section layout with explicit PortSpec ports, as FDTDSolver's solve_section: the
        excite port's sign picks the launch edge (+1: the low-x edge, source and norm at
        source_margin / monitor_margin from it; -1: the high edge), the measure plane sits
        monitor_margin inside the opposite edge, and n_excite / n_measure are n_modes_in /
        n_modes_out. Apertures come from the PortSpecs (a side without one keeps the
        layout's). Without ports the layout is returned unchanged."""
        if excite_port is None and not measure_ports:
            return layout
        import dataclasses
        sign = int(excite_port.sign if excite_port is not None else measure_ports[0].sign)
        for p in ([excite_port] if excite_port is not None else []) + list(measure_ports):
            self._check_port(p, sign)
        L = layout.L
        fwd = sign == 1
        kw = dict(n_excite=n_modes_in, n_measure=n_modes_out, reverse=not fwd,
                  src_x=self.source_margin if fwd else L - self.source_margin,
                  norm_x=self.monitor_margin if fwd else L - self.monitor_margin,
                  mea_x=L - self.monitor_margin if fwd else self.monitor_margin,
                  kpoint=(float(sign), 0.0, 0.0), alpha_idx=0 if fwd else 1)
        if excite_port is not None:
            kw.update(src_c=excite_port.center, src_width=excite_port.width)
        if measure_ports:
            kw.update(mea_c=measure_ports[0].center, mea_w=measure_ports[0].width)
        return dataclasses.replace(layout, **kw)

    @staticmethod
    def _check_port(port, step: int) -> None:
        """A PortSpec usable by build_section: axis "x", sign along the launch direction."""
        if getattr(port, "axis", "x") != "x":
            raise NotImplementedError("FDTDXSolver: PortSpec axis 'y' is not supported")
        if int(port.sign) != step:
            raise ValueError(f"PortSpec sign {port.sign} does not match the section's launch "
                             f"direction ({'+' if step > 0 else '-'}x)")

    @_on_fdtdx_device
    def build_section(self, geometry, wavelengths, x0, x1, n_modes_in=1, n_modes_out=1,
                      stub_left=0.0, stub_right=0.0, monitor_center=None, monitor_size=None,
                      excite_mode: int = 1, measure_modes: Optional[Sequence[int]] = None,
                      gradient_config=None, mea_positions: Optional[Sequence[float]] = None,
                      excite_port=None, measure_port=None, measure_ports: Optional[Sequence] = None,
                      **geometry_kwargs):
        """Placed FDTDX scene for one excited mode of solve_section().

        Returns (objects, arrays, params, config, grid, layout). Detector names:
        "norm" (excited mode, at FDTDSolver's normalization plane) and "mea_m{m}"
        (measured side, 1-based mode m). gradient_config: optional fdtdx.GradientConfig
        for differentiable runs (placed with the scene; see _scene). mea_positions:
        several measure planes (section-local x, as layout.mea_x) instead of
        layout.mea_x, named "mea{i}_m{m}" (solve_section_multi_length).

        excite_port / measure_port (fdtd.PortSpec, axis "x" only): the source + norm window
        and the measure window at PortSpec.center with PortSpec.width, as FDTDSolver's
        build_section; the planes stay at the layout's x positions, and PortSpec.sign must
        match the section's launch direction. measure_ports: several measure windows in the
        same simulation (e.g. a 1x2 splitter's two outputs), detectors "mea_p{j}_m{m}"
        (j = 0-based port, m = 1-based mode), n_modes_out modes each.
        """
        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))
        if measure_port is not None and measure_ports:
            raise ValueError("give measure_port or measure_ports, not both")
        ports = list(measure_ports) if measure_ports else ([measure_port] if measure_port is not None else [])
        if ports and mea_positions is not None:
            raise ValueError("measure ports and mea_positions cannot be combined")
        layout = self.section_layout(geometry, x0, x1, n_modes_in, n_modes_out, stub_left,
                                     stub_right, monitor_center, monitor_size, **geometry_kwargs)
        layout = self._port_layout(layout, excite_port, ports, n_modes_in, n_modes_out)
        grid = self.build_section_grid(x0, x1, stub_left, stub_right)
        lo = x0 - stub_left
        polys = self._section_polygons(geometry, x0, x1, stub_left, stub_right, grid, geometry_kwargs)
        objs, cons, cfg, ctx = self._scene(grid, polys, wavelengths, layout.L, gradient_config)
        direction = "-" if layout.alpha_idx == 1 else "+"
        step = -1 if direction == "-" else 1
        iy, ny = self._y_window(grid, layout.src_c, layout.src_width, strict=True)
        ix_norm, ix_src = self._norm_and_source(grid, lo + layout.norm_x, lo + layout.src_x, step)
        for kind, name, ix in (("source", "source", ix_src), ("detector", "norm", ix_norm)):
            o, c = self._plane(kind, name, grid, ix, iy, ny, direction, excite_mode, ctx)
            objs.append(o)
            cons.append(c)
        if ports:       # explicit apertures, all at the layout's measure plane
            windows = [(f"mea_p{j}", layout.mea_x, self._y_window(grid, p.center, p.width, strict=True))
                       for j, p in enumerate(ports)]
        else:
            mea_w = self._measure_width(geometry, layout, lo, monitor_size, geometry_kwargs)
            win = self._y_window(grid, layout.mea_c, mea_w, strict=True)
            windows = ([("mea", layout.mea_x, win)] if mea_positions is None
                       else [(f"mea{i}", p, win) for i, p in enumerate(mea_positions)])
        for prefix, pos, (iy, ny) in windows:
            ix_mea = grid.index(0, lo + pos)
            for m in (measure_modes or range(1, layout.n_measure + 1)):
                o, c = self._plane("detector", f"{prefix}_m{m}", grid, ix_mea, iy, ny, direction, m, ctx)
                objs.append(o)
                cons.append(c)
        objects, arrays, params, cfg = self._place(objs, cons, cfg)
        return objects, arrays, params, cfg, grid, layout

    @_timing.timed("fdtdx.solve_section")
    @_on_fdtdx_device
    def solve_section(
        self,
        geometry,
        wavelengths: np.ndarray,
        x0: float,
        x1: float,
        n_modes_in: int = 1,
        n_modes_out: int = 1,
        stub_left: float = 0.0,
        stub_right: float = 0.0,
        monitor_center: Optional[float] = None,
        monitor_size: Optional[float] = None,
        y0: Optional[float] = None,
        y1: Optional[float] = None,
        excite_port=None,
        measure_port=None,
        measure_margin: Optional[float] = None,
        measure_margins: Optional[Sequence[float]] = None,
        measure_diagonal_only: bool = False,
        capture_fields_dir: Optional[str] = None,
        save_dir: Optional[str] = None,
        cache_only: bool = False,
        **geometry_kwargs,
    ) -> np.ndarray:
        """Modal transfer matrix T[n_wl, n_modes_out, n_modes_in] of the section
        [x0, x1] (device frame), as ``FDTDSolver.solve_section``.

        Same signature, so HybridSolver's signature inspection treats both
        solvers alike. Same layout: ``section_fdtd_layout()`` decides which side
        is excited (the one with fewer modes; reciprocity gives the same matrix
        either way), the source/monitor windows and positions. One run per
        excited mode. Entries are conj(a_measured / a_norm), BEEF's phase
        convention (see the module docstring).

        Implemented: x-normal ports with the default layout, monitor_center /
        monitor_size, excite_port / measure_port (PortSpec, axis "x": the source and
        measure windows, see build_section), measure_diagonal_only, the result cache
        (save_dir / cache_only). Not yet: y0/y1, y-normal PortSpecs, measure_margin(s) and
        capture_fields_dir; these raise NotImplementedError.

        Differences from FDTDSolver: a single-mode measured side gets a wider
        detector window (see _measure_width); the source sits at least one cell upstream
        of the normalization plane (FDTDX's mode source is a TFSF plane, so
        it cannot share the plane), and the domain extends SECTION_PAD cells
        past each end (see build_section_grid). All planes snap to the nearest
        grid line.
        """
        unsupported = dict(y0=y0, y1=y1,
                           measure_margin=measure_margin, measure_margins=measure_margins,
                           capture_fields_dir=capture_fields_dir)
        bad = [k for k, v in unsupported.items() if v is not None]
        if bad:
            raise NotImplementedError(f"FDTDXSolver.solve_section: {', '.join(bad)} not supported yet.")
        if measure_diagonal_only and n_modes_in != n_modes_out:
            raise ValueError("measure_diagonal_only needs n_modes_in == n_modes_out")
        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))
        layout = self.section_layout(geometry, x0, x1, n_modes_in, n_modes_out, stub_left,
                                     stub_right, monitor_center, monitor_size, **geometry_kwargs)
        layout = self._port_layout(layout, excite_port, [measure_port] if measure_port is not None else [],
                                   n_modes_in, n_modes_out)

        def compute():
            grid = self.build_section_grid(x0, x1, stub_left, stub_right)
            for x in (x0 - stub_left, x1 + stub_right):
                off = grid.off_grid(0, x)
                if off > 0.05:
                    logger.warning("FDTDXSolver.solve_section: boundary x=%.4f is %.2f cells off the "
                                   "grid; its reference plane is shifted by up to %.4f um.",
                                   x, off, off * grid.d)
            fill = np.nan + 0j if measure_diagonal_only else 0
            T = np.full((len(wavelengths), n_modes_out, n_modes_in), fill, dtype=complex)
            for k in range(1, layout.n_excite + 1):
                measure = [k] if measure_diagonal_only else list(range(1, layout.n_measure + 1))
                objects, arrays, params, cfg, _, _ = self.build_section(
                    geometry, wavelengths, x0, x1, n_modes_in, n_modes_out, stub_left, stub_right,
                    monitor_center, monitor_size, excite_mode=k, measure_modes=measure,
                    excite_port=excite_port, measure_port=measure_port, **geometry_kwargs)
                objects, states = self._run(objects, arrays, params, cfg)
                a_norm = self._overlap(objects, states, "norm")
                prefix = "mea_p0" if measure_port is not None else "mea"
                for m in measure:
                    coeff = np.conj(self._overlap(objects, states, f"{prefix}_m{m}") / a_norm)
                    if layout.reverse:
                        T[:, k - 1, m - 1] = coeff      # excited = out(k), measured = in(m)
                    else:
                        T[:, m - 1, k - 1] = coeff      # excited = in(k), measured = out(m)
            return T

        def config():
            from dataclasses import asdict
            call = dict(x0=x0, x1=x1, wavelengths=wavelengths, n_modes_in=n_modes_in,
                        n_modes_out=n_modes_out, stub_left=stub_left, stub_right=stub_right,
                        monitor_center=monitor_center, monitor_size=monitor_size,
                        geometry_kwargs=geometry_kwargs, resolved_layout=asdict(layout),
                        resolved_measure_width=self._measure_width(
                            geometry, layout, x0 - stub_left, monitor_size, geometry_kwargs),
                        section_pad=self.SECTION_PAD)
            if excite_port is not None:
                call["excite_port"] = asdict(excite_port)
            if measure_port is not None:
                call["measure_port"] = asdict(measure_port)
            if measure_diagonal_only:
                call["measure_diagonal_only"] = True
            return self._section_config("solve_section", call, geometry, wavelengths)

        T = self._cached("solve_section", save_dir, cache_only, compute, config)
        if not measure_diagonal_only:
            from ..mode_identity import warn_on_transfer_duplicate
            warn_on_transfer_duplicate(T, logger, x0, x1)
        return T

    @_timing.timed("fdtdx.solve_section_multi_length")
    @_on_fdtdx_device
    def solve_section_multi_length(
        self,
        geometry,
        wavelengths: np.ndarray,
        mid: float,
        lengths: Sequence[float],
        n_modes: int,
        monitor_center: Optional[float] = None,
        monitor_size: Optional[float] = None,
        measure_diagonal_only: bool = False,
        save_dir: Optional[str] = None,
        cache_only: bool = False,
        **geometry_kwargs,
    ) -> np.ndarray:
        """Modal transfer matrices at several lengths from one FDTDX run per
        excited mode, as ``FDTDSolver.solve_section_multi_length``.

        One domain [mid - max(lengths)/2, mid + max(lengths)/2] with the shared
        ``section_fdtd_layout()`` of that span, and one measure plane per length at
        ``merged_mea_positions()`` (each length's own source-to-measure distance).
        Each length should be a whole number of cells, so its plane is a grid
        line; an off-grid plane moves by up to half a cell (warned), which shifts
        that length's phase by up to beta*d/2. ``section_mode_beta`` snaps its
        lengths to the grid for this reason.

        Returns complex [len(lengths), len(wavelengths), n_modes, n_modes].
        """
        from dataclasses import asdict
        from .fdtd import merged_mea_positions

        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))
        lengths = [float(L) for L in lengths]
        if not lengths:
            raise ValueError("solve_section_multi_length: lengths must be non-empty.")
        if any(L <= 0.0 for L in lengths):
            raise ValueError(f"solve_section_multi_length: lengths must be > 0, got {lengths}.")
        L_dom = max(lengths)
        x0, x1 = mid - L_dom / 2.0, mid + L_dom / 2.0
        layout = self.section_layout(geometry, x0, x1, n_modes, n_modes, 0.0, 0.0,
                                     monitor_center, monitor_size, **geometry_kwargs)
        positions = merged_mea_positions(layout, lengths)

        def compute():
            grid = self.build_section_grid(x0, x1)
            ix_norm = grid.index(0, x0 + layout.norm_x)
            for L, p in zip(lengths, positions):
                off = grid.off_grid(0, x0 + p)
                if off > 0.05:
                    logger.warning("solve_section_multi_length: length %.4f um puts its measure "
                                   "plane %.2f cells off the grid (moved by %.4f um).", L, off,
                                   off * grid.d)
                if abs(grid.index(0, x0 + p) - ix_norm) < 1:
                    raise ValueError(f"solve_section_multi_length: length {L} um puts its measure "
                                     f"plane on the normalization plane; use longer lengths.")
            T = np.full((len(lengths), len(wavelengths), n_modes, n_modes),
                        np.nan + 0j if measure_diagonal_only else 0, dtype=complex)
            for k in range(1, layout.n_excite + 1):
                measure = [k] if measure_diagonal_only else list(range(1, layout.n_measure + 1))
                objects, arrays, params, cfg, _, _ = self.build_section(
                    geometry, wavelengths, x0, x1, n_modes, n_modes, 0.0, 0.0, monitor_center,
                    monitor_size, excite_mode=k, measure_modes=measure, mea_positions=positions,
                    **geometry_kwargs)
                objects, states = self._run(objects, arrays, params, cfg)
                a_norm = self._overlap(objects, states, "norm")
                for i in range(len(lengths)):
                    for m in measure:
                        coeff = np.conj(self._overlap(objects, states, f"mea{i}_m{m}") / a_norm)
                        if layout.reverse:
                            T[i, :, k - 1, m - 1] = coeff
                        else:
                            T[i, :, m - 1, k - 1] = coeff
            return T

        def config():
            call = dict(x0=x0, x1=x1, mid=mid, lengths=lengths, wavelengths=wavelengths,
                        n_modes=n_modes, stub_left=0.0, stub_right=0.0,
                        monitor_center=monitor_center, monitor_size=monitor_size,
                        geometry_kwargs=geometry_kwargs, resolved_layout=asdict(layout),
                        resolved_mea_positions=list(positions), section_pad=self.SECTION_PAD)
            if measure_diagonal_only:
                call["measure_diagonal_only"] = True
            return self._section_config("solve_section_multi_length", call, geometry, wavelengths)

        T = self._cached("solve_section_multi_length", save_dir, cache_only, compute, config)
        if not measure_diagonal_only:
            from ..mode_identity import warn_on_transfer_duplicate
            for i in range(len(lengths)):
                warn_on_transfer_duplicate(T[i], logger, x0, x1)
        return T

    # ------------------------------------------------------------------
    # beta calibration (HybridSolver(calibrate_body_neff=...), cell_neff_fn)
    # ------------------------------------------------------------------
    def _grid_lengths(self, lengths: Sequence[float]) -> List[float]:
        """Lengths rounded to whole cells (at least one), so every measure plane of a
        merged run is a grid line and the fitted phase is linear in the true length."""
        out = [max(1, int(round(L / self.d))) * self.d for L in lengths]
        moved = max(abs(a - b) for a, b in zip(out, lengths))
        if moved > 1e-6 * self.d:
            logger.info("section_mode_beta: lengths snapped to the %.4f um grid (by up to %.4f um): %s",
                        self.d, moved, [round(L, 6) for L in out])
        return out

    def section_mode_beta(self, geometry, wavelengths, x0, x1, n_modes, lengths=None,
                          monitor_center=None, monitor_size=None, save_dir=None,
                          cache_only=False, use_merged_domain=True, seed_anchors=3,
                          **geometry_kwargs) -> np.ndarray:
        """Propagation constants (rad/µm) [n_wl, n_modes] this solver's FDTD
        accumulates through the section's cross-section, as
        ``FDTDSolver.section_mode_beta``; see ``section_mode_beta_details``."""
        return self.section_mode_beta_details(
            geometry, wavelengths, x0, x1, n_modes, lengths=lengths,
            monitor_center=monitor_center, monitor_size=monitor_size, save_dir=save_dir,
            cache_only=cache_only, use_merged_domain=use_merged_domain,
            seed_anchors=seed_anchors, **geometry_kwargs).beta

    @_timing.timed("fdtdx.section_mode_beta")
    def section_mode_beta_details(self, geometry, wavelengths, x0, x1, n_modes, lengths=None,
                                  monitor_center=None, monitor_size=None, save_dir=None,
                                  cache_only=False, use_merged_domain=True, seed_anchors=3,
                                  strict=True, **geometry_kwargs):
        """β calibration of a uniform cross-section, ``FDTDSolver.section_mode_beta_details``
        run on this solver: the same seed (here FDTDX's own tidy3d mode solve via
        ``section_mode_neff``), default lengths, branch selection, fit and guards
        (beef.solvers.fdtd.beta_fit_from_phases). Returns a ``BetaCalibration``.

        FDTDX differences: the lengths (default or given) are snapped to whole
        cells first (``_grid_lengths``), so each measure plane is a grid line; and
        the measured β includes the Yee grid's numerical dispersion, which is the
        point (it runs ahead of the mode solver's β by about (β d)^2/24 relative,
        ~0.2 rad over 2.75 µm at 40 nm cells, see tests/test_fdtdx_solver.py).
        """
        from .fdtd import _BETA_MIN_BRANCH_FRACTION, FDTDSolver

        wavelengths = np.asarray(wavelengths, dtype=float)
        if lengths is None:
            # FDTDSolver's default rule, computed here so it can be put on the grid.
            mid, span = 0.5 * (x0 + x1), float(x1 - x0)
            seed_span = min(2.0, span - 2.0 * self.dpml)
            if seed_span <= 0.0:
                raise ValueError(f"section_mode_beta: section [{x0}, {x1}] is only {span:.3f} µm long.")
            iface = dict(monitor_center=0.0 if monitor_center is None else monitor_center,
                         monitor_size=self.sim_width if monitor_size is None else monitor_size)
            seed = self.section_mode_neff(geometry, wavelengths, mid - seed_span / 2,
                                          mid + seed_span / 2, n_modes, save_dir=save_dir,
                                          cache_only=cache_only, **iface, **geometry_kwargs)
            beta_max = float(np.max(np.abs(2 * np.pi * seed / wavelengths[:, None])))
            max_safe = 2.0 * np.pi / (_BETA_MIN_BRANCH_FRACTION * beta_max)
            spacing = min((span - 2.0 * self.dpml) / 3.0, max_safe / 2.0)
            spacing = max(1, int(math.floor(spacing / self.d + 1e-9))) * self.d
            lengths = [spacing, 2 * spacing, 3 * spacing]
        else:
            lengths = self._grid_lengths(lengths)
        return FDTDSolver.section_mode_beta_details(
            self, geometry, wavelengths, x0, x1, n_modes, lengths=lengths,
            monitor_center=monitor_center, monitor_size=monitor_size, save_dir=save_dir,
            cache_only=cache_only, use_merged_domain=use_merged_domain,
            seed_anchors=seed_anchors, strict=strict, **geometry_kwargs)

    # ------------------------------------------------------------------
    # Reflection (single-port devices)
    # ------------------------------------------------------------------
    @_timing.timed("fdtdx.solve_reflection")
    @_on_fdtdx_device
    def solve_reflection(self, geometry: DeviceGeometry, wavelengths: np.ndarray, port: str = "top",
                         input_mode: int = 1, edge_clearance: float = 0.0,
                         extend_input_waveguide: bool = False, save_dir: Optional[str] = None,
                         cache_only: bool = False, show_progress: bool = False, **kwargs) -> SMatrix:
        """Broadband reflection spectrum of a single-port device, as
        ``FDTDSolver.solve_reflection``: one run, forward and backward overlaps of
        the excited mode on one plane monitor_margin inside the left PML.

        Same domain rule: the PML sits `edge_clearance` (plain cladding) outside
        geometry.total_length's bounding box; extend_input_waveguide=True draws
        ``geometry.polygons(stub_length=edge_clearance + ...)`` so the input
        waveguide runs into the PML instead of ending in a facet. FDTDX's mode
        source is a TFSF plane (one cell upstream of the monitor), so the monitor
        sees the incident wave plus the reflection and nothing launched backward.

        Returns an SMatrix with one entry, port "in", in_mode = out_mode =
        input_mode: r with |r|^2 the power reflected into that mode, in BEEF's
        phase convention (conjugated FDTDX ratio). The reference plane is the
        monitor; moving the reflector by +dx changes arg(r) by +2*beta*dx.
        """
        from .fdtd import check_reflection_layout

        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))
        input_ys = list(getattr(geometry, "input_ys", [0.0]))
        idx = len(input_ys) - 1 if port == "top" else 0
        y_src = input_ys[idx]
        npml = max(1, int(round(self.dpml / self.d)))
        stub = (edge_clearance + self.dpml) if extend_input_waveguide else 0.0    # as FDTDSolver
        L_in = geometry.total_length + 2 * edge_clearance
        src_x = -L_in / 2 + self.source_margin
        mon_x = -L_in / 2 + self.monitor_margin
        src_w = self.sim_width
        aperture_at = getattr(geometry, "source_aperture_at", None)
        if aperture_at is not None:
            ap = aperture_at(src_x, **kwargs)
            if ap is not None:
                src_w = min(ap, self.sim_width - 2.0 * abs(y_src))

        def compute():
            nx = self._n_cells(L_in, parity=0)
            ny = self._n_cells(self.sim_width, parity=0)
            nz, z_lo = self._z_axis(npml)
            grid = FDTDXGrid(d=self.d, npml=npml, n_inner=(nx, ny, nz),
                             lo=(-(nx / 2 + npml) * self.d, -(ny / 2 + npml) * self.d, z_lo))
            polys_all = geometry.polygons(stub_length=stub)
            check_reflection_layout(polys_all.get(_WG_LAYER, []), src_x, mon_x, y_src,
                                    extend_input_waveguide=extend_input_waveguide,
                                    domain_x_edge=-L_in / 2 - self.dpml)
            spec = self._layer_spec(wavelengths)
            polys = ([list(map(tuple, p)) for p in polys_all.get(_WG_LAYER, [])] if spec is None
                     else self._layer_polygons(spec, polys_all))
            objs, cons, cfg, ctx = self._scene(grid, polys, wavelengths, L_in)
            iy, n_y = self._y_window(grid, y_src, src_w)
            ix_mon, ix_src = self._norm_and_source(grid, mon_x, src_x, +1)
            for kind, name, ix, direction in (("source", "source", ix_src, "+"),
                                              ("detector", "fwd", ix_mon, "+"),
                                              ("detector", "bwd", ix_mon, "-")):
                o, c = self._plane(kind, name, grid, ix, iy, n_y, direction, input_mode, ctx)
                objs.append(o)
                cons.append(c)
            objects, arrays, params, cfg = self._place(objs, cons, cfg)
            _, sigma_f = self._spectrum(wavelengths)
            # the reflection has to come back: two transits
            min_t = self._resolved_run_time(2 * L_in, sigma_f) / self.run_time_factor
            objects, states = self._run(objects, arrays, params, cfg, min_time=min_t,
                                        show_progress=show_progress)
            r = np.conj(self._overlap(objects, states, "bwd") / self._overlap(objects, states, "fwd"))
            smat = SMatrix(wavelengths=wavelengths)
            smat.set(r, port="in", in_mode=input_mode, out_mode=input_mode)
            return smat

        def config():
            from ..cache import build_whole_device_config
            call = dict(port=port, input_mode=input_mode, edge_clearance=edge_clearance,
                        extend_input_waveguide=extend_input_waveguide, wavelengths=wavelengths,
                        kwargs=kwargs, resolved_source_width=src_w,
                        **self._cache_extras(wavelengths))
            return build_whole_device_config(self, "solve_reflection", call, geometry,
                                             geometry.polygons(stub_length=stub))

        return self._cached("solve_reflection", save_dir, cache_only, compute, config)

    # ------------------------------------------------------------------
    # Interface modes (HybridSolver's mode-correspondence checks)
    # ------------------------------------------------------------------
    def _plane_eps(self, geometry, x0, x1, wavelengths, monitor_center, monitor_size,
                   geometry_kwargs, at: Optional[float] = None):
        """Permittivity of the section's mid cross-section on the FDTDX grid,
        restricted to the mode plane's y window (default: full non-PML width on
        y = 0, FDTDSolver.section_mode_neff's convention). A dispersive solver
        takes the band's fitted index at `at` (default: the band mean).

        Returns (eps[ny, nz], y_edges, z_edges) with device-frame edges in µm.
        """
        grid = self.build_section_grid(x0, x1)
        mc = 0.0 if monitor_center is None else float(monitor_center)
        mw = self.sim_width if monitor_size is None else float(monitor_size)
        iy, ny = self._y_window(grid, mc, mw, strict=True)
        nz, iz = grid.n_inner[2], grid.npml
        y_edges = grid.edges(1)[iy:iy + ny + 1]
        z_edges = grid.edges(2)[iz:iz + nz + 1]
        yc, zc = 0.5 * (y_edges[1:] + y_edges[:-1]), 0.5 * (z_edges[1:] + z_edges[:-1])
        x = 0.5 * (x0 + x1)
        spec = self._layer_spec(wavelengths)
        if spec is not None:
            gds = geometry.section_gds(x0, x1, self.sim_width, **geometry_kwargs)
            eps = self._raster_layers(spec, self._layer_polygons(spec, gds, x0), x, yc,
                                      iz + np.arange(nz), grid, self._eps(wavelengths)[1])
            return eps, y_edges, z_edges
        # The plane only needs the cross-section at x itself, so ask the geometry
        # for [x0, x1] with no stubs: padding (as the FDTD runs use) can reach
        # into a taper, which geometries such as MMI refuse to cut.
        polys = geometry.section_gds(x0, x1, self.sim_width, **geometry_kwargs).get(_WG_LAYER, [])
        polys = [[(px + x0, py) for px, py in poly] for poly in polys]
        band = np.atleast_1d(np.asarray(wavelengths, float))
        eps_core, eps_clad = self._eps_at(float(np.mean(band)) if at is None else at, band)
        return self._raster_plain(polys, x, y_edges, z_edges, eps_core, eps_clad), y_edges, z_edges

    def _plane_modes(self, eps, y_edges, z_edges, wavelength, n_modes):
        """First n_modes forward modes of a cross-section from FDTDX's tidy3d
        wrapper, ordered as FDTDX's sources/detectors order them (Re(neff),
        or polarization first when filter_pol is set). Fields are in BEEF's
        frame (x = propagation): returns list of (neff, {"Ex": ..., ...})."""
        self._fdtdx()                          # a full tensor: the tensorial mode solver
        from fdtdx.core.physics.modes import sort_modes, tidy3d_mode_computation_wrapper

        # tidy3d's frame: transverse (x, y) = BEEF (y, z), propagation z = BEEF x
        if np.ndim(eps) == 3 and np.shape(eps)[0] == 9:      # full tensor (BEEF #30), row-major
            eps_t = np.asarray(eps)[[4, 5, 3, 7, 8, 6, 1, 2, 0]]
        else:
            eps_t = np.asarray(eps)[[1, 2, 0]] if np.ndim(eps) == 3 else np.asarray(eps)[None]
        modes = tidy3d_mode_computation_wrapper(
            frequency=C0 / (wavelength * UM), permittivity_cross_section=eps_t,
            coords=[np.asarray(y_edges, float), np.asarray(z_edges, float)], direction="+",
            num_modes=n_modes + 4)
        modes = sort_modes(modes, self.filter_pol, (0, 1))[:n_modes]
        if len(modes) < n_modes:
            raise ValueError(f"mode solver returned {len(modes)} modes, {n_modes} requested")
        # tidy3d propagates along its z with transverse (x, y) = BEEF (y, z).
        out = []
        for m in modes:
            f = {"Ex": m.Ez, "Ey": m.Ex, "Ez": m.Ey, "Hx": m.Hz, "Hy": m.Hx, "Hz": m.Hy}
            out.append((complex(np.asarray(m.neff)), {k: np.asarray(v) for k, v in f.items()}))
        return out

    @_timing.timed("fdtdx.section_mode_neff")
    def section_mode_neff(self, geometry, wavelengths, x0, x1, n_modes, monitor_center=None,
                          monitor_size=None, pad=None, save_dir=None, cache_only=False,
                          **geometry_kwargs) -> np.ndarray:
        """Effective indices [n_wl, n_modes] (real) at the section's mid
        cross-section, from FDTDX's mode solver on the FDTD grid, as
        ``FDTDSolver.section_mode_neff``.

        The material index is frozen at the band centre, as in a run
        (FDTDSolver with dispersive=False does the same); a dispersive solver
        uses the band's Lorentzian fit at each wavelength. `pad` is accepted for
        signature compatibility and ignored: the FDTDX mode solve has no PML
        (PEC walls at the plane edges). save_dir/cache_only: see beef.cache.
        """
        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))

        def compute():
            disp = self._is_dispersive(wavelengths)
            out = []
            eps, ye, ze = self._plane_eps(geometry, x0, x1, wavelengths, monitor_center,
                                          monitor_size, geometry_kwargs)
            for wl in wavelengths:
                if disp:
                    eps, ye, ze = self._plane_eps(geometry, x0, x1, wavelengths, monitor_center,
                                                  monitor_size, geometry_kwargs, at=wl)
                out.append([n.real for n, _ in self._plane_modes(eps, ye, ze, wl, n_modes)])
            return np.array(out)

        call = dict(x0=x0, x1=x1, wavelengths=wavelengths, n_modes=n_modes,
                    monitor_center=monitor_center, monitor_size=monitor_size,
                    geometry_kwargs=geometry_kwargs)
        return self._cached("section_mode_neff", save_dir, cache_only, compute,
                            lambda: self._section_config("section_mode_neff", call, geometry,
                                                         wavelengths))

    # ------------------------------------------------------------------
    # Result cache (beef.cache)
    # ------------------------------------------------------------------
    def _cache_extras(self, wavelengths) -> Dict:
        """Resolved inputs a cache key must carry beyond the solver attributes and
        the call arguments: the fdtdx version, the source spectrum, the resolved
        materials (as FDTDSolver) and, for a layered stack, its layer table."""
        from importlib import metadata
        from ..materials.stack import resolved_material_config
        wavelengths = np.atleast_1d(np.asarray(wavelengths, float))
        f0, sigma = self._spectrum(wavelengths)
        out = dict(fdtdx_version=metadata.version("fdtdx"), resolved_source_f0_hz=f0,
                   resolved_source_sigma_hz=sigma,
                   resolved_dispersive=self._is_dispersive(wavelengths))
        try:
            out.update(resolved_material_config(self.material_stack, wavelengths,
                                                self._is_dispersive(wavelengths)))
        except (AttributeError, TypeError):      # a custom stack without the MaterialStack API
            out["resolved_eps"] = list(self._eps(wavelengths))
        spec = self._layer_spec(wavelengths)
        if spec is not None:
            # a DiagEps entry (anisotropic, BEEF #29) is recorded as its list, an angled-wall slice
            # key's "sw" tag as itself (it raised before); other keys unchanged
            out["layer_spec"] = {k: [[[float(c) for c in v] if isinstance(v, tuple) else
                                      v if isinstance(v, str) else
                                      float(v) if np.isfinite(v) else str(v) for v in
                                      (e if not isinstance(e[0], tuple) else (*e[0], *e[1:]))]
                                     for e in spec[k]] for k in ("background", "extrusions")}
        return out

    def _section_config(self, method: str, call: Dict, geometry, wavelengths) -> Dict:
        from ..cache import build_run_config
        return build_run_config(self, method, {**call, **self._cache_extras(wavelengths)}, geometry)

    @staticmethod
    def _cached(method: str, save_dir, cache_only: bool, compute, config_fn):
        """FDTDSolver's cache protocol: look up `config_fn()` under save_dir, else
        raise CacheMissError when cache_only, else run `compute()` and save it."""
        from ..cache import CacheMissError, load_result, lookup, save_run
        config = None
        if save_dir:
            config = config_fn()
            hit = lookup(save_dir, config)
            if hit is not None:
                logger.info("FDTDXSolver.%s: cache hit at %s", method, hit)
                return load_result(hit)
        if cache_only:
            raise CacheMissError(
                f"FDTDXSolver.{method}(): cache_only=True but no cached run found for this "
                f"config (save_dir={save_dir!r}). Run once with cache_only=False to populate it.")
        result = compute()
        if save_dir:
            folder = save_run(save_dir, config, result)
            logger.info("FDTDXSolver.%s: cache saved at %s", method, folder)
        return result

    def section_mode_fields(self, geometry, wavelength, x0, x1, n_modes, y_grid, z_grid,
                            monitor_center=None, monitor_size=None, pad=None,
                            **geometry_kwargs) -> Dict[str, np.ndarray]:
        """neff and transverse fields of the first n_modes modes at the
        section's mid cross-section, sampled at the caller's device-frame
        (y_grid, z_grid) points, as ``FDTDSolver.section_mode_fields``.

        Returns {"neff": [n_modes], "Ex".."Hz": [n_modes, len(y_grid), len(z_grid)]}.
        Fields are linearly interpolated from the FDTDX cell centres and are 0
        outside the mode plane. Normalization is tidy3d's; the consumers
        (beef.mode_identity.field_overlap_matrix) only use the field shape.
        `pad` is accepted and ignored (see section_mode_neff).
        """
        from scipy.interpolate import RegularGridInterpolator

        wl = float(wavelength)
        eps, ye, ze = self._plane_eps(geometry, x0, x1, [wl], monitor_center, monitor_size,
                                      geometry_kwargs)
        yc, zc = 0.5 * (ye[1:] + ye[:-1]), 0.5 * (ze[1:] + ze[:-1])
        Y, Z = np.meshgrid(np.asarray(y_grid, float), np.asarray(z_grid, float), indexing="ij")
        pts = np.stack([Y.ravel(), Z.ravel()], axis=-1)
        names = ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz")
        out = {k: np.zeros((n_modes, *Y.shape), complex) for k in names}
        neff = np.zeros(n_modes)
        for i, (n, f) in enumerate(self._plane_modes(eps, ye, ze, wl, n_modes)):
            neff[i] = n.real
            for k in names:
                vals = f[k]
                interp = [RegularGridInterpolator((yc, zc), part, bounds_error=False, fill_value=0.0)
                          for part in (vals.real, vals.imag)]
                out[k][i] = (interp[0](pts) + 1j * interp[1](pts)).reshape(Y.shape)
        return dict(neff=neff, **out)
