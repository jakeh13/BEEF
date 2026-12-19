# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Ansys Lumerical FDTD as a BEEF section solver (`LumericalFDTDSolver`).

An alternative to the MEEP `FDTDSolver` and the JAX `FDTDXSolver` with the same
`solve_section()` contract, so `HybridSolver` can mix all three and they can be
cross-checked section by section. Runs through Lumerical's Python API (`lumapi`)
with a license from a FlexNet server (`license="1055@server"`), on CPU or on
Lumerical's GPU solver (`backend="gpu"`, via the resource manager).

Status: phase 1. Implemented: `solve_section` (x-normal ports, the shared
`section_fdtd_layout` layout, `PortSpec` excite / measure apertures), the result
cache, plain and layered (`fdtdx_layers`) material stacks, frozen at the band
mean or dispersive (sampled over the band, fitted by Lumerical), uniform mesh at
`res` (directly comparable with MEEP / FDTDX) or Lumerical's auto mesh,
conformal-mesh or staircase material edges, and the mode methods
(`section_mode_neff`, `section_mode_fields` via the FDTD mode source;
`section_mode_beta` via the phase-vs-length fit), the merged multi-length domain,
`solve_reflection`, the full-device `solve`, and y-normal ports. Native 2-D FDTD and MODE
varFDTD share the same modal analysis and reference planes.

Conventions (validated against MEEP / FDTDX on a straight waveguide before use;
see `CONJUGATE`): entries are a_measured / a_norm of Lumerical's mode-expansion
monitors (`expansion for ...`, forward amplitude `a` or backward `b` by launch
direction), at BEEF's normalization plane (`monitor_margin` from the launch
edge) and measure plane (the opposite boundary), ordered as the caller's
wavelengths.
"""
from __future__ import annotations

import contextlib
import importlib.util
import itertools
import math
import os
import re
import sys
import tempfile
import threading
import time
from dataclasses import asdict, dataclass
from typing import Any, Dict, List, NamedTuple, Optional, Sequence, Tuple, Union

import numpy as np

from ..materials.stack import DiagEps, FullEps, MaterialStack, SOI_160, layered_stack_key  # noqa: F401 (DiagEps re-exported)
from .._log import get_logger
from ..geometry.sidewall import (Extrusion, as_extrusion, check_lean_symmetry, slice_outlines,
                                 stack_has_leaning_walls, stack_has_slanted_walls, stack_wall_profile)
from .. import timing as _timing
from .fdtdx_solver import FDTDXSolver     # shared port layout / cache helpers (fdtdx itself is not imported)
from ._lumerical_sources import LumericalSourceRuns   # solve_source: Gaussian / dipole / TFSF runs

logger = get_logger(__name__)

# concurrent calls (beef.solvers.lumerical_jobs.run_concurrent): lumapi start-up, the per-user
# resource settings and kept-project folders are shared between sessions
_SESSION_LOCK = threading.Lock()
_OPEN_SESSIONS: Dict[str, Dict[str, Any]] = {}
_KEEP_LOCK = threading.Lock()
_KEEP_IN_USE: Dict[str, int] = {}
_KEEP_COUNTER = itertools.count(1)

UM = 1e-6
C0 = 299792458.0
_WG_LAYER = (2, 0)
# Standard install locations (newest release first); anything else: LUMERICAL_DIR or lumerical_dir=
_DEFAULT_GLOBS = (
    r"C:\Program Files\Ansys Inc\v*\Lumerical",
    r"C:\Program Files\Lumerical\v*",
    "/usr/ansys_inc/v*/Lumerical",
    "/opt/ansys_inc/v*/Lumerical",
    "/opt/lumerical/v*",
    "/Applications/Lumerical v*.app/Contents",
)


def _default_dirs() -> List[str]:
    import glob
    out: List[str] = []
    for pat in _DEFAULT_GLOBS:
        out += sorted(glob.glob(pat), reverse=True)
    return out


def find_lumerical_dir(lumerical_dir: Optional[str] = None) -> str:
    """The Lumerical install folder (holding api/python/lumapi.py): `lumerical_dir`, else
    $LUMERICAL_DIR, else the usual install locations."""
    for d in (lumerical_dir, os.environ.get("LUMERICAL_DIR"), *_default_dirs()):
        if d and os.path.exists(os.path.join(d, "api", "python", "lumapi.py")):
            return d
    raise ImportError("lumapi not found: pass lumerical_dir=... or set LUMERICAL_DIR to the "
                      "Lumerical install (the folder holding api/python/lumapi.py)")


def load_lumapi(lumerical_dir: Optional[str] = None):
    """Import Lumerical's `lumapi` module from its install (it is not pip-installable)."""
    d = find_lumerical_dir(lumerical_dir)
    if os.name == "nt" and hasattr(os, "add_dll_directory"):
        with contextlib.suppress(OSError):
            os.add_dll_directory(os.path.join(d, "bin"))
    spec = importlib.util.spec_from_file_location("lumapi", os.path.join(d, "api", "python", "lumapi.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    # importable as `lumapi` too: meow's Lumerical mode backend does `from lumapi import ...`
    sys.modules.setdefault("lumapi", mod)
    return mod


def lumerical_env(license: Optional[str] = None, lumerical_dir: Optional[str] = None):
    """Process environment for a lumapi session, then the loaded `lumapi` module. `license`
    ("port@host") is set only when neither license variable is set already."""
    if license:
        os.environ.setdefault("ANSYSLMD_LICENSE_FILE", license)
        os.environ.setdefault("LM_LICENSE_FILE", license)
    if sys.platform.startswith("linux") and not os.environ.get("DISPLAY"):
        # headless compute nodes; never on Windows, where offscreen stops lumapi's
        # messaging ("appOpen error: Failed to start messaging, check licenses")
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    return load_lumapi(lumerical_dir)


# Windows: the MS-MPI build. Linux: the plain engine first; the MPI builds need their own MPI
# libraries on the library path (PACE: fdtd-engine-ompi-lcl lacks libmpi.so.40, -impi-lcl
# libmpi.so.12), while fdtd-engine runs as is on CPU (-t) and GPU (-gpu).
_ENGINES = ("fdtd-engine-msmpi.exe", "fdtd-engine.exe", "fdtd-engine", "fdtd-engine-ompi-lcl",
            "fdtd-engine-mpich2nem")


def find_engine(lumerical_dir: Optional[str] = None, *, varfdtd: bool = False) -> str:
    """The FDTD or varFDTD engine executable of the install."""
    b = os.path.join(find_lumerical_dir(lumerical_dir), "bin")
    names = tuple(n.replace("fdtd-", "varfdtd-", 1) for n in _ENGINES) if varfdtd else _ENGINES
    for e in names:
        if os.path.exists(os.path.join(b, e)):
            return os.path.join(b, e)
    raise FileNotFoundError(f"no Lumerical engine ({', '.join(names)}) in {b}")


@dataclass(frozen=True)
class LumericalMeshOverride:
    """Device-frame bounding box and maximum steps in µm, ordered x, y, z."""

    lower: tuple[float, float, float]
    upper: tuple[float, float, float]
    steps: tuple[Optional[float], Optional[float], Optional[float]]

    def __post_init__(self):
        if len(self.lower) != 3 or len(self.upper) != 3 or len(self.steps) != 3:
            raise ValueError("mesh override requires three bounds coordinates and three steps")
        if any(not math.isfinite(a) or not math.isfinite(b) or a >= b for a, b in zip(self.lower, self.upper)):
            raise ValueError("mesh override bounds must be finite and increasing on each axis")
        if all(s is None for s in self.steps) or any(s is not None and (not math.isfinite(s) or s <= 0)
                                                    for s in self.steps):
            raise ValueError("mesh override requires a positive finite step on at least one axis")


class LumericalFDTDSolver(LumericalSourceRuns):
    """Lumerical FDTD section solver. Same role, units and section layout as ``FDTDSolver``.

    Args:
        res: cells per um. With ``mesh="uniform"`` (default) the whole region uses cubic
            cells of 1/res um, so a run is directly comparable with MEEP / FDTDX at the
            same res; ``mesh="auto"`` uses Lumerical's non-uniform auto mesh at
            ``mesh_accuracy``.
        sim_width, sim_height: y / z span of the region inside the PML (um).
        dpml: PML thickness (um), converted to PML layers at `res`.
        source_margin, monitor_margin: as ``FDTDSolver`` (source / normalization plane
            offsets from the launch edge; measure plane at the opposite boundary).
        num_input_modes, num_output_modes, output_monitor_centers, output_monitor_widths:
            full-device ``solve()`` ports, as ``FDTDSolver`` (output monitor y-centres and
            widths; widths default to the gap to the nearest other port, clamped to the
            domain).
        three_d: False uses the CPU FDTD solver in the x-y plane with a z-invariant stack.
        varfdtd_reference: device-frame (x, y) slab reference in µm for MODE's 2.5-D solver
            (requires ``three_d=False`` and uses fundamental-mode ports).
        mesh_overrides: local maximum-step boxes in device coordinates (requires ``mesh="auto"``).
        pml_profile: Lumerical's "pml profile" ("standard", "stabilized", "steep angle"); None
            keeps Lumerical's default (steep angle in 2025 R1: identical results). "stabilized"
            needs more layers than `dpml` gives at usual res: with 15 layers a straight strip
            read |T| 1.01 and n_eff +0.0024; raise `pml_layers` with it.
        pml_layers: PML layer count, overriding the one derived from `dpml` (max(4, dpml * res)).
        y_boundary, z_boundary: "pml" (default), "metal" (PEC), "periodic" or "bloch" on both
            faces of that axis. Not with a symmetry plane on the same axis; z only in 3-D.
        bloch_k: {axis: Bloch wavevector (rad/um)} for "bloch" boundaries (default 0).
        mesh_min_step: Lumerical's "min mesh step" (um) for the auto mesh (None: its default).
        mesh_grading: auto-mesh "grading factor" in (1, sqrt(2)] (Lumerical clamps larger values;
            None: its default, sqrt(2)). False turns grading off ("allow grading in x/y/z").
            The effect is small next to mesh_accuracy / mesh_min_step (2025 R1, PACE probe).
        mesh_refinement: Lumerical's "mesh refinement" by name (one of MESH_REFINEMENTS),
            overriding `conformal` ("conformal variant 0" / "staircase").
        lumerical_materials: {BEEF material kind: Lumerical database material}, e.g.
            ``{"si": "Si (Silicon) - Palik"}``, to draw the plain stack's core / cladding with
            Lumerical's own (fitted) materials instead of BEEF's Sellmeier models. Requires
            ``dispersive=True`` (the cladding is then drawn as a block) and a plain stack.
        material_fit: fit controls of every fitted material (sampled BEEF materials and
            `lumerical_materials`): {"tolerance": float, "max_coefficients": int,
            "improve_stability": bool}; omitted keys keep Lumerical's defaults.
        material_stack: plain stack (core / cladding) or a layered one (``fdtdx_layers``).
            Indices are frozen at the band mean (as MEEP / FDTDX non-dispersive runs) unless
            `dispersive`.
        dispersive: True samples every material's permittivity over the band (padded 10% each
            side) at `dispersion_samples` wavelengths and gives Lumerical "Sampled 3D data"
            materials, which it fits with its multi-coefficient model; the cladding is then
            drawn as a block of its own material. False (default): one index per material.
        conformal: Lumerical's conformal mesh refinement at material edges (its subpixel
            treatment); False draws staircase edges.
        backend: "cpu" or "gpu", set on the resource manager's first job (Lumerical 2025 R1
            dropped "express mode"). The user's previous device type is restored afterwards.
        threads: CPU threads for the engine (None: Lumerical's default). With `mpi_processes`, the
            threads of each MPI process.
        mpi_processes: run the CPU engine as this many MPI processes (``run_mode="engine"``),
            through `mpi_launcher` and the install's MPI build of the engine (`mpi_engine`). For
            large CPU runs across cores or nodes; None (default): one threaded process.
        mpi_launcher: the launcher command, "-n <mpi_processes>" appended (default "mpirun").
            It must belong to the MPI the engine build links (and put that MPI's libraries on
            the library path), e.g. on PACE with mpi_engine="ompi":
            ``f"env LD_LIBRARY_PATH={ompi}/lib {ompi}/bin/mpirun --bind-to none"`` for the
            openmpi/4.1.5 module's prefix `ompi`. A conda env's MPICH mpirun does not work.
        mpi_engine: "ompi" (default; fdtd-engine-ompi-lcl, needs an OpenMPI 4 runtime on the
            library path) or "impi" (fdtd-engine-impi-lcl, Intel MPI).
        port_z_window: None (default: every x- / y-normal port plane, mode source and native port
            spans the region's full z, `sim_height` centred on z = 0) or (z_min, z_max) in µm
            (device frame, 3-D only): those planes span only that z range. For stacks whose
            region holds a second high-index layer, e.g. a grating coupler's Si handle under the
            BOX, whose substrate modes would otherwise be mode 1 of a full-height port.
        mode_polarization: None (default: ports use mode numbers, mode 1 = the highest-index
            mode), "te" or "tm": every port uses Lumerical's "fundamental TE mode" / "fundamental
            TM mode" selection instead (single-mode ports only). Needed when the wanted
            polarization is not the highest-index mode, e.g. x-cut LiNbO3 propagating along y
            (TE sees n_e < n_o, so mode 1 is TM-like). Not in the cache key at its default.
        y_symmetry, z_symmetry: None (default), "symmetric" or "anti-symmetric": a symmetry
            boundary on the region's y (z) minimum at y = 0 (z = 0), so Lumerical simulates half
            the domain. Only for geometries, stacks, sources and every mode involved that are
            mirror-symmetric about that plane; which of the two keeps a given mode follows
            Lumerical's convention (for an x-propagating TE0 with Ey dominant, the y plane is
            "anti-symmetric"). Not with y-bounded (y-normal port) sections.
        run_mode: "api" (``fdtd.run()``), "engine" (save the .fsp, run the FDTD engine as a
            subprocess, load the results back) or "auto" (default: "api" for GPU runs on
            Windows, "engine" everywhere else: API-started runs return without running for
            CPU on Windows and for CPU and GPU on headless Linux).
        license: optional FlexNet license server, "port@host". Usually leave None: Lumerical
            then uses the machine's own license setup (ANSYSLMD_LICENSE_FILE /
            LM_LICENSE_FILE, or the Ansys client's ansyslmd.ini). When given, it is set for
            this process only if those variables are unset; it is never written to the cache.
        lumerical_dir: Lumerical install (folder with api/python/lumapi.py).
        keep_fsp: folder to keep each run's .fsp project in (None: a temp dir, deleted). Later
            calls overwrite same-named projects unless `keep_fsp_subdirs`; a call that finds the
            folder in use by a concurrent call (``lumerical_jobs.run_concurrent``) gets its own
            subfolder.
        keep_fsp_subdirs: True gives every call its own new subfolder of `keep_fsp`
            (``run-<date>-<time>-<pid>-<n>``), so nothing is overwritten.
        export_data: monitor data written next to each kept project (requires `keep_fsp`), any
            of "ports" (E and H at every mode-expansion plane's DFT monitor), "fields" (an added
            z-normal field-profile monitor through z = 0 over the whole region) and "index" (an
            added index monitor on the same plane). Added monitors do not change the fields;
            none of this enters the cache key.
        export_format: "npz" (default) or "mat" (MATLAB, via scipy) for `export_data`.
    """

    # beef.timing: stages run by this solver (including the FDTDX/FDTD calibration code it
    # borrows) are labelled "lumerical.*".
    _timing_prefix = "lumerical"

    PML_PROFILES = ("standard", "stabilized", "steep angle")
    EXPORTS = ("ports", "fields", "index")
    # monitors added for export_data "fields" / "index"
    EXPORT_MONITORS = {"fields": "beef_export_fields", "index": "beef_export_index"}
    EXPORT_SPAN = 1e-3            # m; monitors larger than the region are clipped to it
    BOUNDARIES = {"pml": "PML", "metal": "Metal", "periodic": "Periodic", "bloch": "Bloch"}
    # Lumerical FDTD "mesh refinement" choices (2025 R1)
    MESH_REFINEMENTS = ("staircase", "conformal variant 0", "conformal variant 1", "conformal variant 2",
                        "dielectric volume average", "volume average", "Yu-Mittra method 1",
                        "Yu-Mittra method 2", "precise volume average")
    SECTION_PAD = 0.5            # um of uniform end cross-section beyond each section boundary
    # mode source this many cells upstream of the normalization / reflection plane: one cell left
    # the backward (reverse-excited) normalization 1.8% low in |T| (LAB_PC, 2025 R1, res 25)
    SOURCE_GAP_CELLS = 3
    # Lumerical's mode-expansion ratio a_mea / a_norm vs BEEF's exp(+i beta L). Validated
    # 2026-12-03 (2025 R1, GPU and CPU engine): a straight 0.5 x 0.16 um strip gives a phase
    # growing as +beta L (n_eff 2.211 / 2.154 / 2.098 at 1.50 / 1.55 / 1.60 um, |T| > 0.998),
    # so the ratio already follows BEEF's convention (unlike FDTDX's, which is conjugated).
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
        dispersion_samples: int = 11,
        mesh: str = "uniform",
        mesh_accuracy: int = 2,
        conformal: bool = True,
        backend: str = "cpu",
        threads: Optional[int] = None,
        mpi_processes: Optional[int] = None,
        mpi_launcher: str = "mpirun",
        mpi_engine: str = "ompi",
        run_mode: str = "auto",
        mode_polarization: Optional[str] = None,
        port_z_window: Optional[Tuple[float, float]] = None,
        y_symmetry: Optional[str] = None,
        z_symmetry: Optional[str] = None,
        half_domain_aperture: bool = False,
        run_time: Optional[float] = None,
        run_time_factor: float = 3.0,
        group_index_guess: float = 4.5,
        auto_shutoff: float = 1e-5,
        license: Optional[str] = None,
        lumerical_dir: Optional[str] = None,
        hide: bool = True,
        keep_fsp: Optional[str] = None,
        keep_fsp_subdirs: bool = False,
        export_data: Sequence[str] = (),
        export_format: str = "npz",
        mesh_overrides: Sequence[LumericalMeshOverride] = (),
        varfdtd_reference: Optional[Tuple[float, float]] = None,
        pml_profile: Optional[str] = None,
        pml_layers: Optional[int] = None,
        y_boundary: str = "pml",
        z_boundary: str = "pml",
        bloch_k: Optional[Dict[str, float]] = None,
        mesh_min_step: Optional[float] = None,
        mesh_grading: Union[None, bool, float] = None,
        mesh_refinement: Optional[str] = None,
        lumerical_materials: Optional[Dict[str, str]] = None,
        material_fit: Optional[Dict[str, Any]] = None,
    ):
        if mesh not in ("uniform", "auto"):
            raise ValueError(f"mesh must be 'uniform' or 'auto', got {mesh!r}")
        if backend not in ("cpu", "gpu"):
            raise ValueError(f"backend must be 'cpu' or 'gpu', got {backend!r}")
        for name, v in (("y_symmetry", y_symmetry), ("z_symmetry", z_symmetry)):
            if v not in (None, "symmetric", "anti-symmetric"):
                raise ValueError(f"{name} must be None, 'symmetric' or 'anti-symmetric', got {v!r}")
        if run_mode not in ("auto", "api", "engine"):
            raise ValueError(f"run_mode must be 'auto', 'api' or 'engine', got {run_mode!r}")
        if source_margin <= 0:
            raise ValueError("source_margin must be > 0 (the mode source cannot sit on the PML).")
        if varfdtd_reference is not None:
            if three_d or len(varfdtd_reference) != 2 or not all(math.isfinite(x) for x in varfdtd_reference):
                raise ValueError("varfdtd_reference requires three_d=False and a finite device-frame (x, y)")
            if not conformal:
                raise ValueError("varFDTD uses MODE's mesh refinement; conformal=False is unsupported")
            varfdtd_reference = tuple(map(float, varfdtd_reference))
        if not three_d:
            if backend != "cpu" or z_symmetry is not None or stack_has_slanted_walls(material_stack):
                raise ValueError("Lumerical planar propagation requires CPU, vertical walls and no z symmetry")
            if varfdtd_reference is None and getattr(material_stack, "fdtdx_layers", None) is not None:
                raise ValueError("2-D FDTD requires a z-invariant stack; use varFDTD for a vertical stack")
        if pml_profile is not None and pml_profile not in self.PML_PROFILES:
            raise ValueError(f"pml_profile must be one of {self.PML_PROFILES}, got {pml_profile!r}")
        if pml_layers is not None and int(pml_layers) < 1:
            raise ValueError("pml_layers must be >= 1")
        check_lean_symmetry(material_stack, y=y_symmetry is not None, z=z_symmetry is not None,
                            where="LumericalFDTDSolver")
        for axis, bc, sym in (("y", y_boundary, y_symmetry), ("z", z_boundary, z_symmetry)):
            if bc not in self.BOUNDARIES:
                raise ValueError(f"{axis}_boundary must be one of {tuple(self.BOUNDARIES)}, got {bc!r}")
            if bc != "pml" and sym is not None:
                raise ValueError(f"{axis}_boundary={bc!r} cannot be combined with {axis}_symmetry")
        if z_boundary != "pml" and not three_d:
            raise ValueError("z_boundary needs a 3-D run")
        bloch_k = dict(bloch_k or {})
        for axis in bloch_k:
            if axis not in ("y", "z") or {"y": y_boundary, "z": z_boundary}[axis] != "bloch":
                raise ValueError(f"bloch_k[{axis!r}] needs {axis}_boundary='bloch'")
        self.pml_profile = pml_profile
        self.pml_layers = None if pml_layers is None else int(pml_layers)
        self.y_boundary, self.z_boundary, self.bloch_k = y_boundary, z_boundary, bloch_k
        self.mesh_overrides = tuple(mesh_overrides)
        if self.mesh_overrides and mesh != "auto":
            raise ValueError("local Lumerical mesh overrides require mesh='auto'")
        if not three_d and any(obj.steps[2] is not None for obj in self.mesh_overrides):
            raise ValueError("Lumerical planar mesh overrides only accept x and y steps")
        if (mesh_min_step is not None or mesh_grading is not None) and mesh != "auto":
            raise ValueError("mesh_min_step / mesh_grading set the auto mesh: they require mesh='auto'")
        if mesh_min_step is not None and not (math.isfinite(mesh_min_step) and mesh_min_step > 0):
            raise ValueError("mesh_min_step must be a positive length in um")
        if mesh_grading is not None and mesh_grading is not False and not (
                isinstance(mesh_grading, (int, float)) and not isinstance(mesh_grading, bool)
                and 1 < mesh_grading <= math.sqrt(2) + 1e-12):
            raise ValueError("mesh_grading must be None, False or a grading factor in (1, sqrt(2)] "
                             "(Lumerical clamps larger factors to sqrt(2))")
        if mesh_refinement is not None:
            if mesh_refinement not in self.MESH_REFINEMENTS:
                raise ValueError(f"mesh_refinement must be one of {self.MESH_REFINEMENTS}, got {mesh_refinement!r}")
            if varfdtd_reference is not None:
                raise ValueError("varFDTD uses MODE's mesh refinement; mesh_refinement is unsupported")
        self.mesh_min_step = None if mesh_min_step is None else float(mesh_min_step)
        self.mesh_grading = mesh_grading if mesh_grading in (None, False) else float(mesh_grading)
        self.mesh_refinement = mesh_refinement
        bad_fit = set(material_fit or {}) - {"tolerance", "max_coefficients", "improve_stability"}
        if bad_fit:
            raise ValueError(f"material_fit keys are tolerance, max_coefficients, improve_stability; got {sorted(bad_fit)}")
        self.material_fit = dict(material_fit) if material_fit else None
        self.lumerical_materials = dict(lumerical_materials) if lumerical_materials else None
        if self.lumerical_materials:
            if not dispersive:
                raise ValueError("lumerical_materials requires dispersive=True (Lumerical fits them over the band)")
            if getattr(material_stack, "fdtdx_layers", None) is not None:
                raise ValueError("lumerical_materials supports plain (core / cladding) stacks only")
            kinds = {getattr(material_stack, "core_kind", None), getattr(material_stack, "clad_kind", None)}
            unknown = set(self.lumerical_materials) - kinds
            if unknown:
                raise ValueError(f"lumerical_materials kinds {sorted(unknown)} are not in the stack ({sorted(map(str, kinds))})")
        self.res = float(res)
        self.d = 1.0 / self.res
        self.sim_width, self.sim_height, self.dpml = float(sim_width), float(sim_height), float(dpml)
        self.source_margin, self.monitor_margin = float(source_margin), float(monitor_margin)
        self.num_input_modes, self.num_output_modes = int(num_input_modes), int(num_output_modes)
        self.output_monitor_centers = list(output_monitor_centers) if output_monitor_centers is not None else []
        self.output_monitor_widths = list(output_monitor_widths) if output_monitor_widths is not None else None
        self.three_d = bool(three_d)
        self.varfdtd_reference = varfdtd_reference
        self._solver_name = "varFDTD" if varfdtd_reference is not None else "FDTD"
        pol = None if mode_polarization is None else str(mode_polarization).lower()
        if pol not in (None, "te", "tm"):
            raise ValueError(f"mode_polarization must be None, 'te' or 'tm', got {mode_polarization!r}")
        if pol is not None and varfdtd_reference is not None:
            raise ValueError("mode_polarization is not supported with varFDTD (fundamental-mode ports)")
        self.mode_polarization = pol
        if port_z_window is not None:
            if not three_d:
                raise ValueError("port_z_window needs a 3-D run")
            zw = tuple(float(v) for v in port_z_window)
            if len(zw) != 2 or not all(math.isfinite(v) for v in zw) or zw[0] >= zw[1]:
                raise ValueError(f"port_z_window must be (z_min, z_max) with z_min < z_max, got {port_z_window!r}")
            if zw[0] < -0.5 * float(sim_height) - 1e-9 or zw[1] > 0.5 * float(sim_height) + 1e-9:
                raise ValueError(f"port_z_window {zw} um lies outside the region's z = +-{0.5 * float(sim_height):g} um")
            port_z_window = zw
        self.port_z_window = port_z_window
        self.material_stack = material_stack
        self.dispersive = bool(dispersive)
        if int(dispersion_samples) < 2:
            raise ValueError("dispersion_samples must be >= 2")
        self.dispersion_samples = int(dispersion_samples)
        self.mesh, self.mesh_accuracy, self.conformal = mesh, int(mesh_accuracy), bool(conformal)
        self.backend, self.threads = backend, threads
        if mpi_processes is not None:
            if int(mpi_processes) < 1:
                raise ValueError("mpi_processes must be >= 1")
            if backend != "cpu" or varfdtd_reference is not None:
                raise ValueError("mpi_processes runs the CPU FDTD engine (backend='cpu', no varFDTD)")
            if mpi_engine not in ("ompi", "impi"):
                raise ValueError(f"mpi_engine must be 'ompi' or 'impi', got {mpi_engine!r}")
        self.mpi_processes = None if mpi_processes is None else int(mpi_processes)
        self.mpi_launcher, self.mpi_engine = str(mpi_launcher), mpi_engine
        if run_mode == "auto":
            # Windows CPU and Linux (headless, CPU or GPU): a run started through the API
            # returns without running; the engine as a subprocess works (LAB_PC; PACE A100).
            # Windows GPU runs fine through the API.
            run_mode = "api" if (os.name == "nt" and backend == "gpu") else "engine"
        self.run_mode = run_mode
        if self.mpi_processes and run_mode != "engine":
            raise ValueError("mpi_processes needs run_mode='engine' (the engine runs as a subprocess)")
        self.y_symmetry, self.z_symmetry = y_symmetry, z_symmetry
        self.half_domain_aperture = bool(half_domain_aperture)
        self.run_time, self.run_time_factor = run_time, float(run_time_factor)
        self.group_index_guess, self.auto_shutoff = float(group_index_guess), float(auto_shutoff)
        self.license, self.lumerical_dir, self.hide, self.keep_fsp = license, lumerical_dir, hide, keep_fsp
        # output retention (BEEF #35): per-user, never part of the cache key
        export_data = (export_data,) if isinstance(export_data, str) else tuple(export_data or ())
        bad = set(export_data) - set(self.EXPORTS)
        if bad:
            raise ValueError(f"export_data entries must be in {self.EXPORTS}, got {sorted(bad)}")
        if export_data and not keep_fsp:
            raise ValueError("export_data writes next to the kept projects: set keep_fsp to a folder")
        if export_format not in ("npz", "mat"):
            raise ValueError(f"export_format must be 'npz' or 'mat', got {export_format!r}")
        self.keep_fsp_subdirs, self.export_data, self.export_format = bool(keep_fsp_subdirs), export_data, export_format
        self.waveguide_length = max(self.source_margin, self.monitor_margin) + 0.25

    # ------------------------------------------------------------------
    # Session
    # ------------------------------------------------------------------
    @contextlib.contextmanager
    def _session(self):
        """An FDTD session (one license seat) for the duration of a call."""
        # One lock for loading lumapi and starting a session; resource settings persist per
        # user, so with concurrent sessions (lumerical_jobs.run_concurrent) the first one to
        # open records the user's settings and the last one to close restores them.
        with _SESSION_LOCK:
            lumapi = lumerical_env(self.license, self.lumerical_dir)
            fdtd = (lumapi.MODE if self.varfdtd_reference is not None else lumapi.FDTD)(hide=self.hide)
            state = _OPEN_SESSIONS.setdefault(self._solver_name, {"n": 0, "prev": {}})
            if state["n"] == 0:
                state["prev"] = {}
                for prop in ("device type", "threads"):        # resource settings persist per user
                    with contextlib.suppress(Exception):
                        state["prev"][prop] = fdtd.getresource(self._solver_name, 1, prop)
            state["n"] += 1
        try:
            yield fdtd
        finally:
            with _SESSION_LOCK:
                state["n"] -= 1
                if state["n"] == 0:
                    for prop, val in state["prev"].items():
                        with contextlib.suppress(Exception):
                            fdtd.setresource(self._solver_name, 1, prop, val)
            with contextlib.suppress(Exception):
                fdtd.close()

    # ------------------------------------------------------------------
    # Layout and geometry (shared with FDTDSolver / FDTDXSolver)
    # ------------------------------------------------------------------
    def section_layout(self, geometry, x0, x1, n_modes_in=1, n_modes_out=1, stub_left=0.0,
                       stub_right=0.0, monitor_center=None, monitor_size=None, **geometry_kwargs):
        from .fdtd import section_fdtd_layout
        return section_fdtd_layout(
            geometry, x0, x1, stub_left, stub_right, n_modes_in, n_modes_out, self.sim_width,
            self.source_margin, self.monitor_margin, self.half_domain_aperture, geometry_kwargs,
            monitor_center=monitor_center, monitor_size=monitor_size)

    # PortSpec handling and the result-cache protocol are FDTDXSolver's, unchanged
    _port_layout = FDTDXSolver._port_layout
    _check_port = staticmethod(FDTDXSolver._check_port)
    _cached = staticmethod(FDTDXSolver._cached)
    _measure_width = FDTDXSolver._measure_width

    def _eps(self, wavelengths) -> Tuple[float, float]:
        wl0 = float(np.mean(wavelengths))
        return (self.material_stack.core_index(wl0) ** 2, self.material_stack.clad_index(wl0) ** 2)

    def _layers_at(self, wl0: float):
        fn = getattr(self.material_stack, "fdtdx_layers", None)
        if fn is not None:
            spec = fn(float(wl0))
            return ([tuple(b) for b in spec.get("background", [])],
                    [as_extrusion(e) for e in spec.get("extrusions", [])])
        ms = self.material_stack
        h = ms.wg_height
        if hasattr(ms, "is_isotropic") and not ms.is_isotropic():
            core_eps = ms.core_eps(float(wl0))           # DiagEps (BEEF #29) or FullEps (BEEF #30)
        else:
            core_eps = ms.core_index(float(wl0)) ** 2
        return [], [Extrusion(_WG_LAYER, -h / 2, h / 2, core_eps, *stack_wall_profile(ms))]

    def _layers(self, wavelengths) -> Tuple[List[Tuple[float, float, Any]], List[Tuple[Tuple[int, int], float, float, Any]]]:
        """(background [(z0, z1, eps)], extrusions [(layer, z0, z1, eps)]) in the device frame:
        a layered stack's fdtdx_layers, else the plain core (2, 0) centred on z = 0. `eps` is
        a float (band mean), or with `dispersive` a tuple of eps at `_sample_wavelengths`."""
        background, extrusions = self._layers_at(float(np.mean(wavelengths)))
        if not self.dispersive:
            return background, extrusions
        if (any(isinstance(e.eps, (DiagEps, FullEps)) for e in extrusions)
                or any(isinstance(b[2], (DiagEps, FullEps)) for b in background)):
            raise NotImplementedError("LumericalFDTDSolver: dispersive anisotropic media are not supported "
                                      "(pass dispersive=False; BEEF #29)")
        samples = [self._layers_at(w) for w in self._sample_wavelengths(wavelengths)]
        bg = [(z0, z1, tuple(float(np.real(sm[0][j][2])) for sm in samples))
              for j, (z0, z1, _) in enumerate(background)]
        ex = [e._replace(eps=tuple(float(np.real(sm[1][j][3])) for sm in samples))
              for j, e in enumerate(extrusions)]
        return bg, ex

    def _sample_wavelengths(self, wavelengths) -> np.ndarray:
        wl = np.asarray(wavelengths, float)
        lo, hi = float(wl.min()), float(wl.max())
        pad = 0.1 * max(hi - lo, 0.02 * float(np.mean(wl)))
        return np.linspace(lo - pad, hi + pad, self.dispersion_samples)

    def _clad_eps(self, wavelengths):
        if not self.dispersive:
            return self._eps(wavelengths)[1]
        return tuple(float(self.material_stack.clad_index(w)) ** 2 for w in self._sample_wavelengths(wavelengths))

    def _section_polygons(self, geometry, x0, x1, stub_left, stub_right, geometry_kwargs):
        """{layer: [polygon (device frame, um)]}, extended through the pad and the PML."""
        ext = self.SECTION_PAD + self.dpml + 0.5
        gds = geometry.section_gds(x0, x1, self.sim_width, stub_left=stub_left + ext,
                                   stub_right=stub_right + ext, **geometry_kwargs)
        shift = x0 - stub_left - ext
        return {layer: [[(x + shift, y) for x, y in p] for p in polys]
                for layer, polys in gds.items() if layer != (1, 0)}

    # minimum source bandwidth, as a fraction of the centre frequency: the pulse must be as short
    # as _resolved_run_time assumes (a narrow requested band, e.g. 1.530-1.565 um, made Lumerical
    # build a pulse several times longer, and a short section's run ended before it had passed
    # the measure plane: half the flux missing; LAB_PC / PACE 2x2 MMI hybrid sections)
    MIN_SOURCE_BANDWIDTH = 0.1

    def _source_band(self, f, wl) -> None:
        """Global source band: the requested wavelengths, widened to MIN_SOURCE_BANDWIDTH of the
        centre frequency (monitors still sample exactly the requested wavelengths)."""
        fr = C0 / (np.asarray(wl, float) * UM)
        fc = 0.5 * (fr.max() + fr.min())
        half = 0.5 * max(float(np.ptp(fr)), self.MIN_SOURCE_BANDWIDTH * fc)
        f.setglobalsource("wavelength start", C0 / (fc + half))
        f.setglobalsource("wavelength stop", C0 / (fc - half))

    def _resolved_run_time(self, length: float, wavelengths) -> float:
        if self.run_time is not None:
            return float(self.run_time)
        f = C0 / (np.asarray(wavelengths, float) * UM)
        span = max(float(np.ptp(f)), 0.1 * float(np.mean(f)))
        pulse = 12.0 / (2 * math.pi * 2.0 * span)
        transit = (length + 2 * self.waveguide_length) * UM * self.group_index_guess / C0
        return self.run_time_factor * (pulse + transit)

    # ------------------------------------------------------------------
    # Scene
    # ------------------------------------------------------------------
    def _set(self, f, name: str, **props):
        """setnamed(name, prop, value) for every prop (underscores -> spaces)."""
        for k, v in props.items():
            f.setnamed(name, k.replace("_", " "), v)

    @staticmethod
    def _mkey(e):
        if isinstance(e, FullEps):
            return ("full",) + tuple(round(float(v), 12) for v in e)
        if isinstance(e, DiagEps):
            return ("diag",) + tuple(round(float(v), 12) for v in e)
        return tuple(round(float(v), 12) for v in e) if isinstance(e, tuple) else round(float(e), 12)

    @staticmethod
    def _set_modes(f, name: str, modes) -> None:
        """Mode list of a mode-expansion monitor. 2025 R1's mode *source* has only the
        singular "selected mode number"; the monitor's property is tried plural first."""
        modes = np.asarray(modes, float)
        try:
            f.setnamed(name, "selected mode numbers", modes)
        except Exception:
            if modes.size != 1:
                raise
            f.setnamed(name, "selected mode number", float(modes[0]))

    def _materials(self, f, eps_values: Sequence[Any], wavelengths=None) -> Dict[Any, str]:
        """One material per distinct permittivity: {key: material name}. A float eps gives an
        (n,k) material; a tuple (eps at `_sample_wavelengths`) a "Sampled 3D data" material."""
        names: Dict[Any, str] = {}
        self._grid_attributes: Dict[str, str] = {}    # material -> its matrix transform (BEEF #30)
        builtin = self._builtin_materials(wavelengths)
        for e in eps_values:
            key = self._mkey(e)
            if key in names:
                continue
            if key in builtin:                 # Lumerical database material, fitted over the band
                name = builtin[key]
                if self.material_fit:          # database entries are write protected: fit a copy
                    name = f.copymaterial(name)
                    self._set_fit(f, name)
                names[key] = name
                continue
            name = f"beef_n{len(names)}"
            # deleteall() clears the objects but not the session's material database: a second
            # scene in the same session (another excited mode, an adjoint run) would otherwise
            # collide ("The material name, beef_n0, already exists.")
            with contextlib.suppress(Exception):
                if f.materialexists(name):
                    f.deletematerial(name)
            if isinstance(key, tuple) and key[:1] == ("full",):
                # full tensor (BEEF #30): the principal indices as a diagonal material, rotated
                # into the device frame by a "matrix transform" grid attribute. Lumerical (2025 R1,
                # U set through lumapi) realizes eps = U^T eps_p U: measured with plane waves
                # through a bulk block and a permutation U (PACE job 16989234), so U = V^T for
                # eps = V eps_p V^T
                w, v = np.linalg.eigh(FullEps(*key[1:]).matrix())
                u = v.T
                m = f.addmaterial("(n,k) Material")
                f.setmaterial(m, "name", name)
                f.setmaterial(name, "Anisotropy", 1)          # 1 = diagonal
                f.setmaterial(name, "Refractive Index", np.sqrt(w))
                attr = f"{name}_U"
                big = 1.0                                      # m: covers any section
                f.addgridattribute("matrix transform", name=attr)
                f.setnamed(attr, "U", u)
                # a uniform U has no extent (2025 R1: "x span" is inactive); set it where a
                # version exposes one, so the attribute covers any section
                for k, v in (("x", 0.0), ("y", 0.0), ("z", 0.0), ("x span", big), ("y span", big),
                             ("z span", big)):
                    with contextlib.suppress(Exception):
                        f.setnamed(attr, k, v)
                self._grid_attributes[name] = attr
            elif isinstance(key, tuple) and key[:1] == ("diag",):
                # diagonal anisotropy along the simulation axes (= BEEF's device frame)
                m = f.addmaterial("(n,k) Material")
                f.setmaterial(m, "name", name)
                f.setmaterial(name, "Anisotropy", 1)          # 1 = diagonal
                f.setmaterial(name, "Refractive Index", np.sqrt(np.asarray(key[1:], float)))
            elif isinstance(key, tuple):
                m = f.addmaterial("Sampled 3D data")
                f.setmaterial(m, "name", name)
                freq = C0 / (self._sample_wavelengths(wavelengths) * UM)
                f.setmaterial(name, "sampled 3d data", np.column_stack([freq, np.asarray(key, complex)]))
                self._set_fit(f, name)
            else:
                m = f.addmaterial("(n,k) Material")
                f.setmaterial(m, "name", name)
                f.setmaterial(name, "Refractive Index", math.sqrt(key))
            names[key] = name
        return names

    def _builtin_materials(self, wavelengths) -> Dict[Any, str]:
        """{material key: Lumerical database name} of the stack's core / cladding kinds mapped
        by `lumerical_materials` (keys as _materials sees them, i.e. the sampled eps tuples)."""
        if not self.lumerical_materials or wavelengths is None:
            return {}
        ms, out = self.material_stack, {}
        background, extrusions = self._layers(wavelengths)
        for kind, eps in ((getattr(ms, "core_kind", None), [e[3] for e in extrusions]),
                          (getattr(ms, "clad_kind", None), [self._clad_eps(wavelengths)])):
            if kind in self.lumerical_materials:
                for e in eps:
                    out[self._mkey(e)] = self.lumerical_materials[kind]
        return out

    def _set_fit(self, f, name: str) -> None:
        for k, v in (self.material_fit or {}).items():
            f.setmaterial(name, k.replace("_", " "), bool(v) if k == "improve_stability" else float(v))

    def _grid_key(self) -> Dict[str, Any]:
        """Scene rules that change results without changing any setting, for cache keys."""
        return {"pad_cells": int(round(self._whole(self.SECTION_PAD) / self.d)), "whole_spans": True,
                "source_gap_cells": self.SOURCE_GAP_CELLS, "power_normalized": True}

    def _whole(self, span: float) -> float:
        """`span` rounded up to whole cells: with "maximum mesh step" Lumerical shrinks the cell
        to fit a span that is not a whole number of cells, which would break dx = 1/res."""
        return math.ceil(span / self.d - 1e-9) * self.d

    def _scene(self, f, geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs,
               polys=None, pad: Optional[float] = None, y_bounds=None) -> float:
        """Materials, geometry, FDTD region, mesh and resources of the section in an open
        session; returns lo (the device-frame x of the layout's origin)."""
        background, extrusions = self._layers(wl)
        eps_core, eps_clad = self._eps(wl)
        clad = self._clad_eps(wl)
        mats = self._materials(f, [b[2] for b in background] + [e[3] for e in extrusions]
                               + ([clad] if self.dispersive else []), wl)
        lo, hi = x0 - stub_left, x1 + stub_right
        # pad by whole cells, so planes at whole-cell offsets from lo sit ON mesh lines (a plane
        # half-way between two lines snaps either way: LAB_PC saw one merged plane 0.2 rad off)
        pad = self._whole(self.SECTION_PAD) if pad is None else pad
        x_min = lo - pad
        x_max = x_min + self._whole(hi + pad - x_min)
        big = 10 * max(self.sim_width, self.sim_height) + (hi - lo)
        if self.dispersive:          # first in the tree: everything drawn later wins over it
            f.addrect(name="clad", x=0.5 * (lo + hi) * UM, x_span=big * UM, y=0, y_span=big * UM,
                      z=0, z_span=big * UM, material=mats[self._mkey(clad)])
        for k, (z0, z1, e) in enumerate(background):
            z0c, z1c = max(z0, -big), min(z1, big)
            f.addrect(name=f"bg{k}", x=0.5 * (lo + hi) * UM, x_span=big * UM, y=0, y_span=big * UM,
                      z=0.5 * (z0c + z1c) * UM, z_span=(z1c - z0c) * UM, material=mats[self._mkey(e)])
            self._tag_grid_attribute(f, f"bg{k}", mats[self._mkey(e)])
        if polys is None:
            polys = self._section_polygons(geometry, x0, x1, stub_left, stub_right, geometry_kwargs)
        self._draw_extrusions(f, extrusions, polys, mats)
        if y_bounds is None:
            y_c, y_span = 0.0, self._whole(self.sim_width)
        else:                         # y-bounded section (y-normal ports): [y0, y1], whole cells
            y_span = self._whole(y_bounds[1] - y_bounds[0])
            y_c = y_bounds[0] + 0.5 * y_span
        bounds = dict(x_min=x_min * UM, x_max=x_max * UM, y=y_c * UM, y_span=y_span * UM,
                      background_index=math.sqrt(eps_clad),
                      simulation_time=self._resolved_run_time(hi - lo, wl), auto_shutoff_min=self.auto_shutoff)
        if self.varfdtd_reference is not None:
            ref_x, ref_y = self.varfdtd_reference
            if not (x_min < ref_x < x_max and y_c - y_span / 2 < ref_y < y_c + y_span / 2):
                raise ValueError("varFDTD slab reference must lie inside the simulation region")
            f.addvarfdtd(z=0, z_span=self._whole(self.sim_height) * UM, **bounds)
            self._set(f, self._solver_name, x0=(ref_x - (x_min + x_max) / 2) * UM, y0=(ref_y - y_c) * UM)
        elif self.three_d:
            f.addfdtd(dimension="3D", z=0, z_span=self._whole(self.sim_height) * UM, **bounds)
        else:
            f.addfdtd(dimension="2D", z=0, **bounds)
        name = self._solver_name
        for axis, sym in (("y", self.y_symmetry), ("z", self.z_symmetry)):
            if sym is not None:
                if axis == "y" and y_bounds is not None:
                    raise ValueError("y_symmetry needs a domain centred on y = 0 (not a y-bounded section)")
                f.setnamed(name, f"{axis} min bc", "Symmetric" if sym == "symmetric" else "Anti-Symmetric")
        for axis, bc in (("y", self.y_boundary), ("z", self.z_boundary)):
            if bc == "pml":
                continue
            if axis == "y" and y_bounds is not None and bc in ("periodic", "bloch"):
                raise ValueError("periodic / Bloch y boundaries need the full-width domain (not a y-bounded section)")
            for side in ("min", "max"):
                f.setnamed(name, f"{axis} {side} bc", self.BOUNDARIES[bc])
            if bc == "bloch":
                f.setnamed(name, "set based on source angle", False)
                f.setnamed(name, "bloch units", "SI")
                f.setnamed(name, f"k{axis}", float(self.bloch_k.get(axis, 0.0)) / UM)
        pml_layers = self.pml_layers or max(4, int(round(self.dpml * self.res)))
        self._set(f, name, pml_layers=pml_layers)
        if self.pml_profile is not None:
            # 2025 R1 takes the profile as its index (1 standard, 2 stabilized, 3 steep angle)
            self._set(f, name, pml_profile=float(self.PML_PROFILES.index(self.pml_profile) + 1))
        if self.varfdtd_reference is None:
            self._set(f, name, mesh_refinement=self.mesh_refinement or (
                "conformal variant 0" if self.conformal else "staircase"))
        if self.mesh == "uniform":
            self._set(f, name, mesh_type="uniform", define_x_mesh_by="maximum mesh step",
                      define_y_mesh_by="maximum mesh step", dx=self.d * UM, dy=self.d * UM)
            if self.three_d:
                self._set(f, name, define_z_mesh_by="maximum mesh step", dz=self.d * UM)
        else:
            self._set(f, name, mesh_accuracy=self.mesh_accuracy)
            if self.mesh_min_step is not None:
                self._set(f, name, min_mesh_step=self.mesh_min_step * UM)
            if self.mesh_grading is not None:
                axes = "xyz" if self.three_d else "xy"
                for a in axes:
                    f.setnamed(name, f"allow grading in {a}", self.mesh_grading is not False)
                if self.mesh_grading is not False:
                    self._set(f, name, grading_factor=self.mesh_grading)
        self._add_mesh_overrides(f)
        if self.varfdtd_reference is None:
            f.setresource(name, 1, "device type", "GPU" if self.backend == "gpu" else "CPU")
        if self.backend == "cpu" and self.threads:
            f.setresource(name, 1, "threads", int(self.threads))
        return lo

    def _add_mesh_overrides(self, f) -> None:
        for i, box in enumerate(self.mesh_overrides):
            name = f"beef_mesh{i}"
            positions = {}
            for a, lo, hi in zip("xyz", box.lower, box.upper):
                positions[a] = (hi + lo) * UM / 2
                positions[f"{a}_span"] = (hi - lo) * UM
            f.addmesh(name=name, **positions)
            for a, step in zip("xyz", box.steps):
                f.setnamed(name, f"override {a} mesh", step is not None)
                if step is not None:
                    f.setnamed(name, f"d{a}", step * UM)

    def _draw_extrusions(self, f, extrusions, polys, mats) -> None:
        """addpoly every extrusion's polygons. An angled wall (sidewall_angle != 90) is drawn
        as one z slice per cell. Join touching outlines of the same layer before offsetting
        them to the slice's mid-height. The conformal mesh then treats each slice's edge."""
        n = 0
        for ext in extrusions:
            layer, z0, z1, e = ext[:4]
            ext = as_extrusion(ext)
            # a leaning wall (BEEF #28): each slice also translated by the lean
            pieces = ([(z0, z1, polys.get(layer, []))] if ext.vertical else
                      slice_outlines(polys.get(layer, []), z0, z1, ext.profile, self.d, join_first=True))
            for za, zb, pl in pieces:
                for p in pl:
                    f.addpoly(name=f"wg{n}", x=0, y=0, vertices=np.asarray(p, float) * UM,
                              z=0.5 * (za + zb) * UM, z_span=(zb - za) * UM, material=mats[self._mkey(e)])
                    self._tag_grid_attribute(f, f"wg{n}", mats[self._mkey(e)])
                    n += 1

    def _tag_grid_attribute(self, f, obj: str, material: str) -> None:
        """A structure in a full-tensor material (BEEF #30) names its matrix transform."""
        attr = getattr(self, "_grid_attributes", {}).get(material)
        if attr is not None:
            f.setnamed(obj, "grid attribute name", attr)

    def _build(self, f, geometry, wavelengths, x0, x1, stub_left, stub_right, layout, ports,
               excite_mode: int, n_measure: int, geometry_kwargs,
               mea_positions: Optional[Sequence[float]] = None,
               monitor_size: Optional[float] = None) -> Dict[str, Any]:
        """Draw one excitation's scene in an open session; returns the monitor names.
        `mea_positions` (section-local x): one measure plane per entry ("mea0", "mea1", ...)
        instead of the single one at layout.mea_x (solve_section_multi_length)."""
        wl = np.asarray(wavelengths, float)
        lo = self._scene(f, geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs)
        direction = "Backward" if layout.alpha_idx == 1 else "Forward"
        step = -1 if layout.alpha_idx == 1 else 1
        x_src = lo + layout.src_x
        x_norm = lo + layout.norm_x
        gap = self.SOURCE_GAP_CELLS * self.d
        if (x_norm - x_src) * step < gap:   # source upstream of the norm plane, out of its near field
            x_src = x_norm - step * gap
        self._add_mode_source(f, "x", direction, x_src, layout.src_c, layout.src_width,
                              center_wavelength=float(np.mean(wl)) * UM,
                              wavelength_span=max(float(np.ptp(wl)), 0.02 * float(np.mean(wl))) * UM)
        # a script-added mode source overrides the global band (0.4-0.7 um) unless told not to
        self._set(f, "source", override_global_source_settings=False)
        self._source_band(f, wl)
        self._select_source_mode(f, excite_mode)
        self._monitor_band(f, wl)
        planes = [("norm", x_norm, layout.src_c, layout.src_width, [int(excite_mode)])]
        modes = list(range(1, n_measure + 1))
        # a single-mode measured side gets the launch window rule, not the bare waveguide width:
        # the port mode is solved inside the window with metal walls, and a 0.5 um window on a
        # 0.5 um strip squeezed it (reverse |T| 1.045, flux 4% low; LAB_PC, 2025 R1)
        mea_w = self._measure_width(geometry, layout, lo, monitor_size, geometry_kwargs)
        if mea_positions is not None:
            for i, px in enumerate(mea_positions):
                planes.append((f"mea{i}", lo + px, layout.mea_c, mea_w, modes))
        else:
            windows = ([(f"mea_p{j}", p.center, p.width) for j, p in enumerate(ports)] if ports
                       else [("mea", layout.mea_c, mea_w)])
            for name, c, w in windows:
                planes.append((name, lo + layout.mea_x, c, w, modes))
        for name, x, c, w, modes in planes:
            self._port_plane(f, name, "x", x, c, w, modes)
        return {"planes": [p[0] for p in planes], "direction": direction}

    def _amplitudes(self, f, name: str, direction: str, wavelengths,
                    scale_cache: Optional[Dict[Any, np.ndarray]] = None) -> np.ndarray:
        """[n_wl, n_modes] mode-expansion amplitudes of the wave travelling in `direction`,
        reordered to the caller's wavelengths.

        Power-normalized: Lumerical's `a` / `b` are field coefficients relative to the SOURCE
        mode's normalization, so |a|^2 is the mode's power fraction only when the plane's mode is
        the source mode (straight guides, single-mode ports). The result's `N` is the mode's power
        for unit amplitude (T_forward = |a|^2 N / sourcepower, LAB_PC 2025 R1), so each
        coefficient is rescaled by sqrt(N / sourcepower), which keeps arg(a) and holds for
        |a| -> 0 (the result's `P` is the net monitor power, not the source power). On a 2x2 MMI
        taper section (0.45 um source mode, 2.8 um body modes) the raw a was x0.466 low.

        `scale_cache`: a dict reused across runs of the same scene (topology optimization). The
        first run's factor per plane is kept and reused, so a finite-difference gradient check
        sees no run-to-run change of the normalization; planes outside the design region have
        design-independent modes."""
        r = f.getresult(name, f"expansion for {name}")
        amp = np.asarray(r["a" if direction == "Forward" else "b"])
        lam = np.asarray(r["lambda"], float).ravel() / UM
        amp = amp.reshape(len(lam), -1) if amp.ndim != 2 or amp.shape[0] != len(lam) else amp
        key = (name, direction)
        if scale_cache is not None and key in scale_cache:
            scale = scale_cache[key]
        else:
            scale = self._power_scale(f, r, amp, direction)
            if scale_cache is not None:
                scale_cache[key] = scale
        amp = amp * scale
        order = [int(np.argmin(np.abs(lam - w))) for w in np.asarray(wavelengths, float)]
        if np.max(np.abs(lam[order] - np.asarray(wavelengths, float))) > 1e-6:
            raise ValueError("Lumerical monitor wavelengths do not match the requested ones "
                             "(use evenly spaced wavelengths)")
        return amp[order]

    @staticmethod
    def _power_scale(f, r, amp: np.ndarray, direction: str) -> np.ndarray:
        """sqrt(N / P_source) per [wavelength, mode] of an expansion result (see `_amplitudes`).
        The result's own `P` is the NET power through the monitor (T_total x source power), not
        the source power: sqrt(N / P) inflated every coefficient by 1 / sqrt(T_total) (LAB_PC,
        TO scene with a lossy design). Falls back to sqrt(T / |a|^2), and 1 where neither is
        available."""
        if "N" in r:
            N = np.abs(np.asarray(r["N"], complex)).reshape(amp.shape)
            lam = np.asarray(r["lambda"], float).ravel()
            try:
                Ps = np.abs(np.asarray(f.sourcepower(C0 / lam), float)).ravel()
            except Exception:                                       # noqa: BLE001
                Ps = None
            if Ps is not None and Ps.size in (1, amp.shape[0]) and np.all(Ps > 0):
                return np.sqrt(N / Ps.reshape(-1, 1))
        scale = np.ones(amp.shape)
        t_key = "T_forward" if direction == "Forward" else "T_backward"
        if t_key in r:
            T = np.abs(np.asarray(r[t_key], float)).reshape(amp.shape)
            a2 = np.abs(amp) ** 2
            nz = a2 > 0
            scale[nz] = np.sqrt(T[nz] / a2[nz])
        return scale

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------
    @_timing.timed("lumerical.solve_section")
    def solve_section(self, geometry, wavelengths, x0, x1, n_modes_in=1, n_modes_out=1,
                      stub_left=0.0, stub_right=0.0, monitor_center=None, monitor_size=None,
                      excite_port=None, measure_port=None, save_dir: Optional[str] = None,
                      cache_only: bool = False, measure_diagonal_only: bool = False,
                      y0: Optional[float] = None, y1: Optional[float] = None,
                      **geometry_kwargs) -> np.ndarray:
        """Modal transfer matrix T[n_wl, n_modes_out, n_modes_in] of the section [x0, x1], as
        ``FDTDSolver.solve_section`` (same layout, same excitation side, one run per excited mode).
        `measure_diagonal_only` is accepted for signature compatibility; every entry is measured.
        `y0`, `y1`: the domain's y-bounds, required (and only used) with a y-normal PortSpec
        (``axis="y"``, e.g. a ring coupler's ports); see ``_solve_section_ports``.
        """
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        if wl.size > 2 and np.ptp(np.diff(wl)) > 1e-9 * np.mean(wl):
            raise ValueError("LumericalFDTDSolver: wavelengths must be evenly spaced")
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
            with self._fsp_dir() as d, self._session() as f:   # session closes first (Windows)
                for k in range(1, layout.n_excite + 1):
                    f.switchtolayout()
                    f.deleteall()
                    names = self._build(f, geometry, wl, x0, x1, stub_left, stub_right, layout, ports,
                                        k, layout.n_measure, geometry_kwargs, monitor_size=monitor_size)
                    fsp = self._project_path(d, f"section_exc{k}")
                    f.save(fsp)
                    self._run(f, fsp)
                    a_norm = self._amplitudes(f, "norm", names["direction"], wl)[:, 0]
                    a_mea = self._amplitudes(f, names["planes"][1], names["direction"], wl)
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
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, wavelengths=wl, n_modes_in=n_modes_in, n_modes_out=n_modes_out,
                        stub_left=stub_left, stub_right=stub_right, monitor_center=monitor_center,
                        monitor_size=monitor_size, geometry_kwargs=geometry_kwargs,
                        resolved_layout=asdict(layout), section_pad=self.SECTION_PAD,
                        excite_port=None if excite_port is None else asdict(excite_port),
                        measure_port=None if measure_port is None else asdict(measure_port),
                        resolved_measure_width=self._measure_width(geometry, layout, x0 - stub_left,
                                                                   monitor_size, geometry_kwargs),
                        resolved_grid=self._grid_key(), lumerical=self._version_key())
            return build_run_config(self, "solve_section", call, geometry)

        return self._cached("solve_section", save_dir, cache_only, compute, config)

    def _output_widths(self) -> List[float]:
        if self.output_monitor_widths is not None:
            return list(self.output_monitor_widths)
        centers = self.output_monitor_centers
        out = []
        for i, yc in enumerate(centers):
            gaps = [abs(yc - oc) for j, oc in enumerate(centers) if j != i]
            out.append(min(self.sim_width - 2 * abs(yc), min(gaps) if gaps else self.sim_width))
        return out

    def _expansion_plane(self, f, name: str, x: float, yc: float, w: float, modes) -> None:
        """A DFT power monitor plus the mode-expansion monitor reading it, x-normal."""
        self._port_plane(f, name, "x", x, yc, w, modes)

    def _band(self, f, wl) -> None:
        """Global source band and monitor sampling = the requested wavelengths."""
        self._source_band(f, wl)
        self._monitor_band(f, wl)

    def _monitor_band(self, f, wl) -> None:
        f.setglobalmonitor("use wavelength spacing", True)
        f.setglobalmonitor("use source limits", False)
        if self.varfdtd_reference is not None:
            # MODE deactivates the wavelength limits when the previous build had one sample.
            f.setglobalmonitor("frequency points", max(2, len(wl)))
        f.setglobalmonitor("minimum wavelength", float(wl.min()) * UM)
        f.setglobalmonitor("maximum wavelength", float(wl.max()) * UM)
        f.setglobalmonitor("frequency points", int(len(wl)))

    @_timing.timed("lumerical.solve")
    def solve(self, geometry, wavelengths, port: str = "top", input_mode: int = 1,
              input_idx: Optional[int] = None, save_dir: Optional[str] = None,
              cache_only: bool = False, **kwargs):
        """Broadband full-device run from one input port, as ``FDTDSolver.solve``.

        Domain: geometry.total_length + 2 * waveguide_length inside the PML, the device's
        polygons extended into the PML. Source and normalization plane at the input port
        (source_margin / monitor_margin from the PML, the source at least SOURCE_GAP_CELLS
        upstream of the plane), output planes monitor_margin before the far PML at
        ``output_monitor_centers``. `port` / `input_idx` select the excited entry of
        ``geometry.input_ys``; the geometry's ``source_aperture_at()`` narrows the source.

        Returns an SMatrix with ports "out_0", "out_1", ... (order of output_monitor_centers):
        entry (out_i, input_mode, k) = a_k(out_i) / a_input(norm), so |entry|^2 is the power
        transmission into mode k, in BEEF's exp(+i beta x) phase convention.
        """
        from ..results.smatrix import SMatrix

        if not self.output_monitor_centers:
            raise ValueError("LumericalFDTDSolver.output_monitor_centers is empty: set the output "
                             "waveguide y-positions (um).")
        if not 1 <= input_mode <= self.num_input_modes:
            raise ValueError(f"input_mode {input_mode} outside 1..{self.num_input_modes}")
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        if wl.size > 2 and np.ptp(np.diff(wl)) > 1e-9 * np.mean(wl):
            raise ValueError("LumericalFDTDSolver: wavelengths must be evenly spaced")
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
            logger.warning("LumericalFDTDSolver.solve: monitor_margin %.3f um leaves less than %d "
                           "cells for the source; it sits one cell inside the PML edge.",
                           self.monitor_margin, self.SOURCE_GAP_CELLS)
            x_src = -half + self.d
        x_out = half - self.monitor_margin
        stub = self.waveguide_length + self.dpml + self.SECTION_PAD

        def compute():
            polys = {layer: [[tuple(map(float, v)) for v in p] for p in ps]
                     for layer, ps in geometry.polygons(stub_length=stub).items() if layer != (1, 0)}
            n_out = self.num_output_modes
            smat = SMatrix(wavelengths=wl)
            with self._fsp_dir() as d, self._session() as f:   # session closes first (Windows)
                # region [-half, half] (x_max rounded up to whole cells)
                self._scene(f, geometry, wl, -half, half, 0.0, 0.0, kwargs, polys=polys, pad=0.0)
                self._add_mode_source(f, "x", "Forward", x_src, y_src, src_w)
                self._set(f, "source", override_global_source_settings=False)
                self._select_source_mode(f, input_mode)
                self._band(f, wl)
                self._expansion_plane(f, "norm", x_norm, y_src, src_w, [int(input_mode)])
                measured, mirror = self._symmetric_output_ports()
                for i, (yc, w) in enumerate(zip(self.output_monitor_centers, self._output_widths())):
                    if i in measured:
                        self._expansion_plane(f, f"out{i}", x_out, yc, w, range(1, n_out + 1))
                fsp = self._project_path(d, f"device_in{idx}_m{input_mode}")
                f.save(fsp)
                self._run(f, fsp)
                a_in = self._amplitudes(f, "norm", "Forward", wl)[:, 0] * self._half_plane_scale(y_src)
                for i in range(len(self.output_monitor_centers)):
                    j = i if i in measured else mirror[i]
                    yc = self.output_monitor_centers[j]
                    a = self._amplitudes(f, f"out{j}", "Forward", wl) * self._half_plane_scale(yc) / a_in[:, None]
                    if self.CONJUGATE:
                        a = np.conj(a)
                    for m in range(n_out):
                        smat.set(a[:, m], port=f"out_{i}", in_mode=input_mode, out_mode=m + 1)
            return smat

        def config():
            from ..cache import build_whole_device_config
            call = dict(port=port, input_mode=input_mode, input_idx=idx, resolved_source_width=src_w,
                        wavelengths=wl, kwargs=kwargs, resolved_output_widths=self._output_widths(),
                        resolved_planes=dict(src=x_src, norm=x_norm, out=x_out),
                        lumerical=self._version_key())
            return build_whole_device_config(self, "solve", call, geometry, geometry.polygons(stub_length=stub))

        return self._cached("solve", save_dir, cache_only, compute, config)

    def solve_native_ports(self, geometry, wavelengths, save_dir: Optional[str] = None,
                           cache_only: bool = False, **kwargs) -> Dict[str, Any]:
        """Full fundamental-mode S-matrix of the device from Lumerical's own ports (BEEF #34).

        Same domain and planes as ``solve()``: an input port "in_k" at the normalization plane
        of each ``geometry.input_ys`` entry, an output port "out_i" monitor_margin before the far
        PML at each ``output_monitor_centers`` entry. Every input port is excited in turn (one
        engine run each, "source port" of the ports group; Lumerical's S-parameter sweep runs
        through the API job manager, which does not start runs on headless Linux). Each port's
        "S" result is its mode amplitude relative to the source port's injected one.

        Returns {"wavelengths": [n_wl], "ports": [names], "S": {(to, from): [n_wl] complex}} for
        every port `to` (reflections included) and every input port `from`, in the caller's
        wavelength order. Compare with ``solve()``'s mode-expansion SMatrix
        (scripts/lumerical_native_ports_check.py)."""
        if self.varfdtd_reference is not None:
            raise NotImplementedError("native ports: 3-D / 2-D FDTD only")
        if not self.output_monitor_centers:
            raise ValueError("LumericalFDTDSolver.output_monitor_centers is empty")
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        if wl.size > 2 and np.ptp(np.diff(wl)) > 1e-9 * np.mean(wl):
            raise ValueError("LumericalFDTDSolver: wavelengths must be evenly spaced")
        half = geometry.total_length / 2 + self.waveguide_length
        x_in, x_out = -half + self.monitor_margin, half - self.monitor_margin
        stub = self.waveguide_length + self.dpml + self.SECTION_PAD
        aperture_at = getattr(geometry, "source_aperture_at", None)
        ports = []
        for k, y in enumerate(getattr(geometry, "input_ys", [0.0])):
            w = self.sim_width - 2 * abs(float(y))
            if aperture_at is not None:      # as solve(): keep a neighbouring input out of the port
                ap = aperture_at(-half + self.source_margin, input_idx=k, **kwargs)
                if ap is not None:
                    w = min(ap, w)
            ports.append((f"in_{k}", x_in, float(y), w, "Forward"))
        ports += [(f"out_{i}", x_out, float(yc), float(w), "Backward")
                  for i, (yc, w) in enumerate(zip(self.output_monitor_centers, self._output_widths()))]

        def compute():
            polys = {layer: [[tuple(map(float, v)) for v in p] for p in ps]
                     for layer, ps in geometry.polygons(stub_length=stub).items() if layer != (1, 0)}
            S = {}
            with self._fsp_dir() as d, self._session() as f:
                self._scene(f, geometry, wl, -half, half, 0.0, 0.0, kwargs, polys=polys, pad=0.0)
                self._band(f, wl)
                lum = {}
                for n, (name, x, yc, w, direction) in enumerate(ports):
                    f.addport()
                    lum[name] = f"FDTD::ports::port {n + 1}"
                    kw = self._plane_kw("x", x, yc, w)
                    # orientation first: changing the injection axis re-lays out the port
                    props = {"injection axis": "x-axis", "direction": direction,
                             "x": kw["x"], "y": kw["y"], "y span": kw["y_span"],
                             **({"mode selection": self._polarized_selection([1])} if self.mode_polarization
                                else {"mode selection": "user select", "selected mode numbers": 1.0})}
                    if self.three_d:
                        props.update({"z": kw["z"], "z span": kw["z_span"]})
                    for k, v in props.items():
                        f.setnamed(lum[name], k, v)
                    got = [f.getnamed(lum[name], k) for k in ("x", "y")]
                    if got[0] is not None and np.max(np.abs(np.asarray(got, float) - [kw["x"], kw["y"]])) > 1e-12:
                        raise RuntimeError(f"Lumerical port {name} placed at {got}, expected "
                                           f"{[kw['x'], kw['y']]}")
                # ports sample their own grid over the source band: dense enough to interpolate
                f.setnamed("FDTD::ports", "monitor frequency points", float(self.PORT_FREQUENCY_POINTS))
                for src in (p[0] for p in ports if p[0].startswith("in_")):
                    f.switchtolayout()
                    f.setnamed("FDTD::ports", "source port", lum[src].rsplit("::", 1)[1])
                    fsp = self._project_path(d, f"ports_{src}")
                    f.save(fsp)
                    self._run(f, fsp)
                    for to in (p[0] for p in ports):
                        r = f.getresult(lum[to], "S")
                        val = self._port_spectrum(r, wl)
                        S[(to, src)] = np.conj(val) if self.CONJUGATE else val
            return {"wavelengths": wl, "ports": [p[0] for p in ports], "S": S}

        def config():
            from ..cache import build_whole_device_config
            call = dict(wavelengths=wl, kwargs=kwargs, ports=[p[:4] for p in ports],
                        native_ports="source-port-loop-v3", port_points=self.PORT_FREQUENCY_POINTS, lumerical=self._version_key())
            return build_whole_device_config(self, "solve_native_ports", call, geometry,
                                             geometry.polygons(stub_length=stub))

        return self._cached("solve_native_ports", save_dir, cache_only, compute, config)

    PORT_FREQUENCY_POINTS = 101     # port monitors' own samples over the source band

    @staticmethod
    def _port_spectrum(r, wl) -> np.ndarray:
        """A port result's complex S at the caller's wavelengths: exact samples where they
        match, else linear interpolation of the real and imaginary parts (the port grid
        spans the source band, which _source_band widens to cover the request)."""
        val = np.asarray(r["S"]).ravel()
        lam = C0 / np.asarray(r["f"], float).ravel() / UM
        order = np.argsort(lam)
        lam, val = lam[order], val[order]
        if wl.min() < lam.min() - 1e-9 or wl.max() > lam.max() + 1e-9:
            raise ValueError(f"Lumerical port band {lam.min():.4f}-{lam.max():.4f} um does not cover "
                             f"the requested {wl.min():.4f}-{wl.max():.4f} um")
        # magnitude and unwrapped phase: on a long device the phase turns ~0.5 rad between
        # samples, and interpolating re / im would lose |S| between them
        mag = np.interp(wl, lam, np.abs(val))
        phase = np.interp(wl, lam, np.unwrap(np.angle(val)))
        return mag * np.exp(1j * phase)

    def _port_planes(self, excite_port, measure_port, lo, hi, y0, y1):
        """Device-frame placement of explicit PortSpec ports, FDTDSolver's convention: an excite
        port sits at its launch edge (low edge for sign +1, high for -1), source at source_margin
        and normalization at monitor_margin from it; a measure port at the opposite edge
        (high for +1), monitor_margin inside. Returns dicts with axis, along positions,
        transverse centre / width and the direction each side is read in."""
        def edges(axis):
            return (lo, hi) if axis == "x" else (y0, y1)

        p = excite_port
        a0, a1 = edges(p.axis)
        edge = a0 if p.sign == 1 else a1
        norm = edge + p.sign * self.monitor_margin
        src = edge + p.sign * self.source_margin
        gap = self.SOURCE_GAP_CELLS * self.d
        if (norm - src) * p.sign < gap:                 # source upstream of the plane
            src = norm - p.sign * gap
        if (src - edge) * p.sign < self.d:
            logger.warning("LumericalFDTDSolver: the %s-port source sits within one cell of the "
                           "domain edge; increase monitor_margin.", p.axis)
            src = edge + p.sign * self.d
        ex = dict(axis=p.axis, src=src, norm=norm, c=p.center, w=p.width,
                  direction="Forward" if p.sign == 1 else "Backward")
        q = measure_port
        b0, b1 = edges(q.axis)
        mea = (b1 if q.sign == 1 else b0) - q.sign * self.monitor_margin
        me = dict(axis=q.axis, pos=mea, c=q.center, w=q.width,
                  direction="Forward" if q.sign == 1 else "Backward")
        return ex, me

    def _plane_kw(self, axis, along, c, w):
        """addmode / addpower / addmodeexpansion position kwargs of an x- or y-normal plane."""
        if not self.three_d:
            z_kw = {}
        elif self.port_z_window is None:
            z_kw = dict(z=0, z_span=self.sim_height * UM)
        else:
            z0, z1 = self.port_z_window
            z_kw = dict(z=0.5 * (z0 + z1) * UM, z_span=(z1 - z0) * UM)
        if axis == "x":
            return dict(x=along * UM, y=c * UM, y_span=w * UM, **z_kw)
        return dict(y=along * UM, x=c * UM, x_span=w * UM, **z_kw)

    def _add_mode_source(self, f, axis, direction, along, center, width, **props):
        kw = self._plane_kw(axis, along, center, width)
        if self.varfdtd_reference is None:
            f.addmode(name="source", injection_axis=f"{axis}-axis", direction=direction, **kw, **props)
        else:
            f.addmodesource(name="source", injection_axis=axis, direction=direction, **kw, **props)

    def _polarized_selection(self, modes) -> Optional[str]:
        """Lumerical's "fundamental TE/TM mode" for mode_polarization, else None. Single-mode
        ports only (mode 1)."""
        if self.mode_polarization is None:
            return None
        if [int(m) for m in modes] != [1]:
            raise ValueError(f"mode_polarization={self.mode_polarization!r} needs single-mode ports (mode 1), "
                             f"got modes {list(modes)}")
        return f"fundamental {self.mode_polarization.upper()} mode"

    def _select_source_mode(self, f, mode):
        sel = self._polarized_selection([mode])
        if sel is not None:
            self._set(f, "source", mode_selection=sel)
            return
        if self.varfdtd_reference is None:
            self._set(f, "source", mode_selection="user select", selected_mode_number=int(mode))
        else:
            if mode != 1:
                raise ValueError("varFDTD supports fundamental-mode ports")
            self._set(f, "source", mode_selection="fundamental mode")

    def _solve_section_ports(self, geometry, wl, x0, x1, n_in, n_out, stub_left, stub_right,
                             excite_port, measure_port, y0, y1, save_dir, cache_only, geometry_kwargs):
        """solve_section with explicit PortSpecs, at least one y-normal: the domain spans [y0, y1]
        in y (and the padded section in x); the excited side carries n_in modes, the measured
        side n_out, regardless of counts (FDTDSolver's override rule). A side given no PortSpec
        is the x-normal port at its section edge: excite side low x (sign +1), measured side
        high x (sign +1), spanning [y0, y1]."""
        from .fdtd import PortSpec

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

        def compute():
            T = np.zeros((len(wl), n_out, n_in), complex)
            with self._fsp_dir() as d, self._session() as f:
                for k in range(1, n_in + 1):
                    f.switchtolayout()
                    f.deleteall()
                    self._scene(f, geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs,
                                y_bounds=(y0, y1))
                    self._add_mode_source(f, ex["axis"], ex["direction"], ex["src"], ex["c"], ex["w"])
                    self._set(f, "source", override_global_source_settings=False)
                    self._select_source_mode(f, k)
                    self._band(f, wl)
                    self._port_plane(f, "norm", ex["axis"], ex["norm"], ex["c"], ex["w"], [k])
                    self._port_plane(f, "mea", me["axis"], me["pos"], me["c"], me["w"], range(1, n_out + 1))
                    fsp = self._project_path(d, f"ports_exc{k}")
                    f.save(fsp)
                    self._run(f, fsp)
                    a_norm = self._amplitudes(f, "norm", ex["direction"], wl)[:, 0]
                    ratio = self._amplitudes(f, "mea", me["direction"], wl) / a_norm[:, None]
                    if self.CONJUGATE:
                        ratio = np.conj(ratio)
                    T[:, :, k - 1] = ratio[:, :n_out]
            return T

        def config():
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, y0=y0, y1=y1, wavelengths=wl, n_modes_in=n_in, n_modes_out=n_out,
                        stub_left=stub_left, stub_right=stub_right, geometry_kwargs=geometry_kwargs,
                        excite_port=asdict(excite_port), measure_port=asdict(measure_port),
                        resolved_planes=dict(excite=ex, measure=me), section_pad=self.SECTION_PAD,
                        resolved_grid=self._grid_key(), lumerical=self._version_key())
            return build_run_config(self, "solve_section", call, geometry)

        return self._cached("solve_section", save_dir, cache_only, compute, config)

    def _port_plane(self, f, name, axis, along, c, w, modes):
        """DFT power monitor + mode-expansion monitor on an x- or y-normal plane."""
        kw = self._plane_kw(axis, along, c, w)
        plane = f"2D {axis.upper()}-normal"
        line = "Linear Y" if axis == "x" else "Linear X"
        f.addpower(name=f"{name}_dft", monitor_type=plane if self.three_d else line, **kw)
        # Native FDTD keeps a plane-type expansion object even in a 2-D simulation.
        expansion = line if self.varfdtd_reference is not None else plane
        f.addmodeexpansion(name=name, monitor_type=expansion, **kw)
        sel = self._polarized_selection(list(modes))
        if sel is not None:
            self._set(f, name, mode_selection=sel)
        elif self.varfdtd_reference is None:
            self._set(f, name, mode_selection="user select")
            self._set_modes(f, name, list(modes))
        else:
            if list(modes) != [1]:
                raise ValueError("varFDTD supports fundamental-mode ports")
            # MODE's raw expansion mode 1 can be orthogonal to the propagated slab family.
            self._set(f, name, mode_selection="fundamental mode")
        f.setexpansion(name, f"{name}_dft")

    @_timing.timed("lumerical.solve_section_multi_length")
    def solve_section_multi_length(self, geometry, wavelengths, mid: float, lengths: Sequence[float],
                                   n_modes: int, monitor_center=None, monitor_size=None,
                                   measure_diagonal_only: bool = False, save_dir: Optional[str] = None,
                                   cache_only: bool = False, **geometry_kwargs) -> np.ndarray:
        """Modal transfer matrices at several lengths from one run per excited mode, as
        ``FDTDSolver.solve_section_multi_length``: one domain sized to max(lengths) with the
        shared layout, one measure plane per length at ``merged_mea_positions``.
        Returns complex [len(lengths), len(wavelengths), n_modes, n_modes]."""
        from .fdtd import merged_mea_positions

        wl = np.atleast_1d(np.asarray(wavelengths, float))
        if wl.size > 2 and np.ptp(np.diff(wl)) > 1e-9 * np.mean(wl):
            raise ValueError("LumericalFDTDSolver: wavelengths must be evenly spaced")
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
            with self._fsp_dir() as d, self._session() as f:   # session closes first (Windows)
                for k in range(1, layout.n_excite + 1):
                    f.switchtolayout()
                    f.deleteall()
                    names = self._build(f, geometry, wl, x0, x1, 0.0, 0.0, layout, [], k,
                                        layout.n_measure, geometry_kwargs, mea_positions=positions,
                                        monitor_size=monitor_size)
                    fsp = self._project_path(d, f"multi_exc{k}")
                    f.save(fsp)
                    self._run(f, fsp)
                    a_norm = self._amplitudes(f, "norm", names["direction"], wl)[:, 0]
                    for i in range(len(lengths)):
                        ratio = self._amplitudes(f, f"mea{i}", names["direction"], wl) / a_norm[:, None]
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
                        resolved_grid=self._grid_key(), lumerical=self._version_key())
            return build_run_config(self, "solve_section_multi_length", call, geometry)

        return self._cached("solve_section_multi_length", save_dir, cache_only, compute, config)

    @_timing.timed("lumerical.solve_reflection")
    def solve_reflection(self, geometry, wavelengths, port: str = "top", input_mode: int = 1,
                         edge_clearance: float = 0.0, extend_input_waveguide: bool = False,
                         save_dir: Optional[str] = None, cache_only: bool = False, **kwargs):
        """Broadband reflection of a single-port device, as ``FDTDSolver.solve_reflection``:
        one run, a forward mode source and one mode-expansion plane downstream of it reading
        the incident (a) and reflected (b) amplitudes of `input_mode`.

        Same domain rule: the PML sits `edge_clearance` outside geometry.total_length's
        bounding box; extend_input_waveguide=True draws the input waveguide into the PML.
        Returns an SMatrix with one entry, port "in", in_mode = out_mode = input_mode: r = b / a
        at the monitor (the reference plane), in BEEF's phase convention (see CONJUGATE)."""
        from ..results.smatrix import SMatrix
        from .fdtd import check_reflection_layout

        wl = np.atleast_1d(np.asarray(wavelengths, float))
        if wl.size > 2 and np.ptp(np.diff(wl)) > 1e-9 * np.mean(wl):
            raise ValueError("LumericalFDTDSolver: wavelengths must be evenly spaced")
        input_ys = list(getattr(geometry, "input_ys", [0.0]))
        y_src = input_ys[len(input_ys) - 1 if port == "top" else 0]
        stub = (edge_clearance + self.dpml + self.SECTION_PAD) if extend_input_waveguide else 0.0
        L_in = geometry.total_length + 2 * edge_clearance
        x_lo = -L_in / 2
        src_x = x_lo + self.source_margin
        mon_x = max(x_lo + self.monitor_margin, src_x + self.SOURCE_GAP_CELLS * self.d)  # downstream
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
            polys = {layer: [[tuple(map(float, v)) for v in p] for p in ps] for layer, ps in polys_all.items()
                     if layer != (1, 0)}
            with self._fsp_dir() as d, self._session() as f:   # session closes first (Windows)
                # the region is [x_lo, -x_lo] (rounded up to whole cells)
                self._scene(f, geometry, wl, x_lo, -x_lo, 0.0, 0.0, kwargs, polys=polys, pad=0.0)
                # the reflection has to come back: two transits
                self._set(f, self._solver_name, simulation_time=self._resolved_run_time(2 * L_in, wl))
                self._add_mode_source(f, "x", "Forward", src_x, y_src, src_w)
                self._set(f, "source", override_global_source_settings=False)
                self._source_band(f, wl)
                self._select_source_mode(f, input_mode)
                self._monitor_band(f, wl)
                self._port_plane(f, "refl", "x", mon_x, y_src, src_w, [int(input_mode)])
                fsp = self._project_path(d, "reflection")
                f.save(fsp)
                self._run(f, fsp)
                a = self._amplitudes(f, "refl", "Forward", wl)[:, 0]
                b = self._amplitudes(f, "refl", "Backward", wl)[:, 0]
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
                        resolved_source_width=src_w, lumerical=self._version_key())
            return build_whole_device_config(self, "solve_reflection", call, geometry,
                                             geometry.polygons(stub_length=stub))

        return self._cached("solve_reflection", save_dir, cache_only, compute, config)

    # ------------------------------------------------------------------
    # Modes (Lumerical's own mode solver, through the FDTD mode source: no MODE license)
    # ------------------------------------------------------------------
    def _cut_polygons(self, geometry, x0, x1, geometry_kwargs):
        """{layer: polygons} of exactly [x0, x1] (device frame), the end cross-sections extruded
        outward through the pad and the PML. The mode methods solve one cross-section, so no real
        geometry past [x0, x1] is needed, and drawing it can fail: `_section_polygons` extends
        ~1.5 um past the section, which lands inside a neighbouring taper at a hybrid chain's
        interfaces ("Cut/stub ... falls strictly inside a taper band"; the chain's mode-
        correspondence check was then skipped). As LumericalEMESolver's body cut."""
        gds = geometry.section_gds(x0, x1, self.sim_width, stub_left=0.0, stub_right=0.0, **geometry_kwargs)
        e, tol = self.SECTION_PAD + self.dpml + 1.0, 1e-9

        def move(x):
            x = x + x0
            return x0 - e if abs(x - x0) < tol else x1 + e if abs(x - x1) < tol else x
        return {layer: [[(move(x), y) for x, y in p] for p in polys]
                for layer, polys in gds.items() if layer != (1, 0)}

    def mesh_info(self, geometry, wavelengths, x0, x1, stub_left=0.0, stub_right=0.0,
                  **geometry_kwargs) -> Dict[str, Any]:
        """The mesh Lumerical resolves for the section's scene (without running it): cell counts
        and the smallest / largest step per axis in um, and the total cell count. Useful with
        ``mesh="auto"``, `mesh_min_step` and `mesh_grading`, whose cell count is not fixed by `res`."""
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        with self._session() as f:
            self._scene(f, geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs)
            # 2025 R1 has no mesh script command: the region's x / y / z results are the live
            # mesh of the current layout (they follow mesh accuracy without a run; PACE probe)
            out: Dict[str, Any] = {}
            cells = 1
            for a in ("xyz" if self.three_d else "xy"):
                r = f.getresult(self._solver_name, a)
                c = np.asarray(r[a] if isinstance(r, dict) else r, float).ravel() / UM
                d = np.diff(c)
                out[f"n{a}"] = int(c.size)
                out[f"d{a}_min"], out[f"d{a}_max"] = (float(d.min()), float(d.max())) if d.size else (0.0, 0.0)
                cells *= int(c.size)
            out["cells"] = cells
        return out

    def _mode_plane(self, f, geometry, wl, x0, x1, monitor_center, monitor_size, geometry_kwargs):
        """Draw the section [x0, x1] (cut exactly at its ends, see _cut_polygons) and a mode
        source on its mid cross-section."""
        lo = self._scene(f, geometry, wl, x0, x1, 0.0, 0.0, geometry_kwargs,
                         polys=self._cut_polygons(geometry, x0, x1, geometry_kwargs))
        c = 0.0 if monitor_center is None else float(monitor_center)
        w = self.sim_width if monitor_size is None else float(monitor_size)
        self._add_mode_source(f, "x", "Forward", 0.5 * (x0 + x1), c, w)
        self._set(f, "source", override_global_source_settings=True)
        return lo

    def _solve_mode(self, f, wavelength: float, mode: int):
        """neff (complex) and the field profile dataset of `mode` at `wavelength` (um)."""
        self._set(f, "source", center_wavelength=float(wavelength) * UM,
                  wavelength_span=0.001 * float(wavelength) * UM)
        self._select_source_mode(f, mode)
        f.updatesourcemode(int(mode))
        neff = np.asarray(f.getresult("source", "neff")["neff"]).ravel()
        return complex(neff[len(neff) // 2]), f.getresult("source", "mode profile")

    @_timing.timed("lumerical.section_mode_neff")
    def section_mode_neff(self, geometry, wavelengths, x0, x1, n_modes, monitor_center=None,
                          monitor_size=None, pad=None, save_dir=None, cache_only=False,
                          **geometry_kwargs) -> np.ndarray:
        """Effective indices [n_wl, n_modes] (real) at the section's mid cross-section, from
        Lumerical's mode solver on the section's FDTD mesh, as ``FDTDSolver.section_mode_neff``.
        `pad` is accepted for signature compatibility and ignored."""
        if self.varfdtd_reference is not None:
            raise NotImplementedError("Use solve_section_multi_length to measure varFDTD propagation")
        wl = np.atleast_1d(np.asarray(wavelengths, float))

        def compute():
            out = np.zeros((len(wl), n_modes))
            with self._session() as f:
                self._mode_plane(f, geometry, wl, x0, x1, monitor_center, monitor_size, geometry_kwargs)
                for i, w in enumerate(wl):
                    for m in range(n_modes):
                        out[i, m] = self._solve_mode(f, w, m + 1)[0].real
            return out

        def config():
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, wavelengths=wl, n_modes=n_modes, monitor_center=monitor_center,
                        monitor_size=monitor_size, geometry_kwargs=geometry_kwargs,
                        lumerical=self._version_key())
            return build_run_config(self, "section_mode_neff", call, geometry)

        return self._cached("section_mode_neff", save_dir, cache_only, compute, config)

    def section_mode_fields(self, geometry, wavelength, x0, x1, n_modes, y_grid, z_grid,
                            monitor_center=None, monitor_size=None, pad=None,
                            **geometry_kwargs) -> Dict[str, np.ndarray]:
        """neff and transverse fields of the first n_modes modes at the section's mid
        cross-section, sampled at the caller's device-frame (y_grid, z_grid) points, as
        ``FDTDSolver.section_mode_fields``. Returns {"neff": [n_modes], "Ex".."Hz":
        [n_modes, len(y_grid), len(z_grid)]}; 0 outside the mode plane. Normalization is
        Lumerical's; the consumers (beef.mode_identity) only use the field shape."""
        if self.varfdtd_reference is not None:
            raise NotImplementedError("varFDTD section mode fields are unavailable")
        from scipy.interpolate import RegularGridInterpolator

        wl = np.atleast_1d(float(wavelength))
        Y, Z = np.meshgrid(np.asarray(y_grid, float), np.asarray(z_grid, float), indexing="ij")
        pts = np.stack([Y.ravel(), Z.ravel()], axis=-1)
        names = ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz")
        out = {k: np.zeros((n_modes, *Y.shape), complex) for k in names}
        neff = np.zeros(n_modes)
        with self._session() as f:
            self._mode_plane(f, geometry, wl, x0, x1, monitor_center, monitor_size, geometry_kwargs)
            for m in range(n_modes):
                n, prof = self._solve_mode(f, wl[0], m + 1)
                neff[m] = n.real
                y = np.asarray(prof["y"], float).ravel() / UM
                z = np.asarray(prof.get("z", [0.0]), float).ravel() / UM
                sample_pts = pts
                if not self.three_d and len(z) == 1:
                    sample_pts = np.column_stack([pts[:, 0], np.full(len(pts), z[0])])
                for fld, comps in (("E", names[:3]), ("H", names[3:])):
                    data = np.asarray(prof[fld])              # [nx, ny, nz, nf, 3]
                    data = data.reshape(-1, len(y), len(z), data.shape[-2], 3)[0, :, :, data.shape[-2] // 2]
                    for j, k in enumerate(comps):
                        interp = [RegularGridInterpolator((y, z), part, bounds_error=False, fill_value=0.0)
                                  for part in (data[..., j].real, data[..., j].imag)]
                        out[k][m] = (interp[0](sample_pts) + 1j * interp[1](sample_pts)).reshape(Y.shape)
        return dict(neff=neff, **out)

    def section_mode_beta(self, geometry, wavelengths, x0, x1, n_modes, lengths=None,
                          monitor_center=None, monitor_size=None, save_dir=None,
                          cache_only=False, use_merged_domain=True, seed_anchors=3,
                          **geometry_kwargs) -> np.ndarray:
        """Propagation constants (rad/um) [n_wl, n_modes] this solver's FDTD accumulates
        through the section's cross-section; see ``section_mode_beta_details``."""
        return self.section_mode_beta_details(
            geometry, wavelengths, x0, x1, n_modes, lengths=lengths, monitor_center=monitor_center,
            monitor_size=monitor_size, save_dir=save_dir, cache_only=cache_only,
            use_merged_domain=use_merged_domain, seed_anchors=seed_anchors, **geometry_kwargs).beta

    def section_mode_beta_details(self, geometry, wavelengths, x0, x1, n_modes, lengths=None,
                                  monitor_center=None, monitor_size=None, save_dir=None,
                                  cache_only=False, use_merged_domain=True, seed_anchors=3,
                                  strict=True, **geometry_kwargs):
        """beta calibration of a uniform cross-section, ``FDTDSolver.section_mode_beta_details``
        run on this solver: seeded by Lumerical's mode solver (``section_mode_neff``), then a
        phase-vs-length fit at `lengths`: one merged-domain run (``solve_section_multi_length``)
        or, with use_merged_domain=False, one ``solve_section`` run per length. Returns a
        ``BetaCalibration``."""
        if self.varfdtd_reference is not None:
            raise NotImplementedError("Use solve_section_multi_length to measure varFDTD propagation")
        # FDTDXSolver's version: FDTDSolver's default-length rule, but every length a whole
        # number of cells, so plane spacings are exact even where monitors snap to the mesh
        # (off-grid default lengths put the merged fit 1.2% low on 2025 R1, LAB_PC)
        return FDTDXSolver.section_mode_beta_details(
            self, geometry, wavelengths, x0, x1, n_modes, lengths=lengths,
            monitor_center=monitor_center, monitor_size=monitor_size, save_dir=save_dir,
            cache_only=cache_only, use_merged_domain=use_merged_domain, seed_anchors=seed_anchors,
            strict=strict, **geometry_kwargs)

    _grid_lengths = FDTDXSolver._grid_lengths

    # ------------------------------------------------------------------
    def _half_plane_scale(self, y_center) -> float:
        """Amplitude factor for an expansion plane centred on the y-symmetry plane: the
        simulated half domain holds half its mode power, so the amplitude is sqrt(2) too small
        relative to a plane lying wholly in the kept half (mmi_1x2 with y_symmetry: T per port
        came out 2x the full-domain value without it). 1 without y_symmetry."""
        if self.y_symmetry is None or abs(y_center) > 0.5 * self.d:
            return 1.0
        return math.sqrt(2.0)

    def _symmetric_output_ports(self):
        """(output ports to measure, {port in the removed half: its mirror image}). Without
        y_symmetry every port is measured. With it the region keeps y >= 0, so a port centred
        at y < 0 is read from its mirror port at -y: the symmetry boundary keeps one field parity
        and requires a mirror-symmetric device, so the two coefficients are equal (mode for
        mode, for the port modes of that parity). A port below y = 0 without a mirror port
        raises."""
        centers = list(self.output_monitor_centers)
        if self.y_symmetry is None:
            return set(range(len(centers))), {}
        tol = 0.5 * self.d
        measured = {i for i, yc in enumerate(centers) if yc > -tol}
        mirror = {}
        for i, yc in enumerate(centers):
            if i in measured:
                continue
            match = [j for j in measured if abs(centers[j] + yc) <= tol]
            if not match:
                raise ValueError(f"y_symmetry: output port {i} at y = {yc:g} lies in the removed "
                                 f"half and has no mirror port at y = {-yc:g}")
            mirror[i] = match[0]
        return measured, mirror

    def _run(self, f, fsp: str) -> None:
        if self.export_data:
            self._add_export_monitors(f, fsp)
        if self.run_mode == "api":
            f.run()
        else:
            self._run_engine(f, fsp)
        if self.export_data:
            self._export(f, fsp)

    def _run_engine(self, f, fsp: str) -> None:
        import subprocess
        engine = (find_engine(self.lumerical_dir, varfdtd=True) if self.varfdtd_reference is not None
                  else find_engine(self.lumerical_dir))
        cmd = [engine]
        if self.mpi_processes:
            import shlex
            mpi = os.path.join(os.path.dirname(engine), f"fdtd-engine-{self.mpi_engine}-lcl")
            if not os.path.exists(mpi):
                raise FileNotFoundError(f"no MPI engine {mpi}")
            cmd = shlex.split(self.mpi_launcher) + ["-n", str(self.mpi_processes), mpi]
        if self.backend == "gpu":
            cmd.append("-gpu")             # the engine's GPU solver (the .fsp does not carry it)
        elif self.threads:
            cmd += ["-t", str(int(self.threads))]
        cmd.append(fsp)
        p = subprocess.run(cmd, cwd=os.path.dirname(fsp), capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"Lumerical engine failed ({p.returncode}): {(p.stderr or p.stdout)[-2000:]}")
        f.load(fsp)

    def _add_export_monitors(self, f, fsp: str) -> None:
        """export_data "fields" / "index": a z-normal profile / index monitor through z = 0,
        spanning the region (clipped by Lumerical), sampled as the other monitors; the project
        is saved again with them."""
        added = False
        for kind, add in (("fields", "addprofile"), ("index", "addindex")):
            name = self.EXPORT_MONITORS[kind]
            if kind not in self.export_data or f.getnamednumber(name):
                continue
            kw = dict(x=0, x_span=self.EXPORT_SPAN, y=0, y_span=self.EXPORT_SPAN)
            if self.three_d:
                kw["z"] = 0
            getattr(f, add)(name=name, monitor_type="2D Z-normal", **kw)
            added = True
        if added:
            f.save(fsp)

    def _export(self, f, fsp: str) -> str:
        """Write the export_data monitors' results next to the project (<project>.npz / .mat):
        one entry per dataset array, "<monitor>__<name>" (e.g. "norm_dft__E", "norm_dft__x")."""
        mons = []
        if "ports" in self.export_data:
            listing = f.getresult()           # no argument: the objects that hold results
            names = listing.split("\n") if isinstance(listing, str) else list(listing or [])
            mons += [(n.strip(), ("E", "H")) for n in names if n.strip().endswith("_dft")]
        if "fields" in self.export_data:
            mons.append((self.EXPORT_MONITORS["fields"], ("E", "H")))
        if "index" in self.export_data:
            mons.append((self.EXPORT_MONITORS["index"], ("index",)))
        data = {}
        for name, results in mons:
            for what in results:
                r = f.getresult(name, what)
                for k, v in (r.items() if isinstance(r, dict) else [(what, r)]):
                    if isinstance(v, (np.ndarray, int, float, complex)):
                        data.setdefault(re.sub(r"\W", "_", f"{name}__{k}"), np.asarray(v))
        stem = os.path.splitext(fsp)[0]
        if self.export_format == "mat":
            from scipy.io import savemat
            path = stem + ".mat"
            savemat(path, data, do_compression=True)
        else:
            path = stem + ".npz"
            np.savez_compressed(path, **data)
        logger.info("LumericalFDTDSolver: exported %d arrays to %s", len(data), path)
        return path

    @contextlib.contextmanager
    def _fsp_dir(self):
        if self.keep_fsp:
            root = os.path.abspath(self.keep_fsp)
            os.makedirs(root, exist_ok=True)
            with _KEEP_LOCK:
                busy = _KEEP_IN_USE.get(root, 0) > 0
                if self.keep_fsp_subdirs or busy:
                    d = os.path.join(root, f"run-{time.strftime('%Y%m%d-%H%M%S')}-{os.getpid()}-{next(_KEEP_COUNTER)}")
                    os.makedirs(d, exist_ok=True)
                    if busy and not self.keep_fsp_subdirs:
                        logger.info("LumericalFDTDSolver: %s is in use by a concurrent call; projects go to %s",
                                    root, d)
                else:
                    d = root
                _KEEP_IN_USE[root] = _KEEP_IN_USE.get(root, 0) + 1
            try:
                yield d
            finally:
                with _KEEP_LOCK:
                    _KEEP_IN_USE[root] -= 1
        else:
            with tempfile.TemporaryDirectory(prefix="beef_lum_", ignore_cleanup_errors=True) as d:
                yield d

    def _project_path(self, folder, name):
        return os.path.join(folder, name + (".lms" if self.varfdtd_reference is not None else ".fsp"))

    def _version_key(self) -> Dict[str, Any]:
        """What the cache key adds: the solver settings that change results and the install."""
        sidewall_key = {}
        if stack_has_slanted_walls(self.material_stack):
            sidewall_key["sidewall_geometry"] = "union-before-slicing-v1"
            if stack_has_leaning_walls(self.material_stack):
                sidewall_key["wall_lean_geometry"] = "shifted-slices-v1"
        if self.y_symmetry is not None:
            # solve(): mirror ports + sqrt(2) for planes on the symmetry plane (older results 2x)
            sidewall_key["y_symmetry_ports"] = "mirror-halfplane-v1"
        # the release tag (e.g. "v251") only: install paths and the license stay out of the
        # cache config, which may be committed or shared
        try:
            m = re.search(r"v\d{3}", find_lumerical_dir(self.lumerical_dir))
            release = m.group(0) if m else "unknown"
        except ImportError:
            release = "unknown"
        options = {}
        if self.mesh_overrides:
            options["mesh_overrides"] = [asdict(box) for box in self.mesh_overrides]
        # boundary controls enter the key only when not default, so existing caches stay valid
        for k, default in (("pml_profile", None), ("pml_layers", None), ("y_boundary", "pml"),
                           ("z_boundary", "pml"), ("bloch_k", {})):
            if getattr(self, k) != default:
                options[k] = getattr(self, k)
        if not self.three_d:
            options["dimensions"] = 2
        if self.varfdtd_reference is not None:
            options["varfdtd_reference"] = self.varfdtd_reference
        # new controls enter the key only when set, so existing caches stay valid
        for k in ("mesh_min_step", "mesh_grading", "mesh_refinement", "lumerical_materials", "material_fit",
                  "port_z_window"):
            if getattr(self, k) is not None:
                options[k] = getattr(self, k)
        return {**options, "mesh": self.mesh, "mesh_accuracy": self.mesh_accuracy, "conformal": self.conformal,
                "backend": self.backend, "release": release,
                "material_stack": layered_stack_key(self.material_stack), **sidewall_key}
