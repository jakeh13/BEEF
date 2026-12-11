# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""One switch between BEEF's FDTD section solvers.

`make_fdtd_solver(kind, ...)` builds the MEEP `FDTDSolver`, the JAX `FDTDXSolver`, the
Ansys `LumericalFDTDSolver` or the Flexcompute `Tidy3DFDTDSolver` from the settings they share, so a script, a hybrid model or a
config file picks the solver with a single string and the rest of the setup stays the same.
Solver-specific settings go in `options` and are passed through unchanged.

    fdtd = make_fdtd_solver("lumerical", res=30, sim_width=3, sim_height=2,
                            options={"backend": "gpu"})
    hybrid = HybridSolver([fdtd, EMESolver(...), fdtd], ...)
"""
from __future__ import annotations

from typing import Any, Dict, Optional

from ..materials.stack import MaterialStack, SOI_160

FDTD_KINDS = ("meep", "fdtdx", "lumerical", "tidy3d")
_ALIASES = {"fdtd": "meep", "mp": "meep", "jax": "fdtdx", "lum": "lumerical", "ansys": "lumerical", "td": "tidy3d", "flexcompute": "tidy3d"}

# FDTDX's and Lumerical's mode sources cannot sit on the PML; MEEP's eigenmode source can.
_MIN_SOURCE_MARGIN = {"fdtdx": 0.1, "lumerical": 0.1, "tidy3d": 0.1}


def fdtd_solver_class(kind: str):
    """The solver class for `kind` ("meep" | "fdtdx" | "lumerical" | "tidy3d", or an alias)."""
    k = _ALIASES.get(kind.lower(), kind.lower())
    if k == "meep":
        from .fdtd import FDTDSolver
        return FDTDSolver
    if k == "fdtdx":
        from .fdtdx_solver import FDTDXSolver
        return FDTDXSolver
    if k == "lumerical":
        from .lumerical_solver import LumericalFDTDSolver
        return LumericalFDTDSolver
    if k == "tidy3d":
        from .tidy3d_solver import Tidy3DFDTDSolver
        return Tidy3DFDTDSolver
    raise ValueError(f"unknown FDTD solver {kind!r}: use one of {FDTD_KINDS}")


def make_fdtd_solver(
    kind: str = "meep",
    res: float = 25.0,
    sim_width: float = 3.0,
    sim_height: float = 2.0,
    dpml: float = 0.5,
    source_margin: Optional[float] = None,
    monitor_margin: float = 0.25,
    three_d: bool = True,
    material_stack: MaterialStack = SOI_160,
    dispersive: Optional[bool] = False,
    half_domain_aperture: bool = False,
    options: Optional[Dict[str, Any]] = None,
):
    """An FDTD section solver of `kind` with the shared settings (same meaning for every kind).

    Args:
        kind: "meep" (FDTDSolver), "fdtdx" (FDTDXSolver), "lumerical" (LumericalFDTDSolver) or
            "tidy3d" (Tidy3DFDTDSolver, runs on Flexcompute's servers with your own tidy3d account).
        source_margin: None picks a value every backend accepts (0.25 um); an explicit value
            below what FDTDX / Lumerical / Tidy3D allow (0.1 um, source off the PML) raises.
        options: solver-specific keyword arguments, e.g. {"backend": "gpu", "dtype": "float32"}
            (FDTDX), {"backend": "gpu", "mesh": "auto"} (Lumerical), {"decay_tol": 1e-6}
            (MEEP). Unknown keys raise the solver's own TypeError.
    """
    cls = fdtd_solver_class(kind)
    k = _ALIASES.get(kind.lower(), kind.lower())
    if source_margin is None:
        source_margin = 0.25
    if source_margin < _MIN_SOURCE_MARGIN.get(k, 0.0):
        raise ValueError(f"{k}: source_margin must be >= {_MIN_SOURCE_MARGIN[k]} um (got {source_margin})")
    return cls(res=res, sim_width=sim_width, sim_height=sim_height, dpml=dpml,
               source_margin=source_margin, monitor_margin=monitor_margin, three_d=three_d,
               material_stack=material_stack, dispersive=dispersive,
               half_domain_aperture=half_domain_aperture, **(options or {}))
