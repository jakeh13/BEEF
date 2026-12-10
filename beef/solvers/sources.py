# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Free-space and point sources for FDTD runs that are not mode-launched (BEEF #34).

Solver-neutral descriptions, in BEEF's device frame (um, x along the device, z normal to the
chip, z = 0 the core's mid-plane), with angles in degrees. `LumericalFDTDSolver.solve_source`
is the first backend that runs them.

- `GaussianBeam`: a (tilted) Gaussian beam, e.g. a fibre mode above a grating coupler.
- `DipoleSource`: an electric or magnetic point dipole.
- `TFSFSource`: a plane wave confined to a total-field / scattered-field box.

Each is a frozen dataclass that checks itself on construction and gives `cache_key()`, so it
enters BEEF's result-cache key in full (every field changes the result).
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any, Dict, Optional, Tuple

AXES = ("x", "y", "z")
DIRECTIONS = ("forward", "backward")


def _finite(name: str, *vals) -> None:
    if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in vals):
        raise ValueError(f"{name} must be finite numbers, got {vals!r}")


def _axis_direction(axis: str, direction: str) -> None:
    if axis not in AXES:
        raise ValueError(f"injection_axis must be one of {AXES}, got {axis!r}")
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {DIRECTIONS}, got {direction!r}")


def _angles(theta: float, phi: float, pol: float) -> None:
    _finite("angle_theta / angle_phi / polarization_angle", theta, phi, pol)
    if not -90.0 < theta < 90.0:
        raise ValueError(f"angle_theta must lie in (-90, 90) degrees, got {theta}")


def _center(center) -> Tuple[float, float, float]:
    c = tuple(float(v) for v in center)
    if len(c) != 3:
        raise ValueError(f"center must be (x, y, z) in um, got {center!r}")
    _finite("center", *c)
    return c


class _Source:
    kind = "source"

    def cache_key(self) -> Dict[str, Any]:
        return {"kind": self.kind, **asdict(self)}


@dataclass(frozen=True)
class GaussianBeam(_Source):
    """A Gaussian beam launched from a plane normal to `injection_axis`.

    Args:
        center: (x, y, z) of the beam axis on the injection plane (um). For a grating coupler
            with the default z injection, z is the source height above the chip (inside the
            simulation region, below the top PML) and (x, y) where the beam axis crosses that
            plane.
        waist_radius: 1/e field radius w0 (um); an SMF-28 fibre mode at 1550 nm has w0 ~ 5.2.
        angle_theta: tilt of the beam axis from the injection axis (degrees, |theta| < 90), the
            fibre angle of a grating coupler.
            Lumerical's "angle theta": with z injection, `direction="backward"` and phi = 0, a
            positive theta sends the beam towards -x (Lumerical 2025 R1, PACE check), i.e. it
            couples a grating into a guide leaving along +x.
        angle_phi: azimuth of that tilt about the injection axis (degrees). For z injection,
            phi = 0 tilts the beam in the x-z plane (the plane of a grating along x).
        polarization_angle: angle of E in the source plane (degrees), measured from the plane of
            incidence: 0 = p (E in the x-z plane for z injection, phi = 0), 90 = s (E along y:
            TE for a grating along x). Lumerical's "polarization angle"; for x injection at
            normal incidence 0 gives E along y (TE of an x-guide) and 90 E along z.
        injection_axis: "x", "y" or "z" (default "z": from above / below the chip).
        direction: "forward" (towards +axis) or "backward" (default: towards -axis, i.e. down
            onto the chip for z injection).
        distance_from_waist: distance (um) from the waist to the injection plane along the
            beam, Lumerical's "distance from waist" (its sign convention: positive for a beam
            already diverging at the source plane). 0 (default) puts the waist on the source
            plane, as a cleaved fibre facet held there.
        span: extent (um) of the source plane along its two transverse axes in x, y, z order
            (e.g. (x span, y span) for z injection; one value in a 2-D run). None: the whole
            simulation region. The beam is truncated to it, so keep it >= ~3 w0.
    """

    center: Tuple[float, float, float]
    waist_radius: float
    angle_theta: float = 0.0
    angle_phi: float = 0.0
    polarization_angle: float = 0.0
    injection_axis: str = "z"
    direction: str = "backward"
    distance_from_waist: float = 0.0
    span: Optional[Tuple[float, ...]] = None

    kind = "gaussian"

    def __post_init__(self):
        object.__setattr__(self, "center", _center(self.center))
        _axis_direction(self.injection_axis, self.direction)
        _angles(self.angle_theta, self.angle_phi, self.polarization_angle)
        _finite("waist_radius / distance_from_waist", self.waist_radius, self.distance_from_waist)
        if self.waist_radius <= 0:
            raise ValueError(f"waist_radius must be > 0 um, got {self.waist_radius}")
        if self.span is not None:
            span = tuple(float(v) for v in self.span)
            if len(span) not in (1, 2) or not all(math.isfinite(v) and v > 0 for v in span):
                raise ValueError(f"span must be one or two positive lengths (um), got {self.span!r}")
            object.__setattr__(self, "span", span)


@dataclass(frozen=True)
class DipoleSource(_Source):
    """A point dipole at `center`.

    Args:
        center: (x, y, z) position (um).
        dipole_type: "electric" or "magnetic".
        theta, phi: orientation of the dipole moment (degrees): theta from +z, phi from +x in
            the x-y plane (theta = 90, phi = 90: along y).
    """

    center: Tuple[float, float, float]
    dipole_type: str = "electric"
    theta: float = 0.0
    phi: float = 0.0

    kind = "dipole"

    def __post_init__(self):
        object.__setattr__(self, "center", _center(self.center))
        if self.dipole_type not in ("electric", "magnetic"):
            raise ValueError(f"dipole_type must be 'electric' or 'magnetic', got {self.dipole_type!r}")
        _finite("theta / phi", self.theta, self.phi)


@dataclass(frozen=True)
class TFSFSource(_Source):
    """A plane wave inside a total-field / scattered-field box: inside the box the total field,
    outside it only what the structure scatters (scattering / extinction cross-sections).

    Args:
        center: (x, y, z) of the box centre (um).
        size: (x, y, z) box extent (um); the z entry is ignored in a 2-D run.
        angle_theta, angle_phi, polarization_angle, injection_axis, direction: as `GaussianBeam`.
    """

    center: Tuple[float, float, float]
    size: Tuple[float, float, float]
    angle_theta: float = 0.0
    angle_phi: float = 0.0
    polarization_angle: float = 0.0
    injection_axis: str = "z"
    direction: str = "backward"

    kind = "tfsf"

    def __post_init__(self):
        object.__setattr__(self, "center", _center(self.center))
        size = tuple(float(v) for v in self.size)
        if len(size) != 3 or not all(math.isfinite(v) and v > 0 for v in size):
            raise ValueError(f"size must be three positive lengths (um), got {self.size!r}")
        object.__setattr__(self, "size", size)
        _axis_direction(self.injection_axis, self.direction)
        _angles(self.angle_theta, self.angle_phi, self.polarization_angle)


SOURCE_TYPES = (GaussianBeam, DipoleSource, TFSFSource)
