# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Angled (etched) sidewalls: one geometry routine shared by every solver.

Convention (BEEF, foundry style)
--------------------------------
``sidewall_angle`` is the angle in degrees between the wall and the substrate plane: 90 is a
vertical wall (the default everywhere), below 90 the extrusion narrows going up (an etched
ridge), above 90 it widens (re-entrant). ``reference_plane`` ("bottom" | "top" | "middle")
says at which height the drawn (GDS) polygon is the true outline; foundries quote the bottom
width, so "bottom" is the default.

At height ``z`` an extrusion over ``[z0, z1]`` therefore has the outline of the drawn polygon
offset by ``-(z - z_ref) / tan(angle)`` (negative = inset), as an offset curve, not a vertex
shift, so every solver draws the same shape.

Engine conventions (measured 2026-12-07 on a 0.5 um x 0.22 um strip, tilt 25 deg):
* MEEP ``mp.Prism(sidewall_angle=)``: radians of tilt from vertical, positive = narrower top;
  the vertices are the bottom face. BEEF passes ``radians(90 - angle)`` and the bottom outline.
* Tidy3D ``td.PolySlab(sidewall_angle=, reference_plane=)``: radians of tilt from vertical,
  positive = narrower top, outline at ``reference_plane`` ("bottom" | "middle" | "top", the
  same names). BEEF passes ``radians(90 - angle)`` and its own reference plane unchanged.
* meow (EME cross-sections): :class:`SlantedGdsExtrusionRule` / :class:`SlantedPrism` below
  cut the bottom and top outlines at the cross-section and join them, which is exact in 2-D
  for planar walls (MPB and tidy3d mode backends). The Lumerical FDE backend gets z slices.
* FDTDX and Lumerical (FDTD, EME): no native slant; :func:`wall_slices` gives one z slice
  per cell, each the drawn polygons offset to the wall at the slice's mid-height.

Directional walls: slanted and blazed profiles (BEEF #28)
--------------------------------------------------------
A symmetric etch tilts every wall by the same angle. A *lean* adds a shear: the outline at
height z is also translated by ``(z - z_ref) * tan(lean)`` along ``lean_direction`` (deg in
the device x-y plane, 0 = +x, 90 = +y), so the top of the extrusion moves toward
``lean_direction`` for ``lean > 0``. :class:`WallProfile` holds both parts:

* outline(z) = drawn polygons offset by ``-(z - z_ref) / tan(sidewall_angle)`` (the
  symmetric etch, as above), then translated by ``(z - z_ref) * tan(lean) * u``;
* a wall whose outward normal is n moves by ``(z - z_ref) * (-cot(sidewall_angle) +
  tan(lean) * (n . u))``: the wall facing +u (the "front") stands at
  ``acot(cot(sidewall_angle) - tan(lean))``, the one facing -u (the "back") at
  ``acot(cot(sidewall_angle) + tan(lean))``, walls parallel to u at ``sidewall_angle``.

:meth:`WallProfile.slanted` (both walls parallel, front 90 + lean, back 90 - lean),
:meth:`WallProfile.blazed` (front vertical, back at an angle) and
:meth:`WallProfile.from_wall_angles` (any front / back pair) build it. The drawn polygon stays
the true outline at ``reference_plane`` for every profile (a "top" mask is the top face).
MEEP, Tidy3D, FDTDX and Lumerical draw a leaning wall as z slices (:func:`profile_slices`),
meow EME cross-sections as exact parallelograms / trapezoids. With ``lean == 0`` every
routine here is unchanged, call for call.
"""
from __future__ import annotations

import contextlib
import math
from typing import Any, List, NamedTuple, Optional, Sequence, Tuple

import numpy as np

REFERENCE_PLANES = ("bottom", "top", "middle")
VERTICAL = 90.0

#: gdstk miter limit for wall offsets: high, so a slanted corner moves like each wall
#: does (an edge shift, as MEEP and Tidy3D draw it) instead of being bevelled.
_MITER_LIMIT = 1e3
_PRECISION = 1e-6     # um (1 pm): far below any mesh


def check_sidewall(angle: float, reference_plane: str) -> Tuple[float, str]:
    """Validated ``(angle, reference_plane)``; raises ValueError on a bad value."""
    angle = float(angle)
    if not (0.0 < angle < 180.0) or not math.isfinite(angle):
        raise ValueError(f"sidewall_angle={angle!r} deg must be in (0, 180); 90 is vertical")
    if reference_plane not in REFERENCE_PLANES:
        raise ValueError(f"reference_plane={reference_plane!r}, expected one of {REFERENCE_PLANES}")
    return angle, reference_plane


def is_vertical(angle: float) -> bool:
    return abs(float(angle) - VERTICAL) < 1e-12


def tilt_radians(angle: float) -> float:
    """MEEP / Tidy3D ``sidewall_angle``: tilt from vertical, positive = narrower top."""
    return math.radians(VERTICAL - float(angle))


def reference_z(z0: float, z1: float, reference_plane: str) -> float:
    return {"bottom": z0, "top": z1, "middle": 0.5 * (z0 + z1)}[reference_plane]


def offset_at(z: float, z0: float, z1: float, angle: float, reference_plane: str) -> float:
    """Outline offset (um, positive = grown) at height z of a wall at `angle`."""
    if is_vertical(angle):
        return 0.0
    return -(float(z) - reference_z(z0, z1, reference_plane)) / math.tan(math.radians(angle))


def offset_polygons(polygons: Sequence[Sequence[Tuple[float, float]]], distance: float,
                    *, join_first: bool = False
                    ) -> List[List[Tuple[float, float]]]:
    """Polygons offset by `distance` (um, positive = grow), miter joins.

    The one offset routine every solver uses. Polygons are offset together, so neighbours
    that touch after growing merge (as the etched solid does); an inset can split or remove
    a polygon. Use ``join_first`` to remove internal edges before offsetting touching
    outlines. ``distance == 0`` returns the input unchanged (vertex for vertex)."""
    polys = [list(map(lambda q: (float(q[0]), float(q[1])), p)) for p in polygons]
    if distance == 0.0 or not polys:
        return polys
    import gdstk
    out = gdstk.offset([gdstk.Polygon(p) for p in polys], float(distance), join="miter",
                       tolerance=_MITER_LIMIT, precision=_PRECISION, use_union=join_first)
    return [list(map(tuple, g.points)) for g in out]


def outline_at(polygons, z: float, z0: float, z1: float, angle: float, reference_plane: str):
    """The extrusion's outline polygons at height z (drawn polygons are at reference_plane)."""
    return offset_polygons(polygons, offset_at(z, z0, z1, angle, reference_plane))


def bottom_polygons(polygons, z0: float, z1: float, angle: float, reference_plane: str):
    """The outline at the extrusion's bottom face, checked to survive to the top face.

    Raises ValueError if the wall inset makes a polygon vanish before the top (MEEP and
    Tidy3D would then build a self-intersecting solid)."""
    bottom = outline_at(polygons, z0, z0, z1, angle, reference_plane)
    if not is_vertical(angle):
        for p in polygons:
            top = outline_at([p], z1, z0, z1, angle, reference_plane)
            if not top:
                raise ValueError(
                    f"sidewall_angle={angle} deg over {z1 - z0:g} um closes polygon "
                    f"(bbox {np.min(p, 0).round(4).tolist()}..{np.max(p, 0).round(4).tolist()}) "
                    "before its top face; the feature is narrower than the wall inset")
    return bottom


class Extrusion(NamedTuple):
    """One extrusion of a layered stack: ``layer``'s polygons filled with ``eps`` between z0
    and z1, walls at ``sidewall_angle`` (deg, 90 vertical) about ``reference_plane``, leaning
    ``lean`` deg toward ``lean_direction`` (deg, device x-y plane; :class:`WallProfile`)."""
    layer: Tuple[int, int]
    z0: float
    z1: float
    eps: Any
    sidewall_angle: float = VERTICAL
    reference_plane: str = "bottom"
    lean: float = 0.0
    lean_direction: float = 0.0

    @property
    def vertical(self) -> bool:
        return is_vertical(self.sidewall_angle) and self.lean == 0.0

    @property
    def profile(self) -> "WallProfile":
        return WallProfile(self.sidewall_angle, self.reference_plane, self.lean, self.lean_direction)


def as_extrusion(e) -> Extrusion:
    """An ``fdtdx_layers`` extrusion entry as an :class:`Extrusion`.

    Accepts the original 4-tuple ``(layer, z0, z1, eps)`` (vertical), the 5- to 8-tuple
    ``(..., sidewall_angle[, reference_plane[, lean[, lean_direction]]])``, the 5-tuple
    ``(layer, z0, z1, eps, WallProfile)``, or an Extrusion."""
    e = tuple(e)
    if len(e) == 5 and isinstance(e[4], WallProfile):
        w = e[4]
        e = e[:4] + (w.sidewall_angle, w.reference_plane, w.lean, w.lean_direction)
    if len(e) not in (4, 5, 6, 7, 8):
        raise ValueError(f"extrusion {e!r}: expected (layer, z0, z1, eps[, sidewall_angle"
                         "[, reference_plane[, lean[, lean_direction]]]]) or (layer, z0, z1, eps, "
                         "WallProfile)")
    ext = Extrusion(*e)
    check_sidewall(ext.sidewall_angle, ext.reference_plane)
    lean, direction = check_lean(ext.lean, ext.lean_direction)
    return Extrusion(tuple(ext.layer), ext.z0, ext.z1, ext.eps, float(ext.sidewall_angle),
                     ext.reference_plane, lean, direction)


def wall_slices(z0: float, z1: float, angle: float, reference_plane: str, dz: float):
    """[(za, zb, offset_um)]: a slanted extrusion as ``round((z1 - z0) / dz)`` (>= 1) equal z
    slices, each to be filled with the drawn polygons offset by `offset_um` (the wall's
    outline at the slice's mid-height). The staircase FDTDX and Lumerical draw; with one
    slice per z cell it is what their grids resolve anyway."""
    n = max(1, int(round((z1 - z0) / float(dz))))
    t = (z1 - z0) / n
    return [(z0 + k * t, z0 + (k + 1) * t,
             offset_at(z0 + (k + 0.5) * t, z0, z1, angle, reference_plane)) for k in range(n)]


def stack_has_slanted_walls(material_stack, wavelength: float = 1.55) -> bool:
    """True when a plain or layered (``fdtdx_layers``) stack has any non-vertical wall
    (a symmetric angle or a lean)."""
    fn = getattr(material_stack, "fdtdx_layers", None)
    if fn is not None:
        return any(not as_extrusion(e).vertical for e in fn(float(wavelength)).get("extrusions", []))
    return not stack_wall_profile(material_stack).vertical


def stack_has_leaning_walls(material_stack, wavelength: float = 1.55) -> bool:
    """True when a plain or layered stack has any leaning (slanted / blazed) wall."""
    fn = getattr(material_stack, "fdtdx_layers", None)
    if fn is not None:
        return any(as_extrusion(e).lean != 0.0 for e in fn(float(wavelength)).get("extrusions", []))
    return stack_wall_profile(material_stack).lean != 0.0


def stack_lean_vectors(material_stack, wavelength: float = 1.55) -> List[Tuple[float, float]]:
    """Every leaning wall's shear (tan(lean) * u) in a plain or layered stack."""
    fn = getattr(material_stack, "fdtdx_layers", None)
    profiles = ([as_extrusion(e).profile for e in fn(float(wavelength)).get("extrusions", [])]
                if fn is not None else [stack_wall_profile(material_stack)])
    return [p.shear for p in profiles if p.lean != 0.0]


def check_lean_symmetry(material_stack, *, y: bool = False, z: bool = False, where: str = "",
                        wavelength: float = 1.55) -> None:
    """Raise ValueError when a mirror plane normal to y (``y``) or z (``z``) is requested on a
    stack whose walls lean: a lean with a y component breaks the y mirror; any lean (like any
    angled wall) breaks the z mirror. Also when a rotated crystal core's off-diagonal
    permittivity breaks it (`MaterialStack.check_tensor_symmetry`, BEEF #30)."""
    if not (y or z):
        return
    check = getattr(material_stack, "check_tensor_symmetry", None)
    if check is not None:
        check(y=y, z=z, where=where, wavelength=wavelength)
    shears = stack_lean_vectors(material_stack, wavelength)
    if y and any(abs(sy) > 1e-12 for _, sy in shears):
        raise ValueError(f"{where}: y symmetry with walls leaning along y (wall_profile lean_direction "
                         "not 0 / 180 deg) is not a mirror symmetry of the device; drop the y symmetry")
    if z and shears:
        raise ValueError(f"{where}: z symmetry with leaning walls (wall_profile lean != 0) is not a "
                         "mirror symmetry of the device; drop the z symmetry")


def resolve_wall_profile(sidewall_angle: float = VERTICAL, reference_plane: str = "bottom",
                         wall_profile=None) -> "WallProfile":
    """A stack's validated :class:`WallProfile` from its ``sidewall_angle`` /
    ``reference_plane`` arguments and an optional ``wall_profile`` (which wins; the two
    scalars must then be left at their defaults or agree with it)."""
    angle, ref = check_sidewall(sidewall_angle, reference_plane)
    if wall_profile is None:
        return WallProfile(angle, ref)
    if not isinstance(wall_profile, WallProfile):
        raise TypeError(f"wall_profile must be a beef.WallProfile, got {type(wall_profile).__name__}")
    w = WallProfile.make(*wall_profile)
    if not is_vertical(angle) and not math.isclose(angle, w.sidewall_angle, abs_tol=1e-12):
        raise ValueError(f"sidewall_angle={angle} disagrees with wall_profile.sidewall_angle="
                         f"{w.sidewall_angle}; pass one of them")
    return w


def stack_wall_profile(material_stack) -> "WallProfile":
    """A plain stack's :class:`WallProfile`: its ``wall_profile`` attribute, else one built from
    ``sidewall_angle`` / ``reference_plane`` (duck-typed stacks without a lean)."""
    w = getattr(material_stack, "wall_profile", None)
    if isinstance(w, WallProfile):
        return w
    return WallProfile(float(getattr(material_stack, "sidewall_angle", VERTICAL)),
                       getattr(material_stack, "reference_plane", "bottom"))


# ----------------------------------------------------------------------------------------
# Directional walls (BEEF #28): WallProfile = symmetric etch + lean (shear)
# ----------------------------------------------------------------------------------------
def check_lean(lean: float, lean_direction: float) -> Tuple[float, float]:
    """Validated ``(lean, lean_direction)``; the direction is reduced to [0, 360)."""
    lean, direction = float(lean), float(lean_direction)
    if not math.isfinite(lean) or not abs(lean) < 90.0:
        raise ValueError(f"lean={lean!r} deg must be in (-90, 90); 0 is no lean")
    if not math.isfinite(direction):
        raise ValueError(f"lean_direction={lean_direction!r} deg must be finite")
    direction = direction % 360.0
    return lean, (0.0 if direction == 360.0 else direction)


def _cot_deg(angle: float) -> float:
    return 0.0 if is_vertical(angle) else 1.0 / math.tan(math.radians(angle))


def _acot_deg(c: float) -> float:
    """Wall angle (deg, in (0, 180)) whose cotangent is c."""
    return VERTICAL if c == 0.0 else math.degrees(math.atan2(1.0, c))


class WallProfile(NamedTuple):
    """The wall profile of one extrusion: a symmetric etch plus a lean (BEEF #28).

    * ``sidewall_angle``: deg between the walls and the substrate (90 vertical, < 90 the
      extrusion narrows going up) for the symmetric part, as ``MaterialStack``.
    * ``reference_plane``: "bottom" | "top" | "middle", where the drawn polygon is the
      true outline (for every profile; a "top" mask is the extrusion's top face).
    * ``lean``: deg from vertical of the shear; the outline at height z is translated by
      ``(z - z_ref) * tan(lean)`` along ``lean_direction`` (> 0: the top moves that way).
    * ``lean_direction``: deg in the device x-y plane, 0 = +x (propagation), 90 = +y.

    Build one with :meth:`symmetric`, :meth:`slanted`, :meth:`blazed` or
    :meth:`from_wall_angles`; :attr:`front_angle` / :attr:`back_angle` give the walls facing
    +/- ``lean_direction``. Walls parallel to the lean direction stand at
    ``sidewall_angle`` (the mean of front and back in cotangent)."""
    sidewall_angle: float = VERTICAL
    reference_plane: str = "bottom"
    lean: float = 0.0
    lean_direction: float = 0.0

    # constructors ------------------------------------------------------------------------
    @classmethod
    def make(cls, sidewall_angle: float = VERTICAL, reference_plane: str = "bottom",
             lean: float = 0.0, lean_direction: float = 0.0) -> "WallProfile":
        """Validated profile (ValueError on a bad value)."""
        angle, ref = check_sidewall(sidewall_angle, reference_plane)
        lean, direction = check_lean(lean, lean_direction)
        return cls(angle, ref, lean, direction)

    @classmethod
    def symmetric(cls, sidewall_angle: float, reference_plane: str = "bottom") -> "WallProfile":
        """Today's etch: every wall at `sidewall_angle`."""
        return cls.make(sidewall_angle, reference_plane)

    @classmethod
    def slanted(cls, lean: float, lean_direction: float = 0.0,
                reference_plane: str = "top") -> "WallProfile":
        """Slanted (sheared) profile: both walls parallel, tilted `lean` deg from vertical
        toward `lean_direction` (front wall at 90 + lean, back wall at 90 - lean). Default
        reference "top": the drawn polygon is the mask at the top face."""
        return cls.make(VERTICAL, reference_plane, lean, lean_direction)

    @classmethod
    def from_wall_angles(cls, front_angle: float, back_angle: float, lean_direction: float = 0.0,
                         reference_plane: str = "top") -> "WallProfile":
        """The profile whose wall facing +`lean_direction` (front) stands at `front_angle`
        and the one facing -`lean_direction` (back) at `back_angle` (deg from the substrate,
        90 vertical, each in (0, 180))."""
        check_sidewall(front_angle, reference_plane)
        check_sidewall(back_angle, reference_plane)
        cf, cb = _cot_deg(front_angle), _cot_deg(back_angle)
        c, s = 0.5 * (cf + cb), 0.5 * (cb - cf)
        return cls.make(_acot_deg(c), reference_plane, 0.0 if s == 0.0 else math.degrees(math.atan(s)),
                        lean_direction)

    @classmethod
    def blazed(cls, angle: float, lean_direction: float = 0.0,
               reference_plane: str = "top") -> "WallProfile":
        """Blazed profile: the wall facing +`lean_direction` vertical, the opposite wall at
        `angle` (deg from the substrate; < 90 the extrusion leans toward `lean_direction`).
        As to-tools-beef's ``sidewall="blazed"`` with ``slant_axis`` along `lean_direction`."""
        return cls.from_wall_angles(VERTICAL, angle, lean_direction, reference_plane)

    # properties --------------------------------------------------------------------------
    @property
    def vertical(self) -> bool:
        return is_vertical(self.sidewall_angle) and self.lean == 0.0

    @property
    def leaning(self) -> bool:
        return self.lean != 0.0

    @property
    def shear(self) -> Tuple[float, float]:
        """(dx/dz, dy/dz) of the lean: tan(lean) * (cos, sin)(lean_direction); (0, 0) without."""
        if self.lean == 0.0:
            return 0.0, 0.0
        t = math.tan(math.radians(self.lean))
        exact = {0.0: (1.0, 0.0), 90.0: (0.0, 1.0), 180.0: (-1.0, 0.0), 270.0: (0.0, -1.0)}
        c, s = exact.get(self.lean_direction % 360.0, (math.cos(math.radians(self.lean_direction)),
                                                        math.sin(math.radians(self.lean_direction))))
        return t * c, t * s

    @property
    def front_angle(self) -> float:
        """Angle (deg) of the wall facing +lean_direction."""
        return _acot_deg(_cot_deg(self.sidewall_angle) - (math.tan(math.radians(self.lean))))

    @property
    def back_angle(self) -> float:
        """Angle (deg) of the wall facing -lean_direction."""
        return _acot_deg(_cot_deg(self.sidewall_angle) + (math.tan(math.radians(self.lean))))

    @property
    def kind(self) -> str:
        """"vertical", "symmetric", "slanted" (parallel walls), "blazed" (one wall vertical)
        or "general"."""
        if self.vertical:
            return "vertical"
        if not self.leaning:
            return "symmetric"
        if is_vertical(self.sidewall_angle):
            return "slanted"
        if abs(self.front_angle - VERTICAL) < 1e-9 or abs(self.back_angle - VERTICAL) < 1e-9:
            return "blazed"
        return "general"

    def cache_key(self) -> dict:
        """The lean's cache-key entries ({} without a lean: symmetric keys are unchanged)."""
        if not self.leaning:
            return {}
        return {"wall_lean": self.lean, "lean_direction": self.lean_direction,
                "wall_profile": "lean-shear-v1"}

    # geometry ----------------------------------------------------------------------------
    def offset_at(self, z: float, z0: float, z1: float) -> float:
        """The symmetric outline offset (um, + grows) at height z."""
        return offset_at(z, z0, z1, self.sidewall_angle, self.reference_plane)

    def shift_at(self, z: float, z0: float, z1: float) -> Tuple[float, float]:
        """The lean's (dx, dy) translation (um) at height z; (0, 0) without a lean."""
        if self.lean == 0.0:
            return 0.0, 0.0
        dz = float(z) - reference_z(z0, z1, self.reference_plane)
        sx, sy = self.shear
        return dz * sx, dz * sy

    def outline_at(self, polygons, z: float, z0: float, z1: float, *, join_first: bool = False):
        """The extrusion's outline polygons at height z: the shared offset, then the lean."""
        out = offset_polygons(polygons, self.offset_at(z, z0, z1), join_first=join_first)
        return shift_polygons(out, *self.shift_at(z, z0, z1))


def shift_polygons(polygons, dx: float, dy: float):
    """Polygons translated by (dx, dy); unchanged (the same list) for (0, 0)."""
    if dx == 0.0 and dy == 0.0:
        return polygons
    return [[(float(x) + dx, float(y) + dy) for x, y in p] for p in polygons]


def profile_slices(z0: float, z1: float, profile: "WallProfile", dz: float):
    """[(za, zb, offset_um, (dx, dy))]: :func:`wall_slices` with the lean's translation at
    each slice's mid-height. Fill slice k with the polygons offset by ``offset_um`` and then
    translated by ``(dx, dy)``. Without a lean the first three entries are exactly
    :func:`wall_slices`' and the translation is (0, 0)."""
    out = []
    for za, zb, off in wall_slices(z0, z1, profile.sidewall_angle, profile.reference_plane, dz):
        out.append((za, zb, off, profile.shift_at(0.5 * (za + zb), z0, z1)))
    return out


def slice_outlines(polygons, z0: float, z1: float, profile: "WallProfile", dz: float, *,
                   join_first: bool = False):
    """[(za, zb, polygons)]: the extrusion as z slices of offset + translated outlines (the
    staircase MEEP / Tidy3D draw for a leaning wall, FDTDX / Lumerical for any angled one)."""
    return [(za, zb, shift_polygons(offset_polygons(polygons, off, join_first=join_first), dx, dy))
            for za, zb, off, (dx, dy) in profile_slices(z0, z1, profile, dz)]


def sheared_prism_mesh(ring, z0: float, z1: float, profile: "WallProfile"):
    """(vertices [N, 3], faces [M, 3]) of the exact closed solid of one simple polygon `ring`
    (the outline at the reference plane, no holes) extruded from z0 to z1 with `profile`'s
    planar walls: each vertex moves along its miter vector with the symmetric offset and
    with the lean's translation, so every wall is one plane (Tidy3D's ``TriangleMesh``).

    Raises NotImplementedError when a wall would collapse between z0 and z1 (the outline
    at either face is then not the miter-moved ring; checked against :meth:`WallProfile.outline_at`)."""
    import shapely
    try:
        import trimesh
    except ImportError as exc:
        raise ImportError("leaning walls in Tidy3D are TriangleMesh solids, which need trimesh "
                          "(pip install trimesh)") from exc

    poly = shapely.geometry.polygon.orient(shapely.Polygon(ring).simplify(0), 1.0)
    if not poly.is_valid or poly.is_empty or len(poly.interiors):
        raise NotImplementedError("sheared_prism_mesh: the outline must be one simple polygon without holes")
    pts = np.asarray(poly.exterior.coords)[:-1]
    n = len(pts)
    t_in = pts - np.roll(pts, 1, axis=0)                  # edge into vertex i
    t_out = np.roll(pts, -1, axis=0) - pts                # edge out of vertex i
    norm = lambda t: np.column_stack([t[:, 1], -t[:, 0]]) / np.linalg.norm(t, axis=1)[:, None]  # noqa: E731
    n1, n2 = norm(t_in), norm(t_out)                      # outward normals (counter-clockwise ring)
    miter = (n1 + n2) / (1.0 + np.sum(n1 * n2, axis=1))[:, None]

    def ring_at(z):
        return pts + profile.offset_at(z, z0, z1) * miter + np.asarray(profile.shift_at(z, z0, z1))

    for z in (z0, z1):
        got = shapely.Polygon(ring_at(z))
        want = shapely.unary_union([shapely.Polygon(q) for q in profile.outline_at([pts.tolist()], z, z0, z1)])
        if not got.is_valid or got.symmetric_difference(want).area > 1e-5 * want.length:   # > 10 pm
            raise NotImplementedError(
                f"leaning extrusion of the outline (bbox {pts.min(0).round(4).tolist()}.."
                f"{pts.max(0).round(4).tolist()}): a wall collapses between z = {z0:g} and {z1:g} um")
    v2, f2 = trimesh.creation.triangulate_polygon(poly)
    idx = np.array([int(np.argmin(np.sum((pts - q) ** 2, axis=1))) for q in v2])
    caps = idx[np.asarray(f2)]
    bottom, top = ring_at(z0), ring_at(z1)
    verts = np.vstack([np.column_stack([bottom, np.full(n, z0)]), np.column_stack([top, np.full(n, z1)])])
    faces = [caps[:, ::-1], caps + n]                     # bottom faces down, top faces up
    i = np.arange(n)
    j = (i + 1) % n
    faces += [np.column_stack([i, j, j + n]), np.column_stack([i, j + n, i + n])]
    return verts, np.vstack(faces)


# ----------------------------------------------------------------------------------------
# meow (EME cross-sections)
# ----------------------------------------------------------------------------------------
def _cut_intervals(polygons, x: float) -> List[Tuple[float, float]]:
    """Sorted lateral (GDS y) intervals where the vertical line GDS-x = x crosses polygons."""
    import shapely.geometry as sg
    from shapely.ops import unary_union
    shapes = unary_union([sg.Polygon(p).buffer(0) for p in polygons if len(p) >= 3])
    if shapes.is_empty:
        return []
    y_lo, y_hi = shapes.bounds[1] - 1.0, shapes.bounds[3] + 1.0
    cut = shapes.intersection(sg.LineString([(x, y_lo), (x, y_hi)]))
    parts = getattr(cut, "geoms", [cut])
    out = []
    for g in parts:
        c = np.asarray(getattr(g, "coords", []))
        if c.shape[0] >= 2 and abs(c[:, 1].max() - c[:, 1].min()) > 0:
            out.append((float(c[:, 1].min()), float(c[:, 1].max())))
    return sorted(out)


def slanted_cross_section(poly, x: float, z0: float, z1: float, angle: float,
                          reference_plane: str, lean: float = 0.0,
                          lean_direction: float = 0.0) -> List[np.ndarray]:
    """Trapezoids (lateral, vertical) of the slanted extrusion of `poly` cut at GDS-x = x.

    The bottom and top outlines come from :func:`outline_at` (the shared offset, then the
    lean's translation); a planar wall joins them linearly, so pairing the bottom and top cut
    intervals is exact. Raises NotImplementedError if the cut's topology changes with height
    (intervals merge or vanish between z0 and z1) or, with a lean, if the cut's edges do not
    move linearly with height (the cut crosses a corner that the lean moves through it)."""
    prof = WallProfile(angle, reference_plane, lean, lean_direction)
    lo = _cut_intervals(prof.outline_at([poly], z0, z0, z1), x)
    hi = _cut_intervals(prof.outline_at([poly], z1, z0, z1), x)
    if not lo and not hi:
        return []
    if len(lo) != len(hi):
        raise NotImplementedError(
            f"slanted extrusion cut at x={x:g}: {len(lo)} interval(s) at the bottom face, "
            f"{len(hi)} at the top (the cross-section's topology changes with height); move "
            "the cut or use a vertical wall")
    if prof.leaning:
        mid = _cut_intervals(prof.outline_at([poly], 0.5 * (z0 + z1), z0, z1), x)
        want = [(0.5 * (a0 + a1), 0.5 * (b0 + b1)) for (a0, b0), (a1, b1) in zip(lo, hi)]
        if len(mid) != len(want) or not np.allclose(mid, want, atol=1e-6):
            raise NotImplementedError(
                f"leaning extrusion cut at x={x:g}: the cut's edges do not move linearly with "
                "height (a corner moves through the cut as the outline leans along x), so the "
                "cross-section is not a trapezoid; move the cut away from the corner")
    return [np.array([(a0, z0), (b0, z0), (b1, z1), (a1, z1)], float)
            for (a0, b0), (a1, b1) in zip(lo, hi)]


def _meow_classes():
    """(SlantedPrism, SlantedGdsExtrusionRule), built on first use (meow imports meep)."""
    global _MEOW_CLASSES
    if _MEOW_CLASSES is not None:
        return _MEOW_CLASSES
    from pydantic import Field
    from meow.geometries import Polygon2D, Prism
    from meow.gds_structures import GdsExtrusionRule
    from meow.structures import Structure3D

    class SlantedPrism(Prism):
        """meow Prism (axis "y", meow's vertical) with angled walls: `poly` is the GDS
        outline at `reference_plane`; cross-sections are exact trapezoids."""
        sidewall_angle: float = Field(default=VERTICAL, description="deg, 90 vertical")
        reference_plane: str = Field(default="bottom", description="bottom | top | middle")
        lean: float = Field(default=0.0, description="deg from vertical (BEEF #28)")
        lean_direction: float = Field(default=0.0, description="deg, device x-y plane")

        def _profile(self):
            return WallProfile(self.sidewall_angle, self.reference_plane, self.lean, self.lean_direction)

        def _project(self, z: float):
            if self.axis != "y":
                raise NotImplementedError("SlantedPrism supports axis='y' (meow's vertical) only")
            return [Polygon2D(poly=t) for t in slanted_cross_section(
                self.poly, float(z), self.h_min, self.h_max, self.sidewall_angle,
                self.reference_plane, self.lean, self.lean_direction)]

        def _lumadd(self, sim, material_name, mesh_order, unit=1e-6, xyz="yzx"):
            """Lumerical (FDE modes): z slices of offset (and leaned) polygons,
            LUMERICAL_FDE_SLICE thick at most, each a vertical meow Prism added by meow's own
            _lumadd."""
            pts = [[tuple(map(float, q)) for q in np.asarray(self.poly)]]
            for za, zb, pl in slice_outlines(pts, self.h_min, self.h_max, self._profile(),
                                             LUMERICAL_FDE_SLICE):
                for q in pl:
                    Prism(poly=np.asarray(q, float), h_min=za, h_max=zb, axis=self.axis)._lumadd(
                        sim, material_name, mesh_order, unit, xyz)

        def _trimesh(self, *args, **kwargs):
            raise NotImplementedError("SlantedPrism has no trimesh view")

    class SlantedGdsExtrusionRule(GdsExtrusionRule):
        """GdsExtrusionRule whose walls are at `sidewall_angle` about `reference_plane`."""
        sidewall_angle: float = Field(default=VERTICAL, description="deg, 90 vertical")
        reference_plane: str = Field(default="bottom", description="bottom | top | middle")
        lean: float = Field(default=0.0, description="deg from vertical (BEEF #28)")
        lean_direction: float = Field(default=0.0, description="deg, device x-y plane")

        def __call__(self, poly) -> Structure3D:
            if self.buffer:
                raise NotImplementedError("SlantedGdsExtrusionRule: buffer is not supported")
            check_sidewall(self.sidewall_angle, self.reference_plane)
            check_lean(self.lean, self.lean_direction)
            bottom_polygons([np.asarray(poly)], self.h_min, self.h_max, self.sidewall_angle,
                            self.reference_plane)          # raises if the top face closes
            extra = ({"lean": self.lean, "lean_direction": self.lean_direction}
                     if self.lean != 0.0 else {})
            return Structure3D(
                material=self.material,
                geometry=SlantedPrism(poly=np.asarray(poly, float), h_min=self.h_min,
                                      h_max=self.h_max, axis="y",
                                      sidewall_angle=self.sidewall_angle,
                                      reference_plane=self.reference_plane, **extra),
                mesh_order=self.mesh_order)

    _MEOW_CLASSES = (SlantedPrism, SlantedGdsExtrusionRule)
    return _MEOW_CLASSES


_MEOW_CLASSES = None

#: um: thickest z slice of an angled wall in a Lumerical FDE (meow) cross-section; meow does
#: not hand _lumadd its mesh, so a fixed 10 nm (one cell at res 100) is used.
LUMERICAL_FDE_SLICE = 0.01


def outline_polys(poly, offset):
    return offset_polygons([[tuple(map(float, q)) for q in np.asarray(poly)]], offset)


@contextlib.contextmanager
def meow_meep_polygon_fix():
    """Within the block, meow's MPB mode backend draws a cross-section ``Polygon2D`` (the
    trapezoids above) as a z-centred prism through the whole cell.

    meow 0.15 ``meow.fde.meep._meep_geometry`` builds ``mp.Prism(vertices at z=0,
    height=mp.inf)``, which starts at z = 0 in its 1-um, z-periodic cell, so the polygon
    fills only half the cell (measured: a 65 deg strip's TE0 came out 1.540 against 2.235 from
    the tidy3d backend). Rectangles (every vertical-wall cross-section) are left to meow."""
    try:
        from meow.fde import meep as backend
        from meow.geometries import Polygon2D
    except ImportError:              # no MPB backend: nothing to patch
        yield
        return
    orig = backend._meep_geometry
    span = 1e3                       # um: far beyond the 1-um cell in z

    def fixed(structure, env, mp):
        g = structure.geometry
        if isinstance(g, Polygon2D):
            _n, material = backend.meep_material(structure.material, env)
            return mp.Prism(vertices=[mp.Vector3(float(x), float(y), -0.5 * span) for x, y in g.poly],
                            height=span, axis=mp.Vector3(z=1), material=material)
        return orig(structure, env, mp)

    backend._meep_geometry = fixed
    try:
        yield
    finally:
        backend._meep_geometry = orig


def slanted_extrusion_rule(**kwargs):
    """A meow extrusion rule with angled walls (kwargs as GdsExtrusionRule plus
    sidewall_angle, reference_plane, and optionally lean, lean_direction; a zero lean is
    dropped so the rule is the one built before leans existed)."""
    if kwargs.get("lean", 0.0) == 0.0:
        kwargs.pop("lean", None)
        kwargs.pop("lean_direction", None)
    return _meow_classes()[1](**kwargs)


# ----------------------------------------------------------------------------------------
# MEEP
# ----------------------------------------------------------------------------------------
def _join_slanted_prisms(prisms):
    """Prisms of one layer (same base, height and material) merged into one outline each, so a
    slanted wall is applied to the joined outline, not to every touching piece: per-piece
    walls slope back from shared edges and open a trench inside the waveguide (with
    reference_plane "bottom"; #24 for Tidy3D, #38 for Lumerical). A merged outline with holes
    keeps its original pieces (MEEP prisms have no holes) and warns."""
    import warnings

    import meep as mp
    import shapely

    groups, order = {}, []
    for p in prisms:
        if not p.vertices or getattr(p, "sidewall_angle", 0) or not math.isfinite(p.height) \
                or p.height >= 1e10:
            key = ("single", id(p))
        else:
            key = (round(p.vertices[0].z, 12), round(p.height, 12), id(p.material))
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(p)
    out = []
    for key in order:
        group = groups[key]
        if key[0] == "single" or len(group) == 1:
            out.extend(group)
            continue
        shapes = [shapely.Polygon([(v.x, v.y) for v in p.vertices]).buffer(0) for p in group]
        merged = shapely.union_all(shapes, grid_size=1e-9)
        parts = list(merged.geoms) if hasattr(merged, "geoms") else [merged]
        if any(len(part.interiors) for part in parts):
            warnings.warn("slanted MEEP prisms: joined outline has holes; drawing the touching pieces "
                          "separately (walls at their shared edges are not joined)", RuntimeWarning)
            out.extend(group)
            continue
        p0 = group[0]
        z0 = p0.vertices[0].z
        for part in parts:
            # counter-clockwise, as the builders draw them: MEEP tilts the walls by vertex order
            # without the former shared-edge corners: MEEP's tilted top face mis-handles collinear
            # (180 deg) vertices
            ring = list(shapely.geometry.polygon.orient(part.simplify(0), 1.0).exterior.coords)[:-1]
            out.append(mp.Prism(vertices=[mp.Vector3(x, y, z0) for x, y in ring], height=p0.height,
                                material=p0.material))
    return out


def meep_prisms(prisms, dx: float = 0.0, dy: float = 0.0, sidewall_angle: float = VERTICAL,
                reference_plane: str = "bottom", *, lean: float = 0.0, lean_direction: float = 0.0,
                dz: Optional[float] = None):
    """MEEP prisms shifted by (-dx, -dy), with angled walls when `sidewall_angle` != 90.

    The geometry builders give vertical prisms whose vertices are the bottom face at
    z0 = -h/2; a slanted wall replaces them by the shared bottom outline and MEEP's tilt.
    Vertical input is rebuilt exactly as before (vertex for vertex), keeping any angle a
    prism already carries.

    A lean (BEEF #28; `lean` deg toward `lean_direction`, see :class:`WallProfile`) has no
    MEEP primitive (``mp.Prism`` tilts every wall alike and refuses an axis oblique to its
    base), so each joined outline is drawn as vertical z slices about `dz` (um, e.g. one
    cell) thick, each the outline at the slice's mid-height (:func:`slice_outlines`)."""
    import meep as mp
    out = []
    profile = WallProfile.make(sidewall_angle, reference_plane, lean, lean_direction)
    vertical = is_vertical(sidewall_angle) and not profile.leaning
    if not vertical:
        prisms = _join_slanted_prisms(prisms)
    for p in prisms:
        verts = [(v.x - dx, v.y - dy) for v in p.vertices]
        z_base = p.vertices[0].z if p.vertices else 0.0
        if vertical:
            tilt = getattr(p, "sidewall_angle", 0)        # as before: no kwarg when 0
            out.append(mp.Prism(vertices=[mp.Vector3(x, y, v.z) for (x, y), v in zip(verts, p.vertices)],
                                height=p.height, material=p.material,
                                **({"sidewall_angle": tilt} if tilt else {})))
            continue
        if not math.isfinite(p.height) or p.height >= 1e10:
            raise NotImplementedError(
                f"sidewall_angle={sidewall_angle} deg / lean={lean} deg needs a 3-D run "
                "(three_d=True): a 2-D (infinitely extruded) core has no wall to tilt")
        if getattr(p, "sidewall_angle", 0):
            raise ValueError("prism already carries a sidewall angle")
        z0, z1 = z_base, z_base + p.height
        bottom = bottom_polygons([verts], z0, z1, sidewall_angle, reference_plane)
        if profile.leaning:
            if dz is None or not dz > 0:
                raise ValueError("meep_prisms: a leaning wall needs the slice thickness dz > 0")
            for za, zb, pl in slice_outlines([verts], z0, z1, profile, dz):
                for b in pl:
                    out.append(mp.Prism(vertices=[mp.Vector3(x, y, za) for x, y in b], height=zb - za,
                                        material=p.material))
            continue
        for b in bottom:
            out.append(mp.Prism(vertices=[mp.Vector3(x, y, z0) for x, y in b], height=p.height,
                                material=p.material, sidewall_angle=tilt_radians(sidewall_angle)))
    return out
