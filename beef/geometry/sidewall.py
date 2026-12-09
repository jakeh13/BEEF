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
"""
from __future__ import annotations

import contextlib
import math
from typing import Any, List, NamedTuple, Sequence, Tuple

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
    and z1, walls at ``sidewall_angle`` (deg, 90 vertical) about ``reference_plane``."""
    layer: Tuple[int, int]
    z0: float
    z1: float
    eps: Any
    sidewall_angle: float = VERTICAL
    reference_plane: str = "bottom"

    @property
    def vertical(self) -> bool:
        return is_vertical(self.sidewall_angle)


def as_extrusion(e) -> Extrusion:
    """An ``fdtdx_layers`` extrusion entry as an :class:`Extrusion`.

    Accepts the original 4-tuple ``(layer, z0, z1, eps)`` (vertical), the 5- or 6-tuple
    ``(..., sidewall_angle[, reference_plane])``, or an Extrusion."""
    e = tuple(e)
    if len(e) not in (4, 5, 6):
        raise ValueError(f"extrusion {e!r}: expected (layer, z0, z1, eps[, sidewall_angle"
                         "[, reference_plane]])")
    ext = Extrusion(*e)
    check_sidewall(ext.sidewall_angle, ext.reference_plane)
    return Extrusion(tuple(ext.layer), ext.z0, ext.z1, ext.eps, float(ext.sidewall_angle),
                     ext.reference_plane)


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
    """True when a plain or layered (``fdtdx_layers``) stack has any non-vertical wall."""
    fn = getattr(material_stack, "fdtdx_layers", None)
    if fn is not None:
        return any(not as_extrusion(e).vertical for e in fn(float(wavelength)).get("extrusions", []))
    return not is_vertical(getattr(material_stack, "sidewall_angle", VERTICAL))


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
                          reference_plane: str) -> List[np.ndarray]:
    """Trapezoids (lateral, vertical) of the slanted extrusion of `poly` cut at GDS-x = x.

    The bottom and top outlines come from :func:`outline_at` (the shared offset); a planar
    wall joins them linearly, so pairing the bottom and top cut intervals is exact. Raises
    NotImplementedError if the cut's topology changes with height (intervals merge or vanish
    between z0 and z1)."""
    lo = _cut_intervals(outline_at([poly], z0, z0, z1, angle, reference_plane), x)
    hi = _cut_intervals(outline_at([poly], z1, z0, z1, angle, reference_plane), x)
    if not lo and not hi:
        return []
    if len(lo) != len(hi):
        raise NotImplementedError(
            f"slanted extrusion cut at x={x:g}: {len(lo)} interval(s) at the bottom face, "
            f"{len(hi)} at the top (the cross-section's topology changes with height); move "
            "the cut or use a vertical wall")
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

        def _project(self, z: float):
            if self.axis != "y":
                raise NotImplementedError("SlantedPrism supports axis='y' (meow's vertical) only")
            return [Polygon2D(poly=t) for t in slanted_cross_section(
                self.poly, float(z), self.h_min, self.h_max, self.sidewall_angle,
                self.reference_plane)]

        def _lumadd(self, sim, material_name, mesh_order, unit=1e-6, xyz="yzx"):
            """Lumerical (FDE modes): z slices of offset polygons, LUMERICAL_FDE_SLICE thick
            at most, each a vertical meow Prism added by meow's own _lumadd."""
            for za, zb, off in wall_slices(self.h_min, self.h_max, self.sidewall_angle,
                                           self.reference_plane, LUMERICAL_FDE_SLICE):
                for q in outline_polys(self.poly, off):
                    Prism(poly=np.asarray(q, float), h_min=za, h_max=zb, axis=self.axis)._lumadd(
                        sim, material_name, mesh_order, unit, xyz)

        def _trimesh(self, *args, **kwargs):
            raise NotImplementedError("SlantedPrism has no trimesh view")

    class SlantedGdsExtrusionRule(GdsExtrusionRule):
        """GdsExtrusionRule whose walls are at `sidewall_angle` about `reference_plane`."""
        sidewall_angle: float = Field(default=VERTICAL, description="deg, 90 vertical")
        reference_plane: str = Field(default="bottom", description="bottom | top | middle")

        def __call__(self, poly) -> Structure3D:
            if self.buffer:
                raise NotImplementedError("SlantedGdsExtrusionRule: buffer is not supported")
            check_sidewall(self.sidewall_angle, self.reference_plane)
            bottom_polygons([np.asarray(poly)], self.h_min, self.h_max, self.sidewall_angle,
                            self.reference_plane)          # raises if the top face closes
            return Structure3D(
                material=self.material,
                geometry=SlantedPrism(poly=np.asarray(poly, float), h_min=self.h_min,
                                      h_max=self.h_max, axis="y",
                                      sidewall_angle=self.sidewall_angle,
                                      reference_plane=self.reference_plane),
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
    sidewall_angle, reference_plane)."""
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
                reference_plane: str = "bottom"):
    """MEEP prisms shifted by (-dx, -dy), with angled walls when `sidewall_angle` != 90.

    The geometry builders give vertical prisms whose vertices are the bottom face at
    z0 = -h/2; a slanted wall replaces them by the shared bottom outline and MEEP's tilt.
    Vertical input is rebuilt exactly as before (vertex for vertex), keeping any angle a
    prism already carries."""
    import meep as mp
    out = []
    vertical = is_vertical(sidewall_angle)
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
                f"sidewall_angle={sidewall_angle} deg needs a 3-D run (three_d=True): a 2-D "
                "(infinitely extruded) core has no wall to tilt")
        if getattr(p, "sidewall_angle", 0):
            raise ValueError("prism already carries a sidewall angle")
        z0, z1 = z_base, z_base + p.height
        for b in bottom_polygons([verts], z0, z1, sidewall_angle, reference_plane):
            out.append(mp.Prism(vertices=[mp.Vector3(x, y, z0) for x, y in b], height=p.height,
                                material=p.material, sidewall_angle=tilt_radians(sidewall_angle)))
    return out
