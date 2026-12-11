# Geometry and materials

Every geometry implements the same section interface:

| Method | Used by |
|---|---|
| `section_prisms(x0, x1, ...)` | MEEP: the extruded prisms of a section |
| `section_gds(x0, x1, ...)` | EME and FDTDX: the section's polygons per GDS layer |
| `width_at(x)`, `center_at(x)` | port and aperture placement, and cut checks |

That shared interface is what lets any device go into a hybrid cascade.

| Class | Device |
|---|---|
| `MMI`, `MMIPort` | N×M multimode interference splitters / combiners, per-port taper specs; `input_idx` / `output_idx` select one port |
| `DirectionalCoupler` | two-waveguide coupler with S-bend I/O |
| `BendGeometry` | 90° bend, for non-collinear FDTD I/O |
| `Taper`, `SBend`, `UniformCrossSection` | building blocks |
| `CompoundGeometry`, `WaveguideRun` | several geometries concatenated into one cascade |
| `GdsGeometry` | a device imported from GDS (any layers; `access_extension` for bare devices) |
| `RingResonatorCouplerSection`, `RingResonatorBendSection` | ring-resonator primitives |

## Material stacks

`MaterialStack` describes the core, cladding and thicknesses, with Sellmeier models
(`core_kind` / `clad_kind`) for Si (`"si"`, Salzberg), SiO2 (`"sio2"`, Malitson), Si3N4
(`"si3n4"`, Luke) and congruent LiNbO3 (`"ln_e"` / `"ln_o"`, Zelmon; extraordinary and ordinary
index); `"air"` is accepted as a `RibStack` cover. `dispersive=True` is the `MaterialStack`
default. Prebuilt: `SOI_160`, `SOI_220` (Si/SiO2), `SIN_300` (300 nm Si3N4), `TFLN_600`
(600 nm LiNbO3 strip, isotropic n_e, non-dispersive) and `LNOI_RIB` (below).

For processes with several layers at different heights, subclass `MaterialStack`:
- `extrusion_rules_at(wl)` adds a meow extrusion rule per GDS layer;
- `fdtdx_layers(wl)` gives the layer table that FDTDX, Lumerical and Tidy3D draw;
- `cache_key()` lets the cache tell stacks apart.

MEEP draws the layer table only for stacks that set `meep_layers = True` (as `RibStack` does), and
then only the core layer (2, 0) as extrusions; other layered stacks place each layer at its own
height through the geometry's own MEEP prisms. See [FDTD with MEEP](fdtd.md#materials-and-walls)
and [FDTD on GPU](fdtdx.md).

`RibStack` is a ready-made layered stack: a partially etched film (slab of the core material
everywhere, the drawn polygons as ridges etched `etch_depth` into it) on `clad_kind` under
`cover_kind`. `LNOI_RIB` is the LNO PDK rib (600 nm LiNbO3 with isotropic n_e, 400 nm etch,
SiO2 BOX, air cover; vertical walls unless you pass `sidewall_angle`). Unlike `MaterialStack`,
`RibStack` defaults to `reference_plane="top"` and `dispersive=False`. MEEP, FDTDX, Lumerical,
Tidy3D and meow EME draw it.

### Diagonal anisotropy

`core_kind` may be three Sellmeier kinds, the core's permittivity along device x (propagation),
y (in-plane) and z (surface normal) (BEEF #29). `lithium_niobate_axes(cut, propagation)` gives
them for LiNbO3, e.g. x-cut propagating along y is `("ln_o", "ln_e", "ln_o")`: TE (E along y)
sees n_e, TM n_o, so the highest-index mode can be TM-like. Select modes by polarization, not by
mode number, when comparing.

```python
from beef import MaterialStack, RibStack
from beef.materials.stack import lithium_niobate_axes

strip = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_axes("x", "y"), dispersive=False)
rib = RibStack(core_kind=lithium_niobate_axes("x", "y"), sidewall_angle=65)   # x-cut LNOI rib
```

In a `RibStack` the slab and the ridges are the same crystal; substrate and cover stay
isotropic. A layer table (`fdtdx_layers`) entry is then a `beef.materials.stack.DiagEps`
instead of a float. Isotropic triples collapse to the plain kind, and isotropic stacks keep
their cache keys; an anisotropic `MaterialStack` adds `core_axes` to its key, an anisotropic
`RibStack` records the three kinds as `core_kind`.

| solver | diagonal core |
|---|---|
| meow EME, tidy3d mode solver | plain, angled and rib stacks (per-axis cross-section) |
| MEEP `FDTDSolver` | `mp.Medium(epsilon_diag=...)`: plain, angled and rib stacks |
| `LumericalFDTDSolver` | (n,k) material with diagonal anisotropy: plain, angled and layered stacks |
| `FDTDXSolver` | (eps_x, eps_y, eps_z) material: plain, angled and layered stacks; not with `subpixel_smoothing` (fdtdx#400) |
| `Tidy3DFDTDSolver` | `td.AnisotropicMedium`: plain, angled and layered stacks |
| meow with MEEP / Lumerical modes, Lumerical EME / FDE | refused |

Anisotropic media are non-dispersive (frozen at the band centre) in every FDTD solver;
`dispersive=True` refuses.

## Angled, slanted and blazed walls

`MaterialStack(sidewall_angle=..., reference_plane=...)` gives a **symmetric etch**: every wall
of the core stands at `sidewall_angle` degrees from the substrate (90 vertical, below 90 the core
narrows going up), and the drawn (GDS) polygon is the true outline at `reference_plane`
(`"bottom"`, `"top"` or `"middle"`). MEEP and Tidy3D draw it natively, meow EME as exact
trapezoids, FDTDX and Lumerical as one z slice per cell (`beef/geometry/sidewall.py`).

A **lean** (BEEF #28) shears the cross-section along one in-plane direction instead, as in
slanted and blazed gratings. Pass a `beef.WallProfile` as `wall_profile`:

```python
from beef import MaterialStack, WallProfile

# both walls parallel, tilted 15 deg toward +y; the drawn polygon is the mask (top face)
slanted = MaterialStack(wg_height=0.22, sz=2.0, wall_profile=WallProfile.slanted(15, lean_direction=90))
# +y wall vertical, -y wall at 70 deg (the core leans toward +y)
blazed = MaterialStack(wg_height=0.22, sz=2.0, wall_profile=WallProfile.blazed(70, lean_direction=90))
# any pair: the wall facing +lean_direction at 80 deg, the opposite one at 60 deg
general = WallProfile.from_wall_angles(80, 60, lean_direction=0)
```

The model: at height z the outline is the drawn polygon offset by
`-(z - z_ref) / tan(sidewall_angle)` (the symmetric etch), then translated by
`(z - z_ref) * tan(lean)` along `lean_direction` (degrees in the device x-y plane: 0 = +x, the
propagation axis; 90 = +y). The wall facing +`lean_direction` therefore stands at
`acot(cot(sidewall_angle) - tan(lean))`, the opposite one at
`acot(cot(sidewall_angle) + tan(lean))`, and walls parallel to the lean at `sidewall_angle`
(`WallProfile.front_angle` / `back_angle`). The constructors default to `reference_plane="top"`,
so the mask stays the top face; the drawn polygon is the outline at the reference plane for every
profile.

| Engine | Leaning wall drawn as |
|---|---|
| MEEP (`FDTDSolver`) | vertical prisms, one per z cell, each the outline at its mid-height (`mp.Prism` cannot shear); needs `eps_averaging=False` |
| FDTDX | z slices (one per cell, z grid aligned to the slice faces), each offset and translated |
| Lumerical FDTD / EME | z slices, one per cell (FDE mode solves: 10 nm) |
| Tidy3D | one exact sheared solid (`TriangleMesh`, needs `trimesh`) per joined outline (`PolySlab.sidewall_angle` tilts every wall alike) |
| meow EME | exact parallelograms / trapezoids per cross-section |

MEEP's subpixel averaging resolves the stacked slice prisms wrongly: a strip leaning 15 deg along
x, whose cross-section is exactly the vertical strip's, read n_eff 0.011 (res 30) and 0.026
(res 40) high. `FDTDSolver` therefore raises for a lean unless `eps_averaging=False`, which draws
the slices exactly (and the vertical strip's staircase). Tidy3D's leaning walls are checked
geometrically (cuts at the bottom, middle and top); an FDTD comparison needs FlexCredits.

Unsupported combinations raise: a lean in 2-D (`three_d=False`), `geometry_mode="materialgrid"`,
MEEP with `eps_averaging=True`, a Tidy3D wall that collapses within the layer,
a y mirror (`y_symmetry`, MEEP `eig_parity` with a Y parity) with a lean that has a y
component, a z mirror with any lean, a Tidy3D outline with holes, and a meow cut where a corner
of the leaning outline moves through the cross-section (the cut is then not a trapezoid; move
it). With `wall_profile=None` (the default) or a profile without a lean, geometry and cache keys
are those of the symmetric etch, bit for bit; a lean adds `wall_lean`, `lean_direction` and a
geometry version to the stack's cache key.

A layered stack (`fdtdx_layers`) can lean any extrusion: the entry
`(layer, z0, z1, eps, sidewall_angle, reference_plane, lean, lean_direction)` or
`(layer, z0, z1, eps, WallProfile)`. `RibStack(wall_profile=...)` leans its ridges.

to-tools-beef's `sidewall="slanted"` with angle θ along `slant_axis` is
`WallProfile.slanted(90 - θ, 0 or 90)`; its `sidewall="blazed"` is `WallProfile.blazed(θ, 0 or 90)`
(the reference plane is the design region's mid-height there; use `reference_plane="middle"` for
the design, `"top"` for the mask).
