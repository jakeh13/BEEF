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

### Full permittivity tensors (rotated crystals)

When the crystal axes are not aligned with the device axes (BEEF #30), e.g. x-cut LiNbO3
propagating at an angle φ to crystal y in the film plane, or a tilted c axis, pass a
`CrystalCore` as `core_kind`: one Sellmeier kind per crystal principal axis and the rotation R
from the crystal to the device frame, so ε_dev = R diag(ε₁, ε₂, ε₃) Rᵀ.

```python
from beef import MaterialStack, RibStack
from beef.materials.stack import CrystalCore, lithium_niobate_tensor

# x-cut, propagation 30 deg from crystal y toward crystal z (device z = crystal x)
strip = MaterialStack(wg_height=0.6, sz=3.0, core_kind=lithium_niobate_tensor("x", 30.0), dispersive=False)
rib = RibStack(core_kind=lithium_niobate_tensor("x", 30.0), sidewall_angle=65)
# z-cut with the c axis tilted 5 deg about device y
tilted = MaterialStack(core_kind=lithium_niobate_tensor("z").rotated("y", 5.0), dispersive=False)
# any crystal: CrystalCore((kind_1, kind_2, kind_3), R)
```

`lithium_niobate_tensor(cut, propagation_angle_deg, reference=None)` puts the `cut` axis along
device z and device x at φ from the in-plane crystal axis `reference` (default y for x-cut, x
otherwise). For x-cut, φ = 0 is `lithium_niobate_axes("x", "y")` and φ = 90
`lithium_niobate_axes("x", "z")`; in between ε_dev has an xy term (n_e² − n_o²) sin φ cos φ.

An orientation whose tensor is diagonal in the device frame (an axis-aligned R, or z-cut LN
rotated in its isotropic plane) is reduced by the stack to the three device-axis kinds, so it
is exactly the diagonal stack above: same media, same results, same cache keys. Otherwise
`stack.has_full_tensor()` is True, `stack.core_eps(wl)` (and every layer-table entry of the
crystal) is a `beef.materials.stack.FullEps` (xx, yy, zz, xy, xz, yz), and the cache key records
the principal kinds and R (`core_tensor`; a `RibStack` records them as `core_kind`).
`core_indices()` / `core_axes` raise for a full tensor; `core_index()` is √ε_yy (estimates only).

| solver | full tensor |
|---|---|
| MEEP `FDTDSolver` | `mp.Medium(epsilon_diag=..., epsilon_offdiag=(xy, xz, yz))`: plain, angled and rib stacks; MPB eigenmodes see the full tensor |
| `LumericalFDTDSolver` | principal indices as a diagonal (n,k) material plus a `matrix transform` grid attribute (U = eigenvectors, Lumerical realizes ε = Uᵀ ε_p U, so U = Vᵀ for ε = V ε_p Vᵀ) named by each structure in it |
| `FDTDXSolver` | 9-component (row-major) material; mode sources / detectors need tidy3d's tensorial mode solver, which tidy3d ≥ 2.10 ships in `tidy3d-extras` (local, needs a tidy3d API key; refused without it); not with `subpixel_smoothing` (fdtdx#400) |
| `Tidy3DFDTDSolver` | `td.FullyAnisotropicMedium` (its mode solves need `mode_subpixel=True`, i.e. `tidy3d-extras`, locally) |
| meow EME (any mode solver), Lumerical EME | refused: meow 0.15's tidy3d backend passes zero off-diagonal permittivity |

A rotated crystal can break mirror symmetries: an xy or yz term breaks the y mirror, xz or yz
the z mirror. `eig_parity` (MEEP) and `y_symmetry` / `z_symmetry` (Lumerical, Tidy3D) on a broken
mirror raise; select modes by polarization (`eig_parity=mp.EVEN_Z` / `ODD_Z` for an in-plane
rotation of a z-symmetric strip, `mode_polarization`, `filter_pol`). Full tensors are
non-dispersive like the diagonal ones.

Validation (`scripts/tensor_check.py`, x-cut strip 1.2 × 0.6 µm in SiO2, 1.55 µm; TE / TM
selected by polarization). Reference: tidy3d's tensorial eigensolve on a grid-aligned raster,
extrapolated from 40 / 60 cells/µm. FDTD n_eff from the phase slope over two lengths:

| φ | TE ref | TM ref | MEEP r40 TE / TM | Lumerical r40 TE / TM | FDTDX r30 TE / TM |
|---|---|---|---|---|---|
| 0 | 1.8894 | 1.8904 | +0.0025 / +0.0031 | +0.0024 / +0.0030 | +0.0054 / +0.0055 |
| 30 | 1.9057 | 1.8882 | +0.0025 / +0.0031 | +0.0008 / +0.0022 | +0.0045 / +0.0055 |
| 45 | 1.9216 | 1.8859 | +0.0026 / +0.0031 | −0.0001 / +0.0024 | +0.0043 / +0.0054 |
| 60 | 1.9373 | 1.8834 | +0.0027 / +0.0031 | +0.0006 / +0.0026 | +0.0049 / +0.0054 |
| 90 | 1.9527 | 1.8808 | +0.0028 / +0.0031 | +0.0027 / +0.0030 | +0.0060 / +0.0055 |

MEEP and FDTDX keep the offset they have on the diagonal (φ = 0, 90) stacks at every angle;
Lumerical's rotated material reads up to 0.002 lower than its diagonal offset. Tidy3D's own
`ModeSolver` does not subpixel-average a `FullyAnisotropicMedium` (staircase, first order in the
cell size): on this strip it reads n_eff 0.012 (TE) to 0.018 (TM) high at 40 cells/µm, and the
same discretization applies to the ports of a cloud FDTD run.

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
