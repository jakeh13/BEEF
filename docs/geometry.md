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
| `Taper`, `SBend`, `UniformCrossSection` | building blocks |
| `CompoundGeometry`, `WaveguideRun` | several geometries concatenated into one cascade |
| `GdsGeometry` | a device imported from GDS (any layers; `access_extension` for bare devices) |
| `RingResonatorCouplerSection`, `RingResonatorBendSection` | ring-resonator primitives |

## Material stacks

`MaterialStack` describes the core, cladding and thicknesses, with Sellmeier models for Si
(Salzberg), SiO2 (Malitson) and SiN. Prebuilt: `SOI_160`, `SOI_220`, `SIN_300`.

For processes with several layers at different heights, subclass `MaterialStack`:
- `extrusion_rules_at(wl)` adds a meow extrusion rule per GDS layer;
- `fdtdx_layers(wl)` gives the layer table for `FDTDXSolver`;
- `cache_key()` lets the cache tell stacks apart.

MEEP needs the geometry's `section_prisms` to place each layer at its own height; see
[FDTD on GPU](fdtdx.md) and the examples.
