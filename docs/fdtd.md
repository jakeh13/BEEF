# FDTD with MEEP

`FDTDSolver` runs FDTD sections and full devices with [MEEP](https://meep.readthedocs.io/), in
2-D or 3-D, serially or under MPI.

```python
from beef import FDTDSolver, SOI_220
fdtd = FDTDSolver(res=40, sim_width=4.0, sim_height=1.5, three_d=True, material_stack=SOI_220)
T = fdtd.solve_section(geometry, wavelengths, x0, x1, n_modes_in=1, n_modes_out=4)
```

| Method | What it returns |
|---|---|
| `solve` | the whole device as an `SMatrix` |
| `solve_section` | a section's modal transfer matrix |
| `solve_section_multi_length` | several section lengths from one domain, with one monitor plane per length |
| `section_mode_beta`, `section_mode_beta_details` | the FDTD-measured propagation constant, for calibrating EME bodies |
| `section_mode_neff`, `section_mode_fields` | mode index and fields on a section's interface plane |
| `solve_reflection` | single-mode reflection |
| `build_section` | the configured MEEP simulation, for differentiable (adjoint) use |

## Things worth knowing

- **Defaults.** `three_d=False` (a 2-D planar run with bulk-index core) and `res=20` are the
  constructor defaults; pass `three_d=True` for a real cross-section.
- **Subpixel averaging** is on by default (`eps_averaging=True`), with MEEP's anisotropic
  averaging at material edges.
- **Dispersion.** `material_stack` supplies the indices. One Sellmeier model backs both
  engines, so EME and FDTD agree on n(λ). A broadband FDTD run either freezes the index at the
  band centre or fits a Lorentzian, depending on `dispersive`.
- **Ports.**
  - `PortSpec` places the source or monitor on an explicit aperture, including y-normal planes,
    for example a ring resonator's coupling port.
  - `y0` / `y1` restrict the transverse domain.
- **2-D TE runs.** `eig_parity` selects mode parity, e.g. for 2-D TE runs with an effective-index core.
- **Run time.** `decay_tol`, `decay_method` and `minimum_run_time` control when a run stops;
  see the docstrings for the accuracy trade-offs.

## Materials and walls

- **Angled walls** (`MaterialStack(sidewall_angle=...)`) are drawn natively as tilted prisms
  (3-D only: a 2-D run raises).
- **Leaning walls** (`wall_profile=WallProfile.slanted(...)` / `.blazed(...)`) are drawn as one
  vertical prism per z cell and need `eps_averaging=False`: MEEP's subpixel averaging resolves the
  stacked slices wrongly, so `FDTDSolver` raises otherwise. `geometry_mode="materialgrid"` with
  angled or leaning walls, and an `eig_parity` mirror that the lean breaks, also raise.
- **Layered stacks.** `FDTDSolver` draws a layered stack from its layer table (`fdtdx_layers`)
  only when the stack sets `meep_layers = True`, as `RibStack` does: background layers as
  blocks, the drawn polygons as core-layer (2, 0) prisms with the extrusion's own z range, wall
  angle and lean. Other layered stacks bring their own MEEP geometry through the device
  geometry. Layered stacks are frozen at the band centre.
- **Diagonal anisotropy.** A core with three Sellmeier kinds (`core_kind=lithium_niobate_axes(...)`)
  becomes `mp.Medium(epsilon_diag=...)`, in plain, angled and rib stacks (non-dispersive).

See [Geometry and materials](geometry.md) for the stack and wall models.

API: [`FDTDSolver`](api/solvers.md#beef.solvers.fdtd.FDTDSolver).
