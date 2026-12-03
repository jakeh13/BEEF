# EME with meow

`EMESolver` computes eigenmode expansions with [meow](https://github.com/gdsfactory/meow).
The modes come from MPB through `compute_modes_meep` (the default, which uses the same
eigenmode basis as MEEP) or from tidy3d (`mode_solver="tidy3d"`).

```python
from beef import EMESolver, SOI_160
eme = EMESolver(
    num_modes=[1, 5, 12, 5, 1], num_cells=[1, 8, 1, 8, 1], lengths=[0.5, 1.0, 4.5, 1.0, 0.5],
    oxide_width=5.0, oxide_height=1.5, res=40.0, material_stack=SOI_160,
)
smat = eme.solve(mmi, wavelengths, ports=["out_top"], output_idx=1)
```

- **Regions.** `num_modes`, `num_cells` and `lengths` describe the regions along x; tapers get
  several cells.
- **Sections.**
  - `solve_section` gives a section's transfer matrix for `HybridSolver`.
  - `solve_section_length_sweep` sweeps a uniform section's length from one mode solve.
- **Materials.** These are exact Sellmeier at each wavelength unless `dispersive=False`. That
  freezes them at the band mean, to match a frozen FDTD run.
- **Modes.** `section_modes` exposes the solved `meow.Mode` objects for the mode-identity
  checks.

API: [`EMESolver`](api/solvers.md#beef.solvers.eme.EMESolver).
