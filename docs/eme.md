# EME with meow

`EMESolver` computes eigenmode expansions with [meow](https://github.com/gdsfactory/meow).
The EME itself (S-matrices, cascades, length sweeps) is always meow's; `mode_solver` picks where
the cross-section modes come from:

| `mode_solver` | Modes from |
|---|---|
| `"auto"` (default) | `"tidy3d"` for a stand-alone EME; `"meep"` once a `HybridSolver` puts the solver next to MEEP FDTD sections |
| `"tidy3d"` | meow's tidy3d finite-difference solver (within ~0.004 of Lumerical FDE in n_eff) |
| `"meep"` | MPB. With `eps_averaging=True` (default): MPB's own `ModeSolver` with its subpixel averaging (`find_k` at fixed frequency, same mesh window and resolution). With `eps_averaging=False`: `meow.compute_modes_meep` (Meep's `get_eigenmode`), the exact basis MEEP's FDTD eigenmode monitors use |
| `"lumerical"` | Lumerical MODE's FDE solver (one MODE license seat while the solver lives; see [Lumerical](lumerical.md#eme-with-lumerical-modes-emesolvermode_solverlumerical)) |

MPB as `compute_modes_meep` calls it does not subpixel-average, so on a 220 nm SOI strip its
TE0 n_eff reads about 0.04 low at res 40 (BEEF #39). The default averaged path removes most of
that (TE0 β 9.558 rad/µm at res 40 against 9.575 converged, 9.399 through `get_eigenmode`). Its
modes are close to, not identical to, the FDTD ports' `get_eigenmode` basis; `eps_averaging=False`
restores the old path bit for bit, with the old cache keys. The averaged solve is deterministic
(MPB `deterministic=True`) and gauge-fixed (`beef.solvers._mpb_modes.fix_mode_gauge`: transverse
E real, dominant (1, x, y, xy) moment positive), so re-solving a cross-section gives back the
same basis and neighbouring cells of a smooth taper have positive overlaps. Each band is
root-found with two guard bands in MPB's eigensolver block, so a near-degenerate partner (twin
weakly coupled guides) cannot stay mixed into it.

```python
from beef import EMESolver, SOI_160
eme = EMESolver(
    num_modes=[1, 5, 12, 5, 1], num_cells=[1, 8, 1, 8, 1], lengths=[0.5, 1.0, 4.5, 1.0, 0.5],
    oxide_width=5.0, oxide_height=1.5, res=40.0, material_stack=SOI_160,
)
smat = eme.solve(mmi, wavelengths, ports=["out_top"], output_idx=1)
```

- **Regions.** `num_modes`, `num_cells` and `lengths` describe the regions along x; tapers get
  several cells. `region_cell_lengths={k: [...]}` replaces region `k`'s even division, e.g. for
  a waisted MMI body. The access guide length is `lengths[0]`.
- **Sections.**
  - `solve_section` gives a section's transfer matrix for `HybridSolver`.
  - `solve_section_length_sweep` sweeps a uniform section's length from one mode solve.
- **Whole device.** `solve` and `solve_length_sweep` (an analytic length sweep of one region),
  both with the [result cache](cache.md); `solve_sweep` processes wavelengths in batches to save
  memory (always tidy3d modes, no cache).
- **Materials.** These are exact Sellmeier at each wavelength unless `dispersive=False`. That
  freezes them at the band mean, to match a frozen FDTD run. Layered stacks (e.g. `RibStack`)
  come in through the stack's `extrusion_rules_at`; angled and leaning walls are drawn as exact
  trapezoids / parallelograms per cross-section; a diagonally anisotropic core needs
  `mode_solver="tidy3d"` (see [Geometry and materials](geometry.md)).
- **Modes.** `section_modes` exposes the solved `meow.Mode` objects for the mode-identity
  checks. `guard_duplicate_modes=True` (default) rejects duplicate eigenvectors from meow.
- **Lumerical sessions.** With `mode_solver="lumerical"`, `close()` releases the MODE seat
  (also done at exit).

For an EME run entirely in Lumerical MODE, see `LumericalEMESolver` on the
[Lumerical page](lumerical.md#eme-with-lumerical-mode-lumericalemesolver).

API: [`EMESolver`](api/solvers.md#beef.solvers.eme.EMESolver).
