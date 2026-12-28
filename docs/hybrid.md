# The hybrid cascade

`HybridSolver` splits a device along x into contiguous sections, solves each section with the
solver assigned to it, and chains the results.

## Sections and their matrices

Every solver that can sit in the chain implements

```text
solve_section(geometry, wavelengths, x0, x1, n_modes_in, n_modes_out,
              stub_left=0.0, stub_right=0.0, **geometry_kwargs)
    -> complex array [n_wl, n_modes_out, n_modes_in]
```

the modal transfer matrix between the section's left and right interfaces. The device response
is the matrix-chain product, contracted over the modes shared at each interior interface:

$$
\alpha_\text{full}(\lambda) = M_K(\lambda)\, M_{K-1}(\lambda) \cdots M_1(\lambda)
$$

Any solver type can take any position, and the chain can have any number of sections (two or
more). Nothing in `HybridSolver` knows about a particular device: the geometry and the cut
positions come from the caller.

```python
hybrid = HybridSolver(
    solvers=[fdtd_in, eme_body, fdtd_out],
    boundaries=[x_left, x_cut1, x_cut2, x_right],   # len(solvers) + 1, device frame (um)
    interface_modes=[12, 12],                       # modes carried across each interior cut
)
```

`boundaries[0]` and `boundaries[-1]` are the physical ports. End sections get a straight stub
past the port (`solver.waveguide_length`) so their PML sits in a uniform waveguide.

## Choosing the cuts

- **Uniform cross-sections.** Put every cut in a straight, uniform part of the device, where
  the interface modes are well defined. `CompoundGeometry` and the geometry classes refuse cuts
  that fall inside a taper.
- **Enough interface modes.** Carry enough modes across each cut to represent the field there.
  For an MMI body, that's every mode the input excites appreciably.
- **Check the mode match.** `check_mode_correspondence=True` verifies at run time that the two
  solvers on either side of each cut really use the same modes in the same order, using field
  overlaps. See [mode identity](network.md#mode-identity).
- **Check convergence.** Solve the device with the cuts moved (`cut_position_invariance`) and with
  more interface modes (`interface_modes_convergence`); the S-matrix should not drift with the cut
  position and should plateau with the mode count. See [checks](api/checks.md).

## Reciprocity and mirror reuse

- **Fewer runs per section.** A section is excited from whichever side has fewer modes, and
  reciprocity gives the full matrix, so a section needs `min(n_modes_in, n_modes_out)` FDTD runs.
- **Mirror reuse.** For a left-right mirror-symmetric chain, `mirror_pairs={k: j}` reuses
  section `j`'s matrix (transposed) for section `k`, so `k` is never solved.
- **Cross reuse.** A `MirrorSpec` also covers the case where the two excitations are transverse
  mirror images, such as a 2×2 MMI's bar and cross paths.
- **Checking.** Both forms are checked geometrically on every solve.

## Calibrated body propagation

`calibration_target` sets the β each uniform EME body propagates on:

- `"none"` (default): the body mode solver's own n_eff. MPB without subpixel averaging reads
  0.12-0.24 rad/µm low against a converged reference (#39); the default averaged MPB path
  (`EMESolver(eps_averaging=True)`) removes most of that.
- `"fdtd"`: the β the neighbouring FDTD sections actually accumulate, measured with short FDTD
  runs (`section_mode_beta`). meep's Yee grid at 40 px/µm runs +0.02-0.07 rad/µm high, so this
  makes the hybrid consistent with a same-grid full-device FDTD run rather than with the
  continuum device.
- `"mode_solver"`: a converged reference mode solve (`reference_mode_solver`,
  `reference_resolution`), with `stub_correction` moving the FDTD sections' straight stubs onto
  the same β. A uniform body never runs a mode solve at its own resolution; the reference
  modes are put in the interface order by field overlap with the neighbouring section's port
  modes (Hungarian on −η, raising below η = 0.9). A tapered body runs the multi-cell EME with
  every cell's modes (fields and n_eff) from the reference solve, resampled onto the EME mesh;
  `cell_neff_fn` remains the explicit alternative. `reference_resolution` (default 160) is a
  fixed number: check convergence yourself, e.g. by repeating at double the resolution.

`mode_solver="auto"` on the EME sections and `reference_mode_solver="auto"` (both defaults)
resolve through one function, so body and reference are the same solver family:

| FDTD sections | EME `"auto"` | reference `"auto"` |
|---|---|---|
| MEEP (`FDTDSolver`) | `"meep"` (averaged MPB; `get_eigenmode` with `eps_averaging=False`) | averaged MPB (raises with `eps_averaging=False`) |
| `LumericalFDTDSolver` | `"lumerical"` (FDE) | `"lumerical"` |
| `Tidy3DFDTDSolver`, `FDTDXSolver` | `"tidy3d"` | `"tidy3d"` |
| none | `"tidy3d"` | `"tidy3d"` |
| mixed engines | raises | raises |

An explicit choice overrides `"auto"` in either place.

The fit is kept in `last_calibrations` for plotting (`beef.plot_beta_calibration`).
`calibrate_body_neff=True/False` is a deprecated alias for `"fdtd"`/`"none"`.

## Length sweeps

`solve_length_sweep(..., lengths, sweep_section=k)` varies the length of one uniform EME
section analytically, from a single mode solve. This sweeps an MMI body length or a waveguide
delay with no extra simulations.

## Caching

`solve()` and `solve_length_sweep()` take `cache=` (an in-memory dict, which de-duplicates
sections within and across calls) and `save_dir=` (the [disk cache](cache.md), forwarded to
every section solver that supports it).
