# FDTD with Flexcompute Tidy3D (`Tidy3DFDTDSolver`)

`beef.Tidy3DFDTDSolver` runs BEEF's FDTD sections and full devices on Flexcompute's Tidy3D
cloud solver. It has the same `solve()` / `solve_section()` contract and section layout as the
MEEP `FDTDSolver`, `FDTDXSolver` and `LumericalFDTDSolver`, so results can be cross-checked
solver against solver and `HybridSolver` can use it for FDTD sections.

!!! note "Status"
    Implemented: `solve` (full device), `solve_section` (x-normal ports, `PortSpec`
    apertures, the result cache), `solve_section_multi_length`, `section_mode_beta`,
    `solve_reflection`, uniform 1/res grid or tidy3d's auto grid, subpixel averaging on or off,
    `section_mode_neff` / `section_mode_fields` (tidy3d's local mode solver), cost guard and
    credit records; hybrid FDTD/EME chains; y-normal ports; symmetry planes; dispersive
    materials and planar 2-D FDTD; layered stacks (`fdtdx_layers`, e.g. `RibStack`), angled
    walls (`PolySlab.sidewall_angle`), leaning walls (one exact sheared `TriangleMesh` per
    outline, needs `trimesh`) and diagonally anisotropic cores (`td.AnisotropicMedium`,
    non-dispersive) in 3-D.

    Validated (tidy3d 2.12): straight 0.5 x 0.16 um strip |T| 0.9997-1.0002 forward and
    reverse, phase +beta L (no conjugate). 2x2 MMI (28 um body) res 20-50 vs MEEP: res 30
    per-port T within 0.006, split 0.0025, phase difference 0.3 deg; res 50: 0.002, 0.0016,
    0.2 deg. A broadband mode source changes results by < 0.003 dB. 2x2 MMI hybrid chain (Tidy3D
    sections, meow EME body), res 20-40: within 3e-4 of Lumerical sections, 0.004 of MEEP at
    res 40. Straight strip reflection |r|^2 <= 1e-8.

## Setup (your own account)

BEEF never stores, logs or caches an API key; runs are billed to whichever account tidy3d is
configured with.

1. `pip install -e ".[tidy3d]"` in the BEEF checkout (tidy3d and trimesh)
2. Create a Tidy3D account (Flexcompute's education plans: free 10 FlexCredits per month;
   Education Plus 100 per month).
3. Copy your API key from the Tidy3D web account page and run
   `tidy3d configure --apikey=YOUR_KEY` (stored in tidy3d's own user config). In batch jobs
   you can instead set `SIMCLOUD_APIKEY`. Never commit the key.
4. Check: `python -c "import beef; beef.check_tidy3d()"` prints the tidy3d version, whether a
   key was found (not the key) and your FlexCredit balance.

## Quick start

```python
import numpy as np
from beef import make_fdtd_solver
from beef.geometry.uniform import UniformCrossSection

g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=0.16)
s = make_fdtd_solver("tidy3d", res=20, sim_width=3.0, sim_height=2.0,
                     options={"max_credits_per_run": 0.5})
T = s.solve_section(g, np.linspace(1.5, 1.6, 5), -1.0, 1.0)   # ~0.025 FlexCredits
print(s.tasks)        # task id, estimated and billed FlexCredits per run
```

## Costs

Every run is uploaded and its cost estimated before any run starts. A run estimated above
`max_credits_per_run` (default 5 FlexCredits) is deleted unrun and `Tidy3DCostError` is
raised. `Tidy3DFDTDSolver.estimate_cost(sim)` and `build_solve(...)` give an estimate
without running (an upload, then the task is deleted). Billing is pro-rated when the field
decay shutoff (`shutoff`, default 1e-5) ends a run early; the 2x2 MMI sweep billed 72-86 % of
its estimates. Results in BEEF's result cache (`save_dir=`) cost nothing on a re-run.

| 2x2 MMI, 11 wavelengths | res 20 | res 30 | res 40 | res 50 |
|---|---|---|---|---|
| Cells (M) | 4.6 | 15.4 | 36.5 | 71.2 |
| Billed FlexCredits | 0.039 | 0.122 | 0.347 | 0.791 |
| Server solver time (s) | 25 | 38 | 96 | 203 |

## Settings

| Argument | Default | Meaning |
|---|---|---|
| `res` | 25 | cells per um |
| `mesh` | `"uniform"` | `"uniform"`: 1/res cells everywhere (comparable with MEEP / FDTDX / Lumerical); `"auto"`: tidy3d's auto grid at `min_steps_per_wvl` |
| `min_steps_per_wvl` | 20 | grid density of `mesh="auto"` |
| `three_d` | True | False collapses z and runs the planar x-y model |
| `dispersive` | False | True fits the stack's wavelength-dependent permittivity across the source band (isotropic stacks only) |
| `subpixel` | True | tidy3d's subpixel averaging at material edges; False: staircase |
| `run_time` | None | simulated time (s); None: `run_time_factor` (3) times pulse plus transit time at `group_index_guess` (4.5) |
| `shutoff` | 1e-5 | early stop on field decay |
| `source_num_freqs` | 1 | frequencies the source mode is solved at |
| `y_symmetry`, `z_symmetry` | None | "anti-symmetric" (PEC) / "symmetric" (PMC) plane at y = 0 / z = 0, halving the domain; TE (Ey dominant): y "anti-symmetric" |
| `mode_subpixel` | False | subpixel averaging in the local mode solver (needs `tidy3d-extras`; on macOS conda envs it can abort with "OMP: Error #15") |
| `max_credits_per_run` | 5.0 | largest estimated FlexCredit cost of one run that is started (None: no limit) |
| `task_folder` | `"beef"` | folder of the tasks in your Tidy3D account |
| `keep_data` | None | folder to keep each run's results (.hdf5) |
| `verbose` | False | tidy3d's own progress output |

Notes: the mode methods use tidy3d's local mode solver, which needs the `tidy3d-extras`
package for subpixel averaging; without it local n_eff is from staircased edges (0.03 high
for a 0.16 um core at res 20). Every monitor solves its own modes, so each mode is put into
one fixed phase convention (`FDTDXSolver._mode_gauge`) before ratios are taken.

### Dispersive materials

With `dispersive=True`, BEEF samples the core, cladding, and any `fdtdx_layers`
permittivities across the Gaussian pulse's ±2 bandwidth range. Tidy3D fits a
pole-residue model per distinct material. Real constant layers use a constant
medium. BEEF requires passive samples and raises if the maximum complex
refractive-index error on the sample grid exceeds 0.0005. Layer positions,
ordering, and sidewall angles must be independent of wavelength. The default
keeps each material at the mean requested wavelength.

### Planar FDTD

With `three_d=False`, the domain is invariant in z and uses periodic boundaries
along that axis. The core and cladding use the supplied material indices, as in
BEEF's planar MEEP model. An ordinary SOI stack therefore gives a bulk-index
planar model. Supply a stack with the desired effective core index if a planar
effective-index approximation is intended. The mode order follows Tidy3D's
mode solver. Local mode fields repeat along z, and z symmetry, angled walls, and
vertically layered stacks require a 3-D simulation.

### Auto-grid comparison

In a five-wavelength cloud check of a dispersive 220 nm SOI 2×2 MMI, the
uniform grid at res 30 used 3.51 million cells and the auto grid at
`min_steps_per_wvl=15` used 3.04 million. Across 1.530–1.565 µm, the maximum
difference was 0.0288 in individual output power, 0.0145 in total power,
and 9.03° in relative output phase. Compare grids at the accuracy required
by the device. A 2-D straight-strip check over the same band gave
power transmission between 0.999987 and 0.999992.

## Tests

`tests/test_tidy3d_solver.py` replaces `tidy3d.web` with a fake server (no account needed).
One real run (straight strip, about 0.03 FlexCredits):

```bash
BEEF_TIDY3D=1 pytest --runslow tests/test_tidy3d_solver.py -k real_run
```
