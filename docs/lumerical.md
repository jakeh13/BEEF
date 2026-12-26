# FDTD with Ansys Lumerical (`LumericalFDTDSolver`)

`beef.LumericalFDTDSolver` runs BEEF's FDTD sections in Ansys Lumerical FDTD through its Python
API (`lumapi`), on CPU or on Lumerical's GPU solver. It fills the same role as the MEEP
`FDTDSolver` and the JAX `FDTDXSolver`, with the same `solve_section()` contract and section
layout, so `HybridSolver` can mix all three and sections can be cross-checked solver against
solver.

!!! note "Status"
    Implemented in v0.3.0: `solve_section` (x-normal ports, `PortSpec` excite / measure apertures, the
    result cache), `solve_section_multi_length`, `solve_reflection`, dispersive materials, and
    the mode methods `HybridSolver` uses — `section_mode_neff` and `section_mode_fields`
    (Lumerical's mode solver through the FDTD mode source; no MODE license needed) and
    `section_mode_beta` (so `calibration_target="fdtd"` works), the full-device `solve` (ports
    from `output_monitor_centers`, as `FDTDSolver`), and y-normal `PortSpec` ports (`axis="y"`,
    with `y0` / `y1`, e.g. ring couplers: a 5 um ring bend gives |T|^2 0.995-0.999 both ways,
    reciprocal to 3e-3). Symmetry
    boundaries (`y_symmetry` / `z_symmetry`), local mesh overrides, and planar propagation
    through native 2-D FDTD or MODE varFDTD.

    Added since (unreleased): native-port S-parameter sweeps (`solve_native_ports`), PML profile
    and layer count, metal / periodic / Bloch y and z boundaries, auto-mesh controls and
    `mesh_info`, Lumerical database materials with fit controls, MPI engine runs, concurrent
    runs (`run_concurrent`), project and monitor-data retention, Gaussian-beam / dipole / TFSF
    sources (`solve_source`), fundamental TE / TM ports (`mode_polarization`), angled and leaning
    walls, and diagonally anisotropic cores (plain, angled and layered stacks).

    Validated on Lumerical 2025 R1 (Windows, RTX 2080; GPU and CPU engine agree to 1e-5):
    straight strip |T| 0.998-1.000 for forward and reverse excitation, phase +beta L
    (`CONJUGATE = False`); `section_mode_beta` (merged and per-length) equal to the measured
    phase slope; `solve_reflection` |r|^2 < 2e-6 on a straight strip; `LumericalEMESolver`
    phase equal to 2 pi n_eff L / lambda to 1e-4 for two modes; `solve` on the 1x2 MMI
    example symmetric to 1e-4 and converging with resolution towards the MEEP reference
    (res 40: within 2.4-3.5 %, MEEP's reference being res 20).

    The 2025 R1 Linux engine route ran on PACE on CPU, V100, L40S, A100, and H200. The tested
    2×2 MMI CPU/GPU checks included a 1470–1620 nm sweep on L40S. At resolution 20, the
    maximum difference across 16 wavelengths was 7.2e-6 in per-port power and 0.0012° in
    relative output phase. Lumerical can report narrowband source injection on GPU. These
    results apply to this MMI and these source settings. The `to-tools-beef` 3-D density
    splitter uses the same Lumerical FDTD engine with
    staircase meshing for its exact Yee-cell design mapping. Each concurrent engine run needs
    its own solve seat.

## Requirements

Lumerical is commercial software and is not installed by pip. You need:

1. **An install** (2025 R1 or newer is what BEEF is tested with). BEEF looks for
   `api/python/lumapi.py` in, in order: the `lumerical_dir=` argument, `$LUMERICAL_DIR`, then
   the standard locations (newest release first):
   `C:\Program Files\Ansys Inc\v*\Lumerical`, `C:\Program Files\Lumerical\v*`,
   `/usr/ansys_inc/v*/Lumerical`, `/opt/ansys_inc/v*/Lumerical`, `/opt/lumerical/v*`.
   On a cluster with a module system, point `LUMERICAL_DIR` at the module's `Lumerical` folder.
2. **A license of your own.** BEEF does not ship, store or configure one. Lumerical uses
   whatever the machine already has:
    - the `ANSYSLMD_LICENSE_FILE` (or `LM_LICENSE_FILE`) environment variable, `port@host`;
    - otherwise the Ansys client settings (`ansyslmd.ini`, written by the Ansys license
      client or the Lumerical GUI's license dialog).

    For batch jobs, set the variable in the job script:

    ```bash
    export ANSYSLMD_LICENSE_FILE=1055@license.example.edu
    export LUMERICAL_DIR=/path/to/ansys/v251/Lumerical
    ```

    `LumericalFDTDSolver(license="port@host")` does the same for the current process, and only
    when neither variable is already set. The license and install path are never written to
    BEEF's result cache, so cached results can be shared between users with different
    licenses.
3. **Python 3.11+** with BEEF installed (the Lumerical-bundled Python is not needed).

## Quick start

```python
import numpy as np
from beef import LumericalFDTDSolver
from beef.geometry.uniform import UniformCrossSection
from beef.materials.stack import SOI_160

g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=0.16)
s = LumericalFDTDSolver(res=25, sim_width=3.0, sim_height=2.0, material_stack=SOI_160,
                        backend="gpu")
T = s.solve_section(g, np.linspace(1.5, 1.6, 11), -1.0, 1.0, n_modes_in=1, n_modes_out=2)
```

Or pick the solver by name, with the settings the FDTD solvers share:

```python
from beef import make_fdtd_solver

fdtd = make_fdtd_solver("lumerical", res=25, sim_width=3.0, sim_height=2.0,
                        options={"backend": "gpu"})       # or "meep", "fdtdx", "tidy3d"
```

`examples/solver_comparison/python/mmi_1x2_hybrid_solvers.py` runs the 1x2 MMI hybrid with
each solver and overlays the results.

## Settings

| Argument | Default | Meaning |
|---|---|---|
| `res` | 25 | cells per um |
| `three_d` | True | False selects CPU planar propagation |
| `varfdtd_reference` | None | device-frame (x, y) slab reference in µm for MODE varFDTD with `three_d=False` |
| `mesh` | `"uniform"` | `"uniform"`: cubic 1/res cells everywhere, directly comparable with MEEP / FDTDX at the same `res`. `"auto"`: Lumerical's non-uniform auto mesh at `mesh_accuracy` |
| `mesh_accuracy` | 2 | Lumerical's auto-mesh accuracy (1-8), for `mesh="auto"` |
| `mesh_overrides` | () | local maximum-step boxes for an automatic mesh |
| `mesh_min_step`, `mesh_grading` | None | auto-mesh "min mesh step" (µm) and grading factor in (1, √2] (False: no grading); `mesh="auto"` only |
| `mesh_refinement` | None | Lumerical's "mesh refinement" by name (`LumericalFDTDSolver.MESH_REFINEMENTS`), overriding `conformal` |
| `conformal` | True | Lumerical's conformal mesh at material edges (its subpixel treatment); False: staircase |
| `dpml`, `pml_profile`, `pml_layers` | 0.5, None, None | PML thickness (µm, converted to `max(4, dpml * res)` layers), Lumerical's PML profile (`"standard"`, `"stabilized"`, `"steep angle"`; None: Lumerical's default) and an explicit layer count |
| `y_boundary`, `z_boundary`, `bloch_k` | `"pml"`, `"pml"`, None | `"pml"`, `"metal"` (PEC), `"periodic"` or `"bloch"` on both faces of that axis; `bloch_k={"y": k}` in rad/µm |
| `backend` | `"cpu"` | `"cpu"` or `"gpu"` (Lumerical's GPU solver, set through the resource manager) |
| `threads` | None | CPU threads for the engine (per MPI process with `mpi_processes`) |
| `mpi_processes`, `mpi_launcher`, `mpi_engine` | None, `"mpirun"`, `"ompi"` | run the CPU engine's MPI build as this many processes (see [MPI engine runs](#mpi-engine-runs)) |
| `port_z_window` | None | (z_min, z_max) in µm, 3-D only: every x- / y-normal port plane, mode source and native port spans only that z range instead of the full `sim_height`, e.g. to keep a grating coupler's Si handle (whose substrate modes would be mode 1 of a full-height port) out of its output port |
| `mode_polarization` | None | None: ports use mode numbers (mode 1 = highest index). `"te"` / `"tm"`: every port uses Lumerical's "fundamental TE / TM mode" (single-mode ports only), e.g. for x-cut LiNbO3 along y, where mode 1 is TM-like |
| `auto_shutoff` | 1e-5 | energy decay threshold for early termination |
| `run_time` | None | simulation time limit in seconds. None estimates it as `run_time_factor` (3) times pulse plus transit time at `group_index_guess` (4.5) |
| `run_mode` | `"auto"` | `"api"`: `fdtd.run()`. `"engine"`: save the project, run the FDTD engine as a subprocess, load the results. `"auto"`: `"api"` for GPU on Windows, `"engine"` everywhere else |
| `keep_fsp` | None | folder to keep each run's `.fsp` or `.lms` project in (for opening in the GUI); None: a temporary folder, deleted after the call |
| `keep_fsp_subdirs` | False | True: every call writes into its own new `run-<date>-<time>-<pid>-<n>` subfolder of `keep_fsp` instead of overwriting same-named projects |
| `export_data` | () | monitor data saved next to each kept project: any of `"ports"`, `"fields"`, `"index"` (see below; needs `keep_fsp`) |
| `export_format` | `"npz"` | `"npz"` or `"mat"` for `export_data` |
| `hide` | True | headless session (no GUI window) |
| `y_symmetry`, `z_symmetry` | None | `"symmetric"` / `"anti-symmetric"`: a symmetry boundary on the y (z) minimum at y = 0 (z = 0), halving the domain each. Only for mirror-symmetric geometries, stacks and modes. TE modes (Ey dominant) of an x-propagating guide: `y_symmetry="anti-symmetric"`, `z_symmetry="symmetric"` (z only for a z-symmetric stack); `y_symmetry="symmetric"` keeps the TM family instead. In `solve()`, an output port at y < 0 is read from its mirror port at -y, and a plane centred on y = 0 is corrected for holding half its mode: half and full domain agree to |ΔT| 4e-5 on the 1×2 MMI. Not with a non-PML boundary on the same axis |
| `dispersive` | False | True: each material's permittivity is sampled over the band (padded 10% each side) at `dispersion_samples` wavelengths and given to Lumerical as "Sampled 3D data", which Lumerical fits with its multi-coefficient model. False: one index per material at the band mean |
| `dispersion_samples` | 11 | sample count for `dispersive` |
| `lumerical_materials`, `material_fit` | None | Lumerical database materials and fit controls (see [Materials](#lumerical-database-materials)) |

Layered stacks (`fdtdx_layers`, e.g. `RibStack`) are drawn layer by layer at their own heights.
Angled and leaning walls are drawn as z slices, one per cell, and a diagonally anisotropic core
(`core_kind=lithium_niobate_axes(...)`, plain, angled or layered) as an (n,k) material with
diagonal anisotropy, frozen at the band centre.

### Planar propagation

Use `three_d=False` for native 2-D FDTD with a z-invariant material model. Set the core and
cladding indices in the supplied stack to the values appropriate for that planar model.
A resolution-40 horizontal strip on 2025 R1 transmitted 1.000003 in power.
Use `three_d=False, varfdtd_reference=(x, y)` to run MODE's 2.5-D varFDTD with the physical
vertical stack. Put the reference point inside the guided core of the simulated section,
using device coordinates in µm. MODE uses that slab cross section to derive its effective
in-plane material and requires a MODE seat. The varFDTD path uses the fundamental mode at
each port. A resolution-40 SOI strip transmitted within 0.04% of unity from 1530 to 1570 nm.
Use `solve_section_multi_length` to measure propagation phase. For this strip at 1550 nm,
the phase-derived effective index was 2.501 and MODE's source-mode query gave 3.157.
BEEF disables the varFDTD section-mode index, field, and beta calibration methods.
Both planar paths use the CPU and vertical outlines. varFDTD uses MODE's mesh
refinement and does not accept `conformal=False`.

### Local mesh overrides

Use `mesh="auto"` and pass one or more `LumericalMeshOverride` boxes. Bounds and maximum
mesh steps are in device-frame µm. A `None` step leaves the corresponding axis under the
automatic mesh. For example, this box refines x and y in a 3-D device.

```python
from beef import LumericalFDTDSolver, LumericalMeshOverride

box = LumericalMeshOverride((-1.0, -0.5, -0.3), (1.0, 0.5, 0.3), (0.015, 0.015, None))
solver = LumericalFDTDSolver(mesh="auto", mesh_overrides=[box])
```

The topology-optimization design map in `to-tools-beef` uses a uniform grid.
On PACE, a 12.5 nm x step override in a straight guide yielded 12.5 nm cells inside the box
and about 42 nm outside it, matching the surrounding automatic mesh.

### Boundaries and PML

`y_boundary` / `z_boundary` set both faces of an axis to `"pml"` (default), `"metal"` (PEC),
`"periodic"` or `"bloch"` (`bloch_k={"y": k}` in rad/µm, default 0). A non-PML boundary cannot
share an axis with a symmetry plane, and `z_boundary` needs a 3-D run. `pml_profile` picks
Lumerical's PML profile; None keeps Lumerical's default (steep angle in 2025 R1; passing
`"steep angle"` explicitly gives identical results). `"stabilized"` needs more layers than `dpml` gives at usual
resolutions: with 15 layers a straight strip read |T| 1.01 and n_eff +0.0024, so raise
`pml_layers` with it. `scripts/lumerical_boundaries_check.py` compares the options on a strip.

### Mesh controls

With `mesh="auto"`, `mesh_accuracy`, `mesh_min_step` (µm) and `mesh_grading` (a factor in
(1, √2], or False for no grading) set Lumerical's automatic mesh; the grading factor has a small
effect next to the other two. `mesh_refinement` selects any of Lumerical's mesh-refinement
variants by name (e.g. `"staircase"`, `"conformal variant 1"`, `"precise volume average"`) and
overrides `conformal`; varFDTD does not accept it. Because an auto mesh's cell count is not fixed
by `res`, `mesh_info(geometry, wavelengths, x0, x1)` builds the section's scene without running
it and returns the cell count per axis, the smallest / largest step per axis (µm) and the total
cell count. `scripts/lumerical_mesh_materials_check.py` checks these controls on a strip.

### Lumerical database materials

`lumerical_materials={kind: name}` draws a plain stack's core and / or cladding with a material
from Lumerical's database instead of BEEF's Sellmeier model, e.g.
`{"si": "Si (Silicon) - Palik"}`. It requires `dispersive=True` (Lumerical fits the material over
the band) and a plain (core / cladding) stack, and each key must be the stack's `core_kind` or
`clad_kind`. `material_fit={"tolerance": ..., "max_coefficients": ..., "improve_stability": ...}`
sets the fit of every fitted material (sampled BEEF materials included); omitted keys keep
Lumerical's defaults.

### Native ports

`solve_native_ports(geometry, wavelengths)` returns the device's fundamental-mode S-matrix from
Lumerical's own port objects instead of BEEF's mode expansions. It uses the same domain and
planes as `solve()`: an input port `"in_k"` for every `geometry.input_ys` entry and an output port
`"out_i"` for every `output_monitor_centers` entry. Every input port is excited in turn, one engine
run each (Lumerical's S-parameter sweep goes through the API job manager, which does not start
runs on headless Linux). The result is
`{"wavelengths": [...], "ports": [...], "S": {(to, from): array}}` for every port `to`, reflections
included, and every input port `from`. The ports sample 101 frequencies over the source band,
interpolated to the requested wavelengths. With `mode_polarization`, the ports use the
fundamental TE / TM mode. 3-D and 2-D FDTD only (not varFDTD); the result is cached like
`solve()`. `scripts/lumerical_native_ports_check.py` compares it with `solve()`.

### MPI engine runs

For large CPU runs, `mpi_processes=N` runs the install's MPI build of the FDTD engine
(`fdtd-engine-ompi-lcl`, or `-impi-lcl` with `mpi_engine="impi"`) through `mpi_launcher`
(`run_mode="engine"`). The launcher must come from the MPI the engine build links, with that
MPI's libraries on the library path. On PACE:

```python
ompi = "/usr/local/pace-apps/spack/packages/linux-rhel9-x86_64_v3/gcc-12.3.0/openmpi-4.1.5-..."  # module openmpi/4.1.5
LumericalFDTDSolver(..., threads=1, mpi_processes=16,
                    mpi_launcher=f"env LD_LIBRARY_PATH={ompi}/lib {ompi}/bin/mpirun --bind-to none")
```

On the 2x2 MMI at res 20 (16 cores, `scripts/lumerical_mpi_check.py`), 16 MPI processes took
101 s against 147–156 s for one 16-thread process, with |ΔT| 1.3e-4 and 1.4e-4 rad phase
difference. Intel MPI (module intel-oneapi-mpi/2021.9.0, `mpi_engine="impi"`) gave the same
in 99 s. Without the matching library path the engine stops at start-up (missing
`libmpi.so.40` / `libmpi.so.12`).

### Concurrent independent runs

`beef.solvers.lumerical_jobs.run_concurrent` runs independent solver calls, such as the sections
of a hybrid chain, the lengths of an EME-body calibration or separate wavelength bands, with at
most `max_concurrent` at once. Each call runs in a worker thread with its own Lumerical session
and engine subprocess. Results come back in the order of the calls. The result cache is safe to
share, so a concurrent pass with `save_dir` can fill the cache that a later `HybridSolver` run
reads.

```python
from functools import partial
from beef.solvers.lumerical_jobs import run_concurrent

s = LumericalFDTDSolver(res=25, threads=6)          # 4 engines x 6 threads on a 24-core node
calls = [partial(s.solve_section, geo, wl, x0, x1, 1, 2, save_dir="cache") for x0, x1 in spans]
Ts = run_concurrent(calls, max_concurrent=4, retries=2, retry_delay=60)
```

Give each engine its share of the cores (`threads = cores // max_concurrent`). With
`threads=None`, every engine uses all of them. Use the engine route (`run_mode="engine"`, the
default except for GPU on Windows), because API-started runs share the per-user resource
manager settings. Concurrent sessions restore the user's resource settings once the last session
closes. A call that finds `keep_fsp` in use by another running call writes to its own subfolder.
`max_concurrent=1` runs the calls one at a time. `return_exceptions=True` puts a failed call's
exception in its slot. Otherwise the first failure is raised after every call has finished.
`retries` re-runs a call that failed on a license error after `retry_delay` seconds.

On PACE (24 cores, 2025 R1, `scripts/lumerical_concurrency_check.py`, job 16921784), eight 3-D
strip sections (res 25, 3–6 µm, 5 wavelengths, each about 16 s including session start-up)
took the following wall times:

| Runs at once × threads | Wall time | Speed-up | max \|ΔT\| vs one at a time |
|---|---|---|---|
| 1 × 24 | 127.6 s | 1.00 | (reference) |
| 2 × 12 | 89.8 s | 1.42 | 9.2e-8 |
| 4 × 6 | 75.6 s | 1.69 | 7.6e-8 |
| 8 × 3 | 66.1 s | 1.93 | 4.8e-8 |

A single engine on this section took 37 s on 1 thread, 21 s on 4 threads and 18 s on 8 to
24 threads. Small sections gain most from concurrency because one engine stops scaling beyond
a few threads, and session start-up overlaps with the other runs.

**License seats.** The following counts come from FlexNet `lmstat` during these runs:

- Each engine holds one `lum_fdtd_solve` seat for any thread count from 1 to 24. An MPI engine
  run with 4, 8 or 16 processes on one node also held one seat (job 16922276). Eight concurrent
  engines held eight seats. Other users' runs on the same server showed a second checkout of 6
  to 8 `lum_fdtd_solve` seats per engine. Their engine settings are unknown, and the GPU and
  multi-node cases were not measured.
- Sessions of one user on one host share a single `lum_fdtd_gui` seat. Eight concurrent sessions
  held one seat.
- `max_concurrent` is therefore the number of solve seats a node uses at once.
- A failed checkout does not queue. With an unreachable server, the engine exits with code 3
  and "License error" in 0.7 s. A session fails to open with
  `appOpen error: Failed to start messaging, check licenses`. Both match `retries`' default
  `retry_if`.
- An actual seat-count overrun was not tested, because the license pool is shared with other
  users. A denied checkout is expected to fail the same way rather than wait, but this is
  unverified.

**Lumerical's job manager.** `addjob` and `runjobs` launch through the resource manager, like
`fdtd.run()`. On headless Linux (PACE), `runjobs` returned after 2 s with neither project run.
It also queues only projects that one session built, so BEEF would have to split every method's
result reading from its scene building. `run_concurrent` keeps BEEF's engine route, MPI
included.

### Keeping projects and monitor data

`keep_fsp="folder"` keeps every run's project instead of deleting it with the temporary folder.
By default the folder is flat, so a later call overwrites projects of the same name, such as
`section_exc1.fsp`. Set `keep_fsp_subdirs=True` to give each call its own subfolder.
`export_data` also writes `<project>.npz` (or `.mat` with `export_format="mat"`) next to each
project, with one array per dataset named `<monitor>__<name>`:

- `"ports"`: E and H (with x, y, z, lambda, f) at every mode-expansion plane's DFT monitor
  (`norm_dft`, `mea_dft`, ...).
- `"fields"`: E and H on an added z-normal field-profile monitor through z = 0 over the whole
  region (`beef_export_fields`).
- `"index"`: index_x, index_y and index_z on an added index monitor on the same plane
  (`beef_export_index`).

The added monitors do not change the fields. On PACE, T with all three exports matched the run
without them to 2e-8. None of these options enter the cache key, and all default to off.

```python
s = LumericalFDTDSolver(res=25, keep_fsp="runs", keep_fsp_subdirs=True,
                        export_data=("ports", "fields", "index"))
```

## Sources

Besides the mode sources the section and device methods use, `solve_source` drives a
whole-device run with a free-space or point source. The three sources are solver-neutral frozen
dataclasses (`beef.GaussianBeam`, `beef.DipoleSource`, `beef.TFSFSource`). Coordinates use BEEF's
device frame in µm, with z normal to the chip and z = 0 at the core mid-plane. Angles are in degrees.

| Source | Lumerical object | Fields |
|---|---|---|
| `GaussianBeam` | `addgaussian` | `center` (x, y, z) on the injection plane, `waist_radius` (w0, 1/e field radius), `angle_theta` (tilt from the injection axis), `angle_phi` (tilt azimuth; 0 tilts in the x-z plane for z injection), `polarization_angle` (0 = p, E in the plane of incidence; 90 = s, E along y: TE for a grating along x), `injection_axis` (default `"z"`), `direction` (`"backward"` = towards -axis, default: down onto the chip), `distance_from_waist` (Lumerical's, positive for a beam diverging at the source plane), `span` (transverse source-plane size; default the widest plane centred on the beam inside the region) |
| `DipoleSource` | `adddipole` | `center`, `dipole_type` (`"electric"` / `"magnetic"`), `theta`, `phi` (moment orientation from +z and +x) |
| `TFSFSource` | `addtfsf` | `center`, `size` (box), `angle_theta`, `angle_phi`, `polarization_angle`, `injection_axis`, `direction` |

```python
import numpy as np
from beef import GaussianBeam, LumericalFDTDSolver
from beef.materials.stack import SOI_220

s = LumericalFDTDSolver(res=20, sim_width=8.0, sim_height=3.2, material_stack=SOI_220,
                        output_monitor_centers=[0.0], output_monitor_widths=[7.6])
fibre = GaussianBeam(center=(x_grating, 0.0, 1.2), waist_radius=2.5, angle_theta=10,
                     polarization_angle=90)                       # TE, 10 deg, 1.2 um above
r = s.solve_source(grating, np.linspace(1.5, 1.6, 11), fibre,
                   flux_planes={"up": ("z", 1.4), "down": ("z", -1.4)})
eta = r["T"]["out_0"][:, 0]           # coupling efficiency into the output guide's mode 1
```

The domain is the same as `solve()`'s. It contains the device plus `waveguide_length` of access
guide on each side, y over `sim_width`, and z over `sim_height`. A beam source must lie inside that
region, below the top PML. `solve_source` reads the following outputs.

- `T[port]`, `amplitudes[port]`: the mode-expansion ports `"out_i"` at the far +x plane, one per
  `output_monitor_centers` entry. They read light travelling +x, as in `solve()`. With
  `measure_inputs=True`, the ports `"in_k"` read light travelling -x at the input-side plane.
  Amplitudes are power-normalized to the source power: |a|^2 is the fraction of the injected
  power carried by that mode, such as a grating coupler's efficiency. Their phase is relative to
  the source, not to a reference plane.
- `port_flux[port]`: net power through each port window divided by the source power.
- `flux[name]`: net power through each full-region plane in `flux_planes={name: (axis, position)}`
  divided by the source power. Positive values flow towards +axis.
- `source_power`: Lumerical's `sourcepower` in W, which every other output is divided by.
  `DipoleSource` runs also return `purcell`, which is `dipolepower / sourcepower`.

Every source field enters the result-cache key. The source's own band is set to follow the
global source band, as for mode sources (a script-added source overrides the global band
otherwise). `GaussianBeam` turns on Lumerical's "frequency dependent profile", so the waist and
tilt hold at every wavelength. Symmetry planes and varFDTD are not supported by
`solve_source`. A 2-D run lies in the x-y plane, so its beams are injected along x or y.

`scripts/lumerical_gaussian_check.py` checks the power normalisation and a simple grating
coupler (results below).

PACE results used Lumerical 2025 R1 with the CPU engine at resolution 20 over 1.50–1.60 µm. The
checks gave the following results.

- **Free space (homogeneous SiO2, w0 1.5 µm, downward).** At normal incidence and at 10°, the
  power through a full plane 2.4 µm below the source was 1.0002 times the source power. Less than
  3e-4 returned upward. The outflow from the box below the source totalled 1.0005 (normal) and
  1.001 (10°). The tilted case was 31 s on 8 threads. A tight, steep beam (w0 1.0 µm, 60°) falls
  outside the scalar (paraxial) beam model. Its box outflow came to 1.23 times the source power.
  Treat `source_power` as approximate when w0 is no larger than about one wavelength in the medium
  or the tilt is large.
- **Angle sign.** For z injection, `direction="backward"`, and phi = 0, a positive `angle_theta`
  sends the beam towards -x. At 60°, 0.81 of the power left through the -x face, and the mirror
  case was identical.
- **Butt coupling onto a 0.5 x 0.22 µm Si strip facet (w0 0.5 µm, injected along +x in oxide).**
  `polarization_angle=0` excites only the TE mode, with mode 1 T = 0.19–0.21 and mode 2 T = 0.
  `polarization_angle=90` excites only the TM mode, with mode 2 T = 0.39–0.46. The mode powers stay
  below the port-window flux of 0.29–0.48. The flux just after the source is 1.009–1.014, within
  the tight-waist caveat. The injection plane must lie in a single medium. A plane that crossed
  the strip itself gave fluxes of 1.19–1.27, because Lumerical computes the source power for a
  homogeneous medium.
- **Dipole and TFSF sources in homogeneous SiO2.** For a y dipole, `purcell`
  (`dipolepower / sourcepower`) was 1.005. The six full-region planes summed to 1.031 times the
  source power. They overlap at the box edges, so that sum counts the corner regions twice. For a
  TFSF plane wave at 10° in a 3 x 3 x 1.6 µm box, at most 1e-12 of the source power crossed the
  planes outside the box.
- **Grating coupler (14-period full-etch 220 nm grating, period 0.67 µm, 7 µm wide, beam w0
  2.5 µm, 1.2 µm above the chip).**
    - TE at +10° coupled 0.126 into the output guide's fundamental mode at 1.55 and 1.575 µm.
      The fundamental mode carried 99% of the port-window flux. Each run took about 3 min.
    - At -10°, the same grating sent 0.18 out of the opposite (-x) side and 0.0004 into the guide.
    - TM at +10° coupled less than 0.003 and transmitted 97% downward (run with a 0.63 µm period).
    - The power balance closed to within 0.7%, comparing port window, up, down, and side planes
      with the source power.

## FDTD mode methods

`section_mode_neff` and `section_mode_fields` solve the modes of the section's mid cross-section
with Lumerical's eigensolver on the section's own mesh, through the FDTD mode source (no run and
no MODE license). `section_mode_beta` measures the propagation constant the FDTD actually
accumulates, with the same seed / phase-vs-length fit and guards as `FDTDSolver`
(one `solve_section` run per length). With these, `HybridSolver(calibration_target="fdtd")` and
mode-correspondence matching work with Lumerical sections.

## Notes from setting it up

- **GPU device.** Lumerical 2025 R1 dropped the "express mode" property; the device type is
  set on the resource manager's first job. Resource settings are per user and persist, so
  BEEF sets CPU or GPU explicitly on every run and restores the previous device type when
  the session closes.
- **CPU on Windows.** A CPU run started through the API from a hidden session can return
  immediately without running (no engine log, then "no d-card named T" on the next read).
  The engine run as a subprocess works, which is why `run_mode="auto"` uses it there.
- **Linux clusters.** On a headless Linux node (PACE) an API-started run returns without
  running on CPU and GPU alike, so `run_mode="auto"` uses the engine there too. BEEF prefers
  the plain `fdtd-engine` binary: the MPI builds (`fdtd-engine-ompi-lcl`, `-impi-lcl`) need
  their MPI libraries on the library path. `fdtd-engine -t N` (CPU) and `fdtd-engine -gpu`
  ran on PACE (A100: 3.2 Gnodes/s vs 0.43 Gnodes/s on 8 CPU threads for a small strip).
- **Source band.** A mode source added from a script overrides the global source band by
  default (0.4–0.7 um). BEEF turns the override off and sets the global band to the
  requested wavelengths.
- **Wavelengths.** Lumerical samples monitors on an even grid, so `solve_section` requires
  evenly spaced wavelengths; results come back in the caller's order.
- **Resonant devices.** Check the engine log for the termination reason and repeat with a
  longer `run_time` when it hits the time limit. For the resolution-20 MMI, changing
  `auto_shutoff` from 1e-5 to 1e-8 changed per-port power by at most 2.1e-4. In a weakly
  coupled ring, even the 20 ps run reached its time limit before any tested threshold.
  A strongly coupled ring reached 1e-5 near 20 ps and 1e-8 near 44 ps. Their maximum
  through-power difference was 0.0010.

## Tests

`tests/test_lumerical_solver.py` checks the scene BEEF builds and how `T` is assembled against
a fake `lumapi`, so it runs without a license; `tests/test_lumerical_jobs.py` does the same for
`run_concurrent`, the retries and the project / monitor-data retention,
`tests/test_lumerical_sources.py` for `solve_source` and `tests/test_lumerical_eme.py` for
`LumericalEMESolver`. To run the licensed strip checks for 3-D FDTD,
native 2-D FDTD, and varFDTD, set the following flags. Omit `BEEF_VARFDTD` on machines with
only an FDTD seat.

```bash
BEEF_LUMERICAL=1 BEEF_VARFDTD=1 pytest --runslow tests/test_lumerical_solver.py -k 'straight or real_planar_strip'
```

### Release check

`scripts/lumerical_release_check.sh` runs the licensed tests and compares Lumerical with MEEP on the
same devices at resolution 20. It covers the 2×2 and 1×2 MMI, the CPU and GPU engines, the
automatic mesh, dispersive materials, y symmetry, and reflection.
`scripts/lumerical_release_summary.py` applies the agreement tolerances, optionally compares with
an earlier run's `summary.json` as a regression baseline, and exits non-zero on a failure. The
license and install come from the environment only.

```bash
OUT=lumcheck MPIRUN="srun --mpi=pmi2 -n 16" THREADS=16 BEEF_VARFDTD=1 scripts/lumerical_release_check.sh
OUT=lumcheck STEPS=gpu scripts/lumerical_release_check.sh          # on a GPU node, same OUT
python scripts/lumerical_release_summary.py lumcheck --baseline previous/summary.json
```

First run (PACE, Lumerical 2025 R1, December 2026): all 20 checks pass. The licensed tests pass,
including varFDTD. The 1×2 MMI (160 nm core) runs at resolution 40 (`RES_1X2`), where it agrees
with MEEP to |ΔT| ≤ 0.018 per port and 0.036 total. At resolutions 20 and 30 the two still
differed by 0.067–0.077 total. Its reflection agrees to 0.009, and its y-symmetric half-domain run
matches the full domain to 1e-5.
The 2×2 MMI agrees with MEEP to |ΔT| ≤ 0.005 with a uniform mesh, 0.024 with the automatic mesh
and 0.005 with dispersive materials. The output-port phase agrees to ≤ 0.03 rad. EME with
Lumerical FDE modes matches Tidy3D modes to 1.4e-3 in S.

## EME with Lumerical MODE (`LumericalEMESolver`)

`beef.LumericalEMESolver` runs an EME section in Lumerical MODE (a MODE license seat) with
`EMESolver`'s `solve_section` contract, so it can fill the EME slots of a `HybridSolver`
chain. One EME run per wavelength; `num_cells` cells over the span (1: one uniform cell, as
BEEF's hybrid bodies use; more: Lumerical's CVCS subcells, for tapers); the transmission
block is read from the user S-matrix. `neff_override` (from `calibration_target`) propagates
a uniform span on the given n_eff without a Lumerical run. `section_mode_neff` and
`section_mode_fields` solve the section's modes with MODE's FDE solver (the EME window, mesh
and metal walls), so `HybridSolver`'s mode-correspondence check works at FDTD/EME interfaces. On the 0.5 x 0.16 um
strip they match the FDTD solver's mode-source modes to 4e-4 in n_eff, overlaps 1.000.
Not yet: `solve` (whole-device EME), `cell_neff_override` (Lumerical's EME has no per-cell
n_eff override).

```python
from beef import HybridSolver, LumericalEMESolver, make_fdtd_solver

fdtd = make_fdtd_solver("lumerical", res=30, sim_width=5, sim_height=1.5, options={"backend": "gpu"})
eme = LumericalEMESolver(oxide_width=5, oxide_height=1.5, res=40)
hybrid = HybridSolver([fdtd, eme, fdtd], boundaries=[...], interface_modes=[8, 8])
```

## EME with Lumerical modes (`EMESolver(mode_solver="lumerical")`)

For hybrid chains with Lumerical FDTD sections, the EME body can stay meow's while its modes come
from Lumerical MODE's FDE solver, as `mode_solver="meep"` / `"tidy3d"` take them from MPB / tidy3d:

```python
from beef import EMESolver
eme = EMESolver(num_modes=[8], num_cells=[1], lengths=[28.0], mode_solver="lumerical",
                lumerical_options={"hide": True})
```

One MODE license seat is held while the solver lives (`eme.close()` releases it); under MPI only
rank 0 solves. On a 0.5 x 0.16 um strip the n_eff are within 0.003 of the tidy3d backend (field
overlaps 0.995), and a 2x2 MMI body's S-matrix within 0.0014. A Lumerical mode solve takes about
20 s (tidy3d: about 2 s); cached mode solves make that a one-off per cross-section.
