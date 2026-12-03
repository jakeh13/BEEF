# FDTD with Ansys Lumerical (`LumericalFDTDSolver`)

`beef.LumericalFDTDSolver` runs BEEF's FDTD sections in Ansys Lumerical FDTD through its Python
API (`lumapi`), on CPU or on Lumerical's GPU solver. It fills the same role as the MEEP
`FDTDSolver` and the JAX `FDTDXSolver`, with the same `solve_section()` contract and section
layout, so `HybridSolver` can mix all three and sections can be cross-checked solver against
solver.

!!! warning "Status: early"
    Implemented: `solve_section` (x-normal ports, `PortSpec` excite / measure apertures, the
    result cache), `solve_section_multi_length`, `solve_reflection`, dispersive materials, and
    the mode methods `HybridSolver` uses — `section_mode_neff` and `section_mode_fields`
    (Lumerical's mode solver through the FDTD mode source; no MODE license needed) and
    `section_mode_beta` (so `calibrate_body_neff` works). Not yet: `solve`, y-normal ports,
    2-D / varFDTD.

    Validated on Lumerical 2025 R1 (GPU and CPU engine): a straight strip gives |T| > 0.998
    and a phase growing as +beta L, BEEF's convention (`CONJUGATE = False`); every property
    the scene sets is accepted. The mode methods, reflection and `LumericalEMESolver` are
    still being validated.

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
3. **Python 3.9+** with BEEF installed (the Lumerical-bundled Python is not needed).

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

Or pick the solver by name, with the settings the three FDTD solvers share:

```python
from beef import make_fdtd_solver

fdtd = make_fdtd_solver("lumerical", res=25, sim_width=3.0, sim_height=2.0,
                        options={"backend": "gpu"})       # or "meep", "fdtdx"
```

`examples/solver_comparison/python/mmi_1x2_hybrid_solvers.py` runs the 1x2 MMI hybrid with
each solver and overlays the results.

## Settings

| Argument | Default | Meaning |
|---|---|---|
| `res` | 25 | cells per um |
| `mesh` | `"uniform"` | `"uniform"`: cubic 1/res cells everywhere, directly comparable with MEEP / FDTDX at the same `res`. `"auto"`: Lumerical's non-uniform auto mesh at `mesh_accuracy` |
| `conformal` | True | Lumerical's conformal mesh at material edges (its subpixel treatment); False: staircase |
| `backend` | `"cpu"` | `"cpu"` or `"gpu"` (Lumerical's GPU solver, set through the resource manager) |
| `threads` | None | CPU threads for the engine |
| `run_mode` | `"auto"` | `"api"`: `fdtd.run()`. `"engine"`: save the project, run the FDTD engine as a subprocess, load the results. `"auto"`: `"engine"` for CPU on Windows, else `"api"` |
| `keep_fsp` | None | folder to keep each run's `.fsp` project in (for opening in the GUI) |
| `hide` | True | headless session (no GUI window) |

| `dispersive` | False | True: each material's permittivity is sampled over the band (padded 10% each side) at `dispersion_samples` wavelengths and given to Lumerical as "Sampled 3D data", which Lumerical fits with its multi-coefficient model. False: one index per material at the band mean |
| `dispersion_samples` | 11 | sample count for `dispersive` |

Layered stacks (`fdtdx_layers`) are drawn layer by layer at their own heights.

## Mode methods

`section_mode_neff` and `section_mode_fields` solve the modes of the section's mid cross-section
with Lumerical's eigensolver on the section's own mesh, through the FDTD mode source (no run and
no MODE license). `section_mode_beta` measures the propagation constant the FDTD actually
accumulates, with the same seed / phase-vs-length fit and guards as `FDTDSolver`
(one `solve_section` run per length). With these, `HybridSolver(calibrate_body_neff=True)` and
mode-correspondence matching work with Lumerical sections.

## Notes from setting it up

- **GPU device.** Lumerical 2025 R1 dropped the "express mode" property; the device type is
  set on the resource manager's first job. Resource settings are per user and persist, so
  BEEF sets CPU or GPU explicitly on every run and restores the previous device type when
  the session closes.
- **CPU on Windows.** A CPU run started through the API from a hidden session can return
  immediately without running (no engine log, then "no d-card named T" on the next read).
  The engine run as a subprocess works, which is why `run_mode="auto"` uses it there.
- **Source band.** A mode source added from a script overrides the global source band by
  default (0.4–0.7 um). BEEF turns the override off and sets the global band to the
  requested wavelengths.
- **Wavelengths.** Lumerical samples monitors on an even grid, so `solve_section` requires
  evenly spaced wavelengths; results come back in the caller's order.

## Tests

`tests/test_lumerical_solver.py` checks the scene BEEF builds and how `T` is assembled against
a fake `lumapi`, so it runs without a license. One test runs a real straight waveguide:

```bash
BEEF_LUMERICAL=1 pytest --runslow tests/test_lumerical_solver.py -k straight
```

## EME with Lumerical MODE (`LumericalEMESolver`)

`beef.LumericalEMESolver` runs an EME section in Lumerical MODE (a MODE license seat) with
`EMESolver`'s `solve_section` contract, so it can fill the EME slots of a `HybridSolver`
chain. One EME run per wavelength; `num_cells` cells over the span (1: one uniform cell, as
BEEF's hybrid bodies use; more: Lumerical's CVCS subcells, for tapers); the transmission
block is read from the user S-matrix. `neff_override` (from `calibrate_body_neff`) propagates
a uniform span on the given n_eff without a Lumerical run. Not yet: `cell_neff_override`,
`section_modes` (mode-correspondence matching), `solve`.

```python
from beef import HybridSolver, LumericalEMESolver, make_fdtd_solver

fdtd = make_fdtd_solver("lumerical", res=30, sim_width=5, sim_height=1.5, options={"backend": "gpu"})
eme = LumericalEMESolver(oxide_width=5, oxide_height=1.5, res=40)
hybrid = HybridSolver([fdtd, eme, fdtd], boundaries=[...], interface_modes=[8, 8])
```
