# BEEF

**B**ridged **E**ngine for **E**ME and **F**DTD: hybrid simulation of integrated photonic
devices.

BEEF is an orchestration layer over established solvers. The field and mode computations are
done by [MEEP](https://meep.readthedocs.io/), [FDTDX](https://github.com/ymahlau/fdtdx),
Ansys Lumerical or Flexcompute [Tidy3D](https://www.flexcompute.com/tidy3d/) (FDTD), and by
[meow](https://github.com/gdsfactory/meow) with tidy3d, MPB or Lumerical FDE mode solving, or by
Lumerical MODE (eigenmode expansion). BEEF itself contributes `HybridSolver`, a cascade of FDTD and EME
sections with these properties:

- any number of sections (two or more), in any order, each with any solver;
- reciprocity-based excitation, so each section needs the minimum number of simulations;
- one shared geometry interface (`section_prisms`, `section_gds`, `width_at`, `center_at`),
  so any device can be cut into sections.

Short or strongly scattering parts (tapers, junctions, bends) go to FDTD. Long uniform or
slowly varying parts (an MMI body, a coupler, straight waveguides) go to EME. That puts
devices within reach that are too long for full-device FDTD; for example the 167 µm 4×4 MMI
90° hybrid in the examples.

## Backends

| Role | Engine | Class | Install |
|---|---|---|---|
| FDTD | MEEP (CPU, MPI) | `FDTDSolver` | conda-forge `pymeep` |
| FDTD | FDTDX (JAX: GPU, CPU, TPU) | `FDTDXSolver` | `pip install ".[fdtdx]"` |
| FDTD | Ansys Lumerical (CPU, GPU, MPI; own license) | `LumericalFDTDSolver` | a Lumerical install |
| FDTD | Flexcompute Tidy3D (cloud; own account) | `Tidy3DFDTDSolver` | `pip install ".[tidy3d]"` |
| EME | meow (tidy3d, MPB or Lumerical FDE mode solver) | `EMESolver` | `pip install ".[eme]"` |
| EME | Ansys Lumerical MODE (own license) | `LumericalEMESolver` | a Lumerical install |
| Cascade | BEEF | `HybridSolver` | core |

## Where to start

- [Install](install.md), then the [Quick start](quickstart.md).
- [The hybrid cascade](hybrid.md): how sections are cut, solved and chained.
- [Examples](examples.md): MMIs, a directional coupler, a high-contrast grating, a
  Fabry–Perot cavity, a ring resonator and a 4×4 90° hybrid, each with scripts and notebooks.
- [FDTD on GPU](fdtdx.md): the FDTDX backend.
- [FDTD with Lumerical](lumerical.md): the Lumerical backend and `make_fdtd_solver`.
- [FDTD with Tidy3D](tidy3d.md): the Tidy3D cloud backend and its cost guard.
- [Geometry and materials](geometry.md): devices, material stacks, angled and leaning walls,
  rib stacks and diagonal anisotropy.
- [API reference](api/solvers.md).

BEEF is released under the Apache License 2.0. If you use it, please [cite the paper](citing.md).
