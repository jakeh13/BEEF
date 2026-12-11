# FDTDX backend (`FDTDXSolver`)

`beef.FDTDXSolver` runs BEEF's FDTD sections on [FDTDX](https://github.com/ymahlau/fdtdx), a
JAX FDTD code, on GPU, CPU or TPU. It is a drop-in alternative to the MEEP `FDTDSolver`.
It exposes the methods `HybridSolver` uses, with the same signatures, so either solver can
run the FDTD sections of a hybrid chain.

MEEP stays the reference implementation. Use FDTDX where a GPU makes 3-D sections much faster,
and cross-check with MEEP where accuracy matters (see [Validation](#validation)).

## Install

```bash
pip install -e ".[fdtdx]"          # fdtdx>=0.6.3,<0.7 and tidy3d<2.13 (FDTDX's mode solver)
pip install "jax[cuda13]"          # GPU: the jax build matching your CUDA
```

tidy3d is held below 2.13: fdtdx 0.6.3's mode solver rejects the material arrays tidy3d 2.13
passes back ("A mode-solver material array must be 2D isotropic data or have shape (9, Nx, Ny)").

MEEP is not needed for FDTDX-only runs. A hybrid chain with MEEP EME bodies needs both.

## Quick start

```python
import numpy as np
from beef import FDTDXSolver
from beef.geometry.uniform import UniformCrossSection
from beef.materials.stack import SOI_220

g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=0.22)
s = FDTDXSolver(res=50, sim_width=3.0, sim_height=2.0, material_stack=SOI_220,
                output_monitor_centers=[0.0], backend="gpu")
T = s.solve_section(g, np.linspace(1.5, 1.6, 11), -1.0, 1.0, n_modes_in=1, n_modes_out=2)
print(s.grid_alignment(g))   # how far layer faces / edges sit from grid lines (cells)
```

## What it implements

| Method | Notes |
|---|---|
| `solve` | full device, 3-D |
| `solve_section`, `solve_section_multi_length` | same section layout as `FDTDSolver` (`section_fdtd_layout`) |
| `section_mode_beta` / `_details`, `section_mode_neff`, `section_mode_fields` | mode solve on the FDTDX grid (tidy3d) |
| `solve_reflection` | forward / backward overlap on one plane |
| `build_section` | the placed FDTDX scene, for differentiable runs (to-tools-beef `FDTDXDifferentiableSection`) |

Results use BEEF's normalization and phase convention: entries are `conj(a_measured / a_norm)`
and detector modes are put in a fixed gauge. They are cached like MEEP's (`save_dir` /
`cache_only`). The cache key adds the fdtdx version, the source spectrum, the resolved materials
and the layer table.

## Options

| Option | Default | What it does |
|---|---|---|
| `res` | 25 | cells per µm (cubic cells) |
| `backend`, `dtype` | `"gpu"`, `"float32"` | float32 runs with jax x64 switched off inside each call, also when meow has switched it on |
| `material_stack` | `SOI_160` | a plain stack, or a layered one through `fdtdx_layers(wavelength)` (several GDS layers at their own z ranges, e.g. `RibStack`, a partial etch with a conformal coat, or Si plus poly). Angled and leaning walls are drawn as z slices, about one per cell; a diagonally anisotropic core (plain, angled or layered) as an (eps_x, eps_y, eps_z) material |
| `dispersive` | `False` | single-Lorentzian fit per band as an FDTDX `LorentzPole`; plain vertical-wall isotropic stacks only (layered, angled-wall and anisotropic stacks raise; use `False`, frozen at the band mean) |
| `subpixel_smoothing` | `False` | fractional-fill permittivity, diagonal tensor. Plain stacks: x-y supersampled, z exact. Layered stacks: x-y edges only. Recommended for angled walls and off-grid widths; refused with an anisotropic core (fdtdx#400) |
| `subpixel_full_tensor` | `False` | full 3x3 smoothing tensor; needs `tidy3d-extras` (else `ImportError`) |
| `z_align_faces` | `None` | layer-aligned z grid (FDTDX `RectilinearGrid`, x and y uniform): the z line nearest each layer face is moved onto it and the lines between consecutive aligned faces are spread evenly, so every layer is drawn at its exact thickness with equal cells at any resolution. With angled walls every wall-slice face is aligned too, so each cell holds one slice. `None`: on for stacks with angled or leaning walls, off otherwise; a cell thinner than 0.25 nominal cells raises |
| `filter_pol` | `None` | `None` orders modes by Re(neff), like meow; `"te"` / `"tm"` filter |

`solve_section` / `build_section` port options:
- **`excite_port` / `measure_port`** (`PortSpec`, axis `"x"`): explicit source and measure
  apertures, with the same layout as `FDTDSolver`. The excite port's sign picks the launch edge.
- **`measure_ports`** (`build_section`): several output apertures in one simulation, e.g. the two
  outputs of a 1x2 splitter.

## Choosing the grid

The accuracy of an FDTDX run depends mostly on where the layer faces and waveguide edges sit
relative to the grid lines.

- **Layer faces in z.** Without `z_align_faces`, each face snaps to the nearest grid line, so
  a layer can be drawn up to one cell too thick or thin. Either pick `res` so every layer
  thickness is a whole number of cells (`grid_alignment()["z"] == 0`; e.g. res 50 for 160 nm
  and 220 nm cores), or set `z_align_faces=True` (the default for angled walls).

  Measured on a 0.6 x 0.16 µm strip, against a grid-aligned res-50 reference (with
  `z_align_faces`, the in-plane edges were kept on grid lines so only z differs). These numbers
  predate the even spreading of the lines between aligned faces (BEEF #44), which removed the
  odd-sized cell next to each face:

  | res | FDTD β error, uniform → aligned | Mode-index error, uniform → aligned |
  |---|---|---|
  | 30 | 0.077 → 0.023 | 0.048 → 0.030 |
  | 40 | 0.045 → 0.014 | 0.055 → 0.024 |

  The 0.01-0.03 that remains is the first-order error of the abrupt interface. Averaging the
  normal field across the face, as MEEP does, would remove it; FDTDX does not do this in z.
- **Edges in x-y.** Use `subpixel_smoothing=True` for tilted or curved walls and for widths that
  are not whole cells. With it, FDTDX tracks MEEP's subpixel averaging closely:
  - taper phase within 0.01 rad at res 40-50;
  - the staircase error without smoothing is up to ~26x larger.
- **Grid dispersion.** At 20-40 nm cells the FDTD phase runs ahead of the mode solver's β·L by
  roughly (βΔx)²/24. `section_mode_beta` measures the FDTD β, and HybridSolver uses it exactly
  as for MEEP.

## Memory and run time

- Each section runs on one device; there are no MPI groups.
- 3-D sections of a few µm³ at res 70-80 (e.g. a 9 x 6 x 2 µm section, ~100 M cells) exceed
  32 GB GPUs; use 80 GB cards (H100 / A100-80).
- Differentiable runs (to-tools-beef) keep gradient checkpoints. That costs memory roughly in
  proportion to the number of checkpoints (default 20), and `residuals="host"` moves them to
  host RAM.

## Validation

| Check | Status |
|---|---|
| neff vs meow-tidy3d; straight-guide \|S21\| and phase | agrees |
| 2x2 MMI full device vs MEEP, res 20-50 | FDTDX converged; MEEP's res 20 was the outlier |
| hybrid chain with FDTDX sections | relative phases agree with MEEP to 0.1°; absolute section phase differs |
| subpixel smoothing vs MEEP (strip, 12° and 30° tapers) | taper phase within 0.01 rad at res 40-50 |
| `PortSpec` apertures | two parallel strips: \|T\| ≈ 1 through the excited guide, < 0.05 into the other |
| `z_align_faces` | straight strip, table above |
| angled and leaning walls | PACE: a 70° blazed strip raises n_eff by 0.0558-0.0581 (FDTDX and Lumerical, res 40) against meow's exact 0.0562; a 15° lean along x leaves n_eff unchanged |
| `section_mode_beta`, `solve_reflection`, `dispersive` | checked against FDTDX's own mode solver and physics only, not yet against MEEP |

## Limitations

- **Not supported:**
  - 2-D runs;
  - y-normal `PortSpec`s, `y0` / `y1`, measure margins and field capture in `solve_section`;
  - `dispersive=True` with layered stacks, angled walls or an anisotropic core;
  - `subpixel_smoothing` with an anisotropic core (FDTDX keeps only eps_xx at smoothed
    interfaces, fdtdx#400).
- **Not exactly mirror-symmetric.** One isotropic permittivity per cell serves all three
  staggered E components, so a mirrored input differs from a simulated one at first order in
  the cell size: 7-13 % at res 40-20. to-tools-beef's y-mirror reuse checks this and falls back to
  simulating both inputs.
- **Detector windows.** tidy3d puts PEC walls at the detector window edges, so a single-mode
  measured side gets a wider window than MEEP's (see `_measure_width`).
