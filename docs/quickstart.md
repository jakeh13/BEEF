# Quick start

## A 1×2 MMI with EME

```python
import numpy as np
from beef import MMI, EMESolver, SOI_160, plot_performance

mmi = MMI(
    n_inputs=1, n_outputs=2,
    mm_length=4.5, mm_width=2.0,
    waveguide_width=0.35, taper_length=1.0, taper_width=0.8,
    waveguide_offset=1.0, waveguide_height=0.16,
)

solver = EMESolver(
    num_modes=[1, 5, 12, 5, 1],          # modes per region
    num_cells=[1, 8, 1, 8, 1],           # EME cells per region
    lengths=[0.5, 1.0, 4.5, 1.0, 0.5],   # region lengths (um)
    oxide_width=5.0, oxide_height=1.5, res=40.0,
    material_stack=SOI_160, mode_solver="tidy3d",
)

wavelengths = np.linspace(1.26, 1.36, 11)
smat = solver.solve(mmi, wavelengths, ports=["out_top"], output_idx=1, save_dir="sim_cache")
smat.check_passive()
plot_performance(smat, output_dir="out", title="1x2 MMI splitter (EME)")
```

## The same device as a hybrid cascade

The tapers have strong scattering, so they go to FDTD. The multimode body is uniform, so it
goes to EME. `HybridSolver` cuts the device at the boundaries you give it and chains the
sections:

```python
from beef import FDTDSolver, HybridSolver

fdtd = FDTDSolver(res=30, sim_width=5.0, sim_height=1.5, three_d=True, material_stack=SOI_160)
eme = EMESolver(num_modes=[12], num_cells=[1], lengths=[1.0], oxide_width=5.0, oxide_height=1.5,
                res=40.0, material_stack=SOI_160, mode_solver="meep")

L = mmi.total_length
hybrid = HybridSolver(
    solvers=[fdtd, eme, fdtd],
    boundaries=[-L / 2, -2.0, 2.0, L / 2],   # section edges, device frame (len(solvers) + 1)
    interface_modes=[12, 12],               # modes carried across each interior cut
)
# the output section picks the port; the other sections take no extra arguments
smat = hybrid.solve(mmi, wavelengths, port="out_top", save_dir="sim_cache",
                    geometry_kwargs={2: {"output_idx": 1}})
```

See [The hybrid cascade](hybrid.md) for how sections are excited and chained, and the
`examples/` folder for complete, runnable versions with plots.

## FDTD on a GPU

Swap the FDTD sections to FDTDX:

```python
from beef import FDTDXSolver
fdtd = FDTDXSolver(res=50, sim_width=5.0, sim_height=1.5, material_stack=SOI_160,
                   subpixel_smoothing=True, backend="gpu")
```

See [FDTD on GPU](fdtdx.md) for grid choice and its limitations.
