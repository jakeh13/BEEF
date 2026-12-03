# Examples

The [`examples/`](https://github.com/jakeh13/BEEF/tree/main/examples) folder has one folder per
device. Each has `python/` scripts and, except `mmi_1x4`, matching notebooks in `notebooks/`.

| Example | Methods |
|---|---|
| `mmi_1x2` — 1×2 MMI splitter | EME, FDTD, hybrid |
| `mmi_1x4` — 1×4 MMI on 300 nm SiN | EME, FDTD, hybrid |
| `mmi_2x2` — 2×2 MMI (multi-input) | EME, FDTD, hybrid |
| `mmi_2x2_tapered` — waisted 2×2 MMI with per-port tapers | EME, FDTD, hybrid |
| `mmi_4x4_90hybrid` — 167 µm 4×4 MMI 90° optical hybrid | EME, hybrid; FDTD at a 40 µm body (the hybrid-vs-FDTD check) |
| `directional_coupler` | FDTD, FDTD length sweep, hybrid, supermode analysis |
| `high_contrast_grating` — HCG waveguide mirror | FDTD |
| `high_contrast_grating_fabry_perot` — HCG Fabry–Perot cavity with a DC tap | hybrid + `beef.network` |
| `ring_resonator` — racetrack ring | hybrid, closed-form all-pass assembly |
| `solver_comparison` — the 1×2 MMI hybrid with MEEP, FDTDX or Lumerical FDTD sections | hybrid, `make_fdtd_solver` |

Run one:

```bash
python examples/mmi_1x2/python/mmi_1x2_eme.py
```

The plots and `smatrix.pkl` go to `example_output/<device>/<example>/`.

`examples/Makefile` runs them under `mpirun` or `srun`, and auto-detects SLURM:

```bash
cd examples
make mmi_1x2
make directional_coupler_fdtd_sweep SWEEP_INDEX=3
```

The shipped `example_sim_cache/` lets every example replay without re-simulating.
