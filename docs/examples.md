# Examples

The [`examples/`](https://github.com/jakeh13/BEEF/tree/main/examples) folder has one folder per
device. Each has `python/` scripts and most have matching notebooks in `notebooks/` (not
`mmi_1x4`, `solver_comparison` or `ring_resonator_fdtd`).

| Example | Methods |
|---|---|
| `mmi_1x2` — 1×2 MMI splitter | EME, FDTD, hybrid |
| `mmi_1x4` — 1×4 MMI on 300 nm SiN | EME, FDTD, hybrid |
| `mmi_2x2` — 2×2 MMI (multi-input) | EME, FDTD, hybrid |
| `mmi_2x2_tapered` — waisted 2×2 MMI with per-port tapers | EME, FDTD, hybrid |
| `mmi_4x4_90hybrid` — 167 µm 4×4 MMI 90° optical hybrid | EME, hybrid; FDTD at a 40 µm body (the hybrid-vs-FDTD check) |
| `directional_coupler` | FDTD at one coupling length; hybrid with a 201-point coupling-length sweep and supermode analysis |
| `high_contrast_grating` — HCG waveguide mirror | FDTD |
| `high_contrast_grating_fabry_perot` — HCG Fabry–Perot cavity with a DC tap | hybrid + `beef.network` |
| `ring_resonator` — racetrack ring | FDTD (whole device, 2-D by default), hybrid with closed-form all-pass assembly |
| `solver_comparison` — the 1×2 MMI hybrid with MEEP, FDTDX or Lumerical FDTD sections (`--solver`, `--compare`) | hybrid, `make_fdtd_solver` |

Run one:

```bash
python examples/mmi_1x2/python/mmi_1x2_eme.py
```

The plots and `smatrix.pkl` go to `example_output/<device>/<example>/` next to the repository
checkout (outside it).

`examples/Makefile` runs them under `mpirun -np $(NP)` (default 4), or under `srun --mpi=pmi2`
on PACE Phoenix (detected through `LMOD_SYSHOST`). Targets are per device or per script:

```bash
cd examples
make mmi_1x2                      # mmi_1x2_eme, mmi_1x2_fdtd, mmi_1x2_hybrid
make directional_coupler_hybrid NP=8
```

The shipped `example_sim_cache/` lets every example replay without re-simulating.
