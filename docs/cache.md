# Simulation cache

Every solve-family method accepts `save_dir`. It is disabled by default, so nothing changes
unless you pass it. When set, each call gets a fingerprint built from:

- the solver's parameters;
- the call's arguments;
- the exact geometry it draws;
- the refractive indices it resolved.

If a run with the same fingerprint is already on disk, it is loaded instead of simulated;
otherwise the new run is saved there.

```python
smat = solver.solve(mmi, wavelengths, port="top", input_mode=1, save_dir="sim_cache")
```

- **Layout.** Each entry is a subfolder named `<solver>_<method>_<geometry>_<hash>` (the hash
  of the fingerprint; older entries named by the bare hash are still found), holding
  `config.json` (human-readable), `result.pkl` and a `geometry.png` preview. `index.jsonl` in
  `save_dir` gets one summary line per entry.
- **Writes are atomic.** The result is written first and the config last, so an interrupted
  write is a cache miss, never a corrupt hit.
- **MPI-safe.** Under MPI the hit is decided collectively, so all ranks either load or
  simulate together.
- **Only what the method reads.** The main solver methods of MEEP, meow EME, Lumerical and
  Tidy3D fingerprint only the solver settings they use (an allowlist per solver and method in
  `beef/cache/config.py`); a method without an allowlist fingerprints every setting. Per-user or per-machine
  settings never enter it: Lumerical's license, install path, `keep_fsp` and export options,
  threads, `run_mode` and MPI settings; Tidy3D's credit limit, task folder, `keep_data` and API key.
  Cached results can therefore be shared between users and machines.
- **Stable keys.** Settings added after entries were written (e.g. `minimum_run_time`,
  `eig_parity`, `y_symmetry` / `z_symmetry`, `mode_polarization`, `region_cell_lengths`) are left
  out of the key while they hold their default, so older entries keep matching; a non-default
  value is a different entry. New Lumerical controls (boundaries, PML, mesh controls, database
  materials, angled walls) likewise enter its key only when set.
- **`cache_only=True`** raises `CacheMissError` instead of simulating. Use it to replay stored
  results on a machine without MEEP.
- **Shipped cache.** The examples share the committed `example_sim_cache/`, so a fresh clone
  replays them without re-simulating. A `.py` script and its notebook fingerprint identically,
  so either can reuse the other's runs.

Known gap: `EMESolver.solve_sweep()` does not use the cache yet. `HybridSolver.solve()`
forwards `save_dir` to every section solver that supports it.
