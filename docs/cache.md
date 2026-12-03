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

- **Layout.** Each entry is a subfolder named by the fingerprint's hash, holding
  `config.json` (human-readable), `result.pkl` and a `geometry.png` preview.
- **Writes are atomic.** The result is written first and the config last, so an interrupted
  write is a cache miss, never a corrupt hit.
- **MPI-safe.** Under MPI the hit is decided collectively, so all ranks either load or
  simulate together.
- **`cache_only=True`** raises `CacheMissError` instead of simulating. Use it to replay stored
  results on a machine without MEEP.
- **Shipped cache.** The examples share the committed `example_sim_cache/`, so a fresh clone
  replays them without re-simulating. A `.py` script and its notebook fingerprint identically,
  so either can reuse the other's runs.

Known gap: `EMESolver.solve_sweep()` does not use the cache yet.
