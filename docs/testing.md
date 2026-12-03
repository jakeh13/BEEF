# Testing

```bash
pytest tests/              # fast unit tests (no MEEP / meow needed), run in CI on every push
pytest tests/ --runslow    # + golden examples and FDTDX runs (real simulations, slow)
```

- **Golden tests** (`tests/test_golden_examples.py`) run reduced-resolution MEEP / meow
  simulations of `mmi_1x2` (EME, FDTD, hybrid) and `directional_coupler` (hybrid). Each result
  is checked against a recorded reference in `tests/golden/`. Budget about 3 hours serially.
  To regenerate the references, run `python scripts/generate_golden_values.py [target]`.
- **CI.** `.github/workflows/slow-tests.yml` runs the golden targets as a parallel matrix, on
  manual trigger: `gh workflow run slow-tests.yml`.
- **FDTDX tests.** `tests/test_fdtdx_solver.py` needs `fdtdx`. Its slow tests run small 3-D
  FDTD runs on CPU.
