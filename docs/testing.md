# Testing

```bash
pip install -e ".[dev,eme,gds]"
pytest tests/              # fast tests (no MEEP, no licenses, no cloud), run in CI on every push
pytest tests/ --runslow    # + golden examples and FDTDX runs (real simulations, slow)
```

- **Fast tests.** About 1,130 tests, a few minutes or less. They need meow (`[eme]`) and gdstk
  (`[gds]`) but not MEEP; tests that need an optional backend (MEEP, fdtdx, tidy3d) skip when it
  is missing. Lumerical and Tidy3D are tested against fakes (`lumapi`, `tidy3d.web`), so no
  license, account or FlexCredits are needed.
- **Slow tests** (`@pytest.mark.slow`, about 50) run only with `--runslow`.
- **Golden tests** (`tests/test_golden_examples.py`) run reduced-resolution MEEP / meow
  simulations of `mmi_1x2` (EME, FDTD, hybrid) and `directional_coupler` (hybrid). Each result
  is checked against a recorded reference in `tests/golden/`. Budget about 3 hours serially.
  To regenerate the references, run `python scripts/generate_golden_values.py [target]`.
- **CI** (`.github/workflows/ci.yml`, every push to `main` and every pull request): the fast suite
  on Python 3.11 and 3.12; FDTDX's fast tests with CPU jax; and `mkdocs build --strict` of this
  site. `.github/workflows/slow-tests.yml` runs the golden targets as a parallel matrix, on
  manual trigger: `gh workflow run slow-tests.yml`.
- **FDTDX tests.** `tests/test_fdtdx_solver.py` needs `fdtdx`. Its slow tests run small 3-D
  FDTD runs on CPU.
- **Licensed and cloud runs** are opt-in on top of `--runslow`: `BEEF_LUMERICAL=1` (and
  `BEEF_VARFDTD=1` for a MODE seat) for Lumerical, see [Lumerical tests](lumerical.md#tests);
  `BEEF_TIDY3D=1` for one real Tidy3D run (about 0.03 FlexCredits), see
  [Tidy3D tests](tidy3d.md#tests).
