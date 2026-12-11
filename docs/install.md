# Install

BEEF needs Python 3.11 or newer: meow pulls in jax through sax, and jax no longer ships for 3.10.
BEEF is installed from a clone of the repository (it is not on PyPI). meow and MEEP don't come
from a plain PyPI install, so do steps 1 and 2 first, then install BEEF.

## 1. meow (EME backend), from git

```bash
pip install "meow-sim @ git+https://github.com/gdsfactory/meow.git@b6ba461"
```

`EMESolver(mode_solver="meep")`, which `mode_solver="auto"` (the default) switches to in a
hybrid chain with MEEP FDTD sections, calls `meow.compute_modes_meep`. That function was merged
upstream on 2026-09-16 and is not in any release: with the newest PyPI `meow-sim` (0.15.0) that
path fails on import. The commit is pinned on purpose, so the environment stays reproducible.

## 2. MEEP (FDTD backend), from conda-forge

```bash
conda install -c conda-forge pymeep
```

!!! warning
    PyPI's `meep` is an unrelated project (a task runner). `pip install meep` installs it with
    no error and leaves `import meep` broken. Skip this step if you don't use `FDTDSolver`
    (e.g. EME only, or FDTDX, Lumerical or Tidy3D FDTD sections) or `mode_solver="meep"`.

## 3. BEEF

```bash
pip install -e .              # core (numpy, scipy, matplotlib)
pip install -e ".[gds]"       # + gdstk, for GdsGeometry / load_gds_polygons
pip install -e ".[fdtdx]"     # + FDTDX (JAX FDTD; for a GPU also the matching jax build)
pip install -e ".[tidy3d]"    # + Tidy3D (cloud FDTD on your own account) and trimesh
pip install -e ".[dev,gds]"   # typical development install (pytest)
pip install -e ".[docs]"      # mkdocs, to build this site (mkdocs serve / mkdocs build)
pip install -e ".[all]"       # meow (pinned) + gdstk in one go
```

Ansys Lumerical (`LumericalFDTDSolver`, `LumericalEMESolver`, `EMESolver(mode_solver="lumerical")`)
is not a pip dependency: BEEF uses an existing install and license, see
[FDTD with Lumerical](lumerical.md#requirements).

Check the install:

```bash
python -c "import beef, meow; print(beef.__version__, meow.__version__)"
python -c "import meep; print(meep.__version__)"     # if you did step 2
```

There is no `[fdtd]` extra, because `meep` cannot be expressed as a pip dependency.

!!! note "macOS behind a VPN"
    meep's MPI backend can crash at interpreter exit with `OFI poll failed`. The results are
    unaffected; `tests/conftest.py` sets `FI_PROVIDER=tcp` to avoid it.
