"""EMESolver(mode_solver="auto"): tidy3d stand-alone, MEEP modes next to MEEP FDTD sections (#39)."""
from beef import EMESolver, FDTDSolver, HybridSolver, SOI_220


def _eme(**kw):
    return EMESolver(num_modes=[4], num_cells=[1], lengths=[1.0], material_stack=SOI_220, **kw)


def _chain(eme):
    f = lambda: FDTDSolver(res=10, material_stack=SOI_220)  # noqa: E731
    return HybridSolver(solvers=[f(), eme, f()], boundaries=[-3, -1, 1, 3], interface_modes=[4, 4])


def test_auto_is_tidy3d_stand_alone():
    assert _eme().mode_solver == "tidy3d"


def test_auto_becomes_meep_next_to_meep_fdtd():
    e = _eme()
    _chain(e)
    assert e.mode_solver == "meep"


def test_explicit_choices_are_kept():
    for choice in ("tidy3d", "meep"):
        e = _eme(mode_solver=choice)
        _chain(e)
        assert e.mode_solver == choice
