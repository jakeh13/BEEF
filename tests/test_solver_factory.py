"""make_fdtd_solver: one string picks MEEP / FDTDX / Lumerical with the same shared settings."""
import pytest

from beef import FDTDSolver, FDTDXSolver, LumericalFDTDSolver, make_fdtd_solver
from beef.materials.stack import SOI_160

COMMON = dict(res=30, sim_width=2.5, sim_height=1.6, dpml=0.4, monitor_margin=0.2, material_stack=SOI_160)


@pytest.mark.parametrize("kind,cls", [("meep", FDTDSolver), ("fdtdx", FDTDXSolver),
                                      ("lumerical", LumericalFDTDSolver), ("FDTD", FDTDSolver),
                                      ("lum", LumericalFDTDSolver)])
def test_kinds_share_settings(kind, cls):
    if kind == "fdtdx":
        pytest.importorskip("jax")          # FDTDXSolver needs the [fdtdx] extra
    s = make_fdtd_solver(kind, **COMMON)
    assert type(s) is cls
    assert (s.res, s.sim_width, s.sim_height, s.dpml, s.source_margin, s.monitor_margin) == \
        (30, 2.5, 1.6, 0.4, 0.25, 0.2)
    assert s.material_stack is SOI_160


def test_options_pass_through():
    s = make_fdtd_solver("lumerical", options={"backend": "gpu", "mesh": "auto", "run_mode": "api"})
    assert (s.backend, s.mesh, s.run_mode) == ("gpu", "auto", "api")
    with pytest.raises(TypeError):
        make_fdtd_solver("meep", options={"not_a_setting": 1})


def test_bad_kind_and_source_margin():
    with pytest.raises(ValueError, match="unknown FDTD solver"):
        make_fdtd_solver("openems")
    make_fdtd_solver("meep", source_margin=0.0)
    for k in ("fdtdx", "lumerical", "tidy3d"):
        with pytest.raises(ValueError, match="source_margin"):
            make_fdtd_solver(k, source_margin=0.0)
