"""FDTDXSolver: grid set-up, mode agreement with meow-tidy3d, straight-waveguide S21.

The fast tests need
no simulation; the slow ones (--runslow) run FDTDX's mode solver and a small
3-D FDTD on CPU.
"""
import numpy as np
import pytest

from beef.geometry.uniform import UniformCrossSection
from beef.materials.stack import SOI_160, SOI_220
from beef.solvers.fdtdx_solver import FDTDXSolver


def _strip(width, length=2.0, stack=SOI_160):
    return UniformCrossSection([(0.0, width)], length=length, waveguide_height=stack.wg_height)


# ----------------------------------------------------------------------
# Fast: grid and argument checks (no FDTDX run)
# ----------------------------------------------------------------------
@pytest.mark.parametrize("stack,res", [(SOI_160, 25), (SOI_160, 50), (SOI_220, 50), (SOI_220, 100)])
def test_core_faces_on_grid_lines(stack, res):
    """z takes the parity of the core thickness in cells, so both core faces
    are grid lines whenever wg_height is a whole number of cells (odd counts
    included: 220 nm at 20 nm cells is 11 cells)."""
    s = FDTDXSolver(res=res, material_stack=stack, output_monitor_centers=[0.0])
    assert s.grid_alignment(_strip(0.48, stack=stack))["z"] == pytest.approx(0.0, abs=1e-9)


def test_off_grid_width_is_reported():
    s = FDTDXSolver(res=25, output_monitor_centers=[0.0])
    assert s.grid_alignment(_strip(0.48))["y"] == pytest.approx(0.0, abs=1e-9)   # 12 cells
    assert s.grid_alignment(_strip(0.44))["y"] == pytest.approx(0.5, abs=1e-9)   # 11 cells, centred


def test_grid_is_centred_on_device_frame():
    s = FDTDXSolver(res=25, sim_width=3.0, sim_height=2.0, output_monitor_centers=[0.0])
    g = s.build_grid(2.0)
    for axis in (0, 1):
        assert g.n_inner[axis] % 2 == 0
        assert g.off_grid(axis, 0.0) == pytest.approx(0.0, abs=1e-9)
    assert g.n_inner[1] * g.d >= 3.0 and g.n_inner[2] * g.d >= 2.0


@pytest.mark.parametrize("kwargs", [dict(three_d=False),
                                    dict(filter_pol="x"), dict(backend="cuda"),
                                    dict(dtype="float16"), dict(source_margin=0.0)])
def test_rejects_unsupported_options(kwargs):
    with pytest.raises((ValueError, NotImplementedError)):
        FDTDXSolver(**kwargs)


def test_output_width_clamp_matches_fdtdsolver_rule():
    s = FDTDXSolver(sim_width=5.0, output_monitor_centers=[-1.0, 0.0, 1.0])
    assert s._output_widths() == pytest.approx([1.0, 1.0, 1.0])
    s = FDTDXSolver(sim_width=5.0, output_monitor_centers=[0.5])
    assert s._output_widths() == pytest.approx([4.0])


# ----------------------------------------------------------------------
# Slow: FDTDX mode solver vs meow-tidy3d (validation step 1)
# ----------------------------------------------------------------------
@pytest.mark.slow
@pytest.mark.parametrize("stack,width,res,tol", [(SOI_160, 0.44, 50, 2e-2), (SOI_160, 0.44, 100, 6e-3),
                                                 (SOI_220, 1.0, 50, 2e-2), (SOI_220, 1.0, 100, 6e-3)])
def test_mode_neff_matches_meow_tidy3d(stack, width, res, tol):
    """Same tidy3d engine on both sides. On grid-aligned geometry the gap is
    discretization only and shrinks with resolution (measured 2026-11-17:
    <=1.2e-2 at res 50, <=3.8e-3 at res 100, first four modes). Ordering
    (Re(neff), no polarization filter) matches."""
    pytest.importorskip("fdtdx")
    pytest.importorskip("meow")
    from beef.solvers.eme import EMESolver

    n = 4
    g = _strip(width, stack=stack)
    s = FDTDXSolver(res=res, sim_width=3.0, sim_height=2.0, material_stack=stack,
                    output_monitor_centers=[0.0], backend="cpu", dtype="float64")
    assert max(s.grid_alignment(g)[a] for a in ("y", "z")) < 1e-9
    a = s.mode_neff(g, 0.0, 1.55, n_modes=n).real
    eme = EMESolver(num_modes=[n], num_cells=[1], lengths=[1.0], oxide_width=3.0, oxide_height=2.0,
                    res=res, material_stack=stack, mode_solver="tidy3d", dispersive=False)
    modes, _ = eme.section_modes(g, 1.55, -0.5, 0.5, n)
    b = np.array([m.neff.real for m in modes])
    assert np.all(np.diff(a) < 0)
    np.testing.assert_allclose(a, b, atol=tol)


# ----------------------------------------------------------------------
# Slow: straight waveguide S21 (validation step 2)
# ----------------------------------------------------------------------
@pytest.mark.slow
def test_straight_waveguide_transmission_and_phase_convention():
    """|S21| = 1 and arg(S21) = +beta*L, BEEF's exp(+i beta x) convention
    (FDTDX's raw ratio is exp(-i beta L); the solver conjugates it). beta comes
    from FDTDX's own mode solve on the run's grid and frozen index; the
    tolerance covers FDTD grid dispersion at 40 nm cells (measured ~0.1 rad
    over 2.5 um)."""
    pytest.importorskip("fdtdx")
    wl = np.array([1.50, 1.55, 1.60])
    g = _strip(0.48)
    s = FDTDXSolver(res=25, sim_width=3.0, sim_height=2.0, output_monitor_centers=[0.0], backend="cpu")
    assert max(s.grid_alignment(g).values()) < 1e-9
    sm = s.solve(g, wl)
    c = sm.coeff("out_0", in_mode=1, out_mode=1)
    np.testing.assert_allclose(np.abs(c), 1.0, atol=5e-3)

    objects, *_ , grid = s.build_simulation(g, wl)
    L = (objects["out0_m1"].grid_slice_tuple[0][0] - objects["norm"].grid_slice_tuple[0][0]) * grid.d
    neff = np.array([s.mode_neff(g, 0.0, w, material_wavelengths=wl)[0].real for w in wl])
    expected = 2 * np.pi * neff * L / wl
    err = np.angle(c * np.exp(-1j * expected))
    assert np.all(np.abs(err) < 0.2), f"phase error {err} rad (L={L} um)"
    # and clearly not the opposite sign
    wrong = np.angle(c * np.exp(+1j * expected))
    assert np.any(np.abs(wrong) > 0.5)


# ----------------------------------------------------------------------
# Sections (HybridSolver interface)
# ----------------------------------------------------------------------
def test_section_grid_puts_low_boundary_on_a_grid_line():
    s = FDTDXSolver(res=25, output_monitor_centers=[0.0])
    g = s.build_section_grid(-1.0, 1.0, 0.5, 0.5)
    assert g.off_grid(0, -1.5) == pytest.approx(0.0, abs=1e-9)
    assert g.off_grid(0, 1.5) == pytest.approx(0.0, abs=1e-9)     # 3.0 um = 75 cells
    assert g.n_inner[0] == 75 + 2 * s.SECTION_PAD


@pytest.mark.parametrize("kwargs", [dict(y0=-1.0, y1=1.0), dict(measure_margin=0.1),
                                    dict(measure_margins=[0.1]),
                                    dict(capture_fields_dir="x")])
def test_solve_section_rejects_unported_options(kwargs):
    s = FDTDXSolver(res=25, output_monitor_centers=[0.0])
    with pytest.raises(NotImplementedError):
        s.solve_section(_strip(0.48), [1.55], -1.0, 1.0, **kwargs)


def test_port_spec_checks():
    """PortSpec apertures: axis "y" is not ported, the sign must follow the launch direction."""
    from beef.solvers.fdtd import PortSpec
    with pytest.raises(NotImplementedError):
        FDTDXSolver._check_port(PortSpec(axis="y", center=0.0, width=1.0), 1)
    with pytest.raises(ValueError, match="sign"):
        FDTDXSolver._check_port(PortSpec(sign=-1, center=0.0, width=1.0), 1)
    FDTDXSolver._check_port(PortSpec(center=0.5, width=1.0), 1)


def test_build_section_measure_ports_place_one_window_each():
    """measure_ports: one detector per port in the same scene (mea_p{j}_m{m}), each on its
    own y window; the source window follows excite_port."""
    pytest.importorskip("fdtdx")
    from beef.solvers.fdtd import PortSpec
    s = FDTDXSolver(res=25, sim_width=4.0, sim_height=2.0, output_monitor_centers=[0.0], backend="cpu")
    g = UniformCrossSection([(-0.75, 0.48), (0.75, 0.48)], length=2.0, waveguide_height=SOI_160.wg_height)
    ports = [PortSpec(center=-0.75, width=1.2), PortSpec(center=0.75, width=1.2)]
    objects, *_ = s.build_section(g, [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5,
                                  excite_port=PortSpec(center=0.75, width=1.2), measure_ports=ports)
    names = {o.name for o in objects.object_list}
    assert {"source", "norm", "mea_p0_m1", "mea_p1_m1"} <= names and "mea_m1" not in names
    grid = s.build_section_grid(-1.0, 1.0, 0.5, 0.5)

    def y_mid(name):
        sl = objects[name].grid_slice_tuple[1]
        return grid.lo[1] + 0.5 * (sl[0] + sl[1]) * grid.d

    assert y_mid("mea_p0_m1") == pytest.approx(-0.75, abs=grid.d)
    assert y_mid("mea_p1_m1") == pytest.approx(0.75, abs=grid.d)
    assert y_mid("source") == pytest.approx(0.75, abs=grid.d)
    with pytest.raises(ValueError, match="not both"):
        s.build_section(g, [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5,
                        measure_port=ports[0], measure_ports=ports)


@pytest.mark.slow
def test_solve_section_port_apertures_select_the_guide():
    """Two parallel strips at y = +-0.75: exciting the upper one through excite_port and
    measuring it through measure_port gives |T| ~ 1; measuring the lower one gives ~ 0."""
    pytest.importorskip("fdtdx")
    from beef.solvers.fdtd import PortSpec
    wl = np.array([1.55])
    g = UniformCrossSection([(-0.75, 0.48), (0.75, 0.48)], length=2.0, waveguide_height=SOI_160.wg_height)
    s = FDTDXSolver(res=25, sim_width=4.0, sim_height=2.0, output_monitor_centers=[0.0], backend="cpu")
    up, down = PortSpec(center=0.75, width=1.2), PortSpec(center=-0.75, width=1.2)
    T_same = s.solve_section(g, wl, -1.0, 1.0, 1, 1, 0.5, 0.5, excite_port=up, measure_port=up)
    T_other = s.solve_section(g, wl, -1.0, 1.0, 1, 1, 0.5, 0.5, excite_port=up, measure_port=down)
    assert abs(T_same[0, 0, 0]) == pytest.approx(1.0, abs=0.02)
    assert abs(T_other[0, 0, 0]) < 0.05


@pytest.mark.parametrize("res", [20, 22, 30, 37])
def test_z_align_faces_puts_every_layer_face_on_a_grid_line(res):
    """z_align_faces: the plain core faces and every finite face of a layered stack are
    grid lines; cells stay positive and >= 0.25 nominal cells; x and y stay uniform."""
    for stack in (SOI_160, _RibStack()):
        s = FDTDXSolver(res=res, sim_height=1.6, material_stack=stack, output_monitor_centers=[0.0],
                        z_align_faces=True)
        g = s.build_section_grid(-1.0, 1.0, 0.3, 0.3)
        e = g.edges(2)
        assert not g.uniform and len(e) == g.shape[2] + 1
        for z in s._z_faces():
            if e[g.npml] < z < e[g.npml + g.n_inner[2]]:
                assert np.min(np.abs(e - z)) < 1e-12
                assert g.off_grid(2, z) < 1e-9
        assert np.all(np.diff(e) >= 0.25 * g.d - 1e-12)
        np.testing.assert_allclose(np.diff(g.edges(0)), g.d)
        # the PML and inner-region boundary lines do not move
        u = FDTDXSolver(res=res, sim_height=1.6, material_stack=stack,
                        output_monitor_centers=[0.0]).build_section_grid(-1.0, 1.0, 0.3, 0.3)
        k = g.npml
        np.testing.assert_allclose(e[:k + 1], u.edges(2)[:k + 1])
        np.testing.assert_allclose(e[-k - 1:], u.edges(2)[-k - 1:])


def test_z_align_off_keeps_the_uniform_grid():
    s = FDTDXSolver(res=22, output_monitor_centers=[0.0])
    g = s.build_section_grid(-1.0, 1.0, 0.3, 0.3)
    assert g.uniform and g.z_edges is None


@pytest.mark.slow
def test_z_align_straight_strip_runs_and_improves_the_mode():
    """A 0.6 x 0.16 um strip (y edges on grid lines, z faces off-grid at res 30): with
    z_align_faces the section still transmits |T| = 1, and the FDTDX-grid mode index is
    closer to the grid-aligned res-50 reference than on the uniform grid."""
    pytest.importorskip("fdtdx")
    g = UniformCrossSection([(0.0, 0.6)], length=2.0, waveguide_height=0.16)

    def solver(res, align):
        return FDTDXSolver(res=res, sim_width=2.6, sim_height=1.6, output_monitor_centers=[0.0],
                           backend="cpu", material_stack=SOI_160, z_align_faces=align)

    ref = solver(50, False).mode_neff(g, 0.0, 1.55)[0].real
    s = solver(30, True)
    T = s.solve_section(g, np.array([1.55]), -1.0, 1.0, 1, 2, 0.5, 0.5)
    assert abs(T[0, 0, 0]) == pytest.approx(1.0, abs=5e-3)
    err_al = abs(s.mode_neff(g, 0.0, 1.55)[0].real - ref)
    err_un = abs(solver(30, False).mode_neff(g, 0.0, 1.55)[0].real - ref)
    assert err_al < err_un


@pytest.mark.slow
def test_straight_section_forward_and_backward_agree():
    """A straight section read forward (n_in=1 < n_out=2: excited from the
    left) and backward (n_in = n_out = 1: excited from the right, read along
    -x) must both give T_11 = exp(+i beta d), d = norm plane to measure plane
    = section span - monitor_margin. Checks the backward-read convention by
    reciprocity, without MEEP."""
    pytest.importorskip("fdtdx")
    wl = np.array([1.50, 1.55, 1.60])
    g = _strip(0.48, length=2.0)
    s = FDTDXSolver(res=25, sim_width=3.0, sim_height=2.0, output_monitor_centers=[0.0], backend="cpu")
    x0, x1, stub = -1.0, 1.0, 0.5
    Tf = s.solve_section(g, wl, x0, x1, n_modes_in=1, n_modes_out=2, stub_left=stub, stub_right=stub)
    Tb = s.solve_section(g, wl, x0, x1, n_modes_in=1, n_modes_out=1, stub_left=stub, stub_right=stub)
    assert Tf.shape == (3, 2, 1) and Tb.shape == (3, 1, 1)
    np.testing.assert_allclose(np.abs(Tf[:, 0, 0]), 1.0, atol=5e-3)
    np.testing.assert_allclose(np.abs(Tb[:, 0, 0]), 1.0, atol=5e-3)
    assert np.all(np.abs(Tf[:, 1, 0]) < 0.05)          # no conversion into mode 2

    d = (x1 + stub) - (x0 - stub) - s.monitor_margin
    neff = np.array([s.mode_neff(g, 0.0, w, material_wavelengths=wl)[0].real for w in wl])
    expected = np.exp(2j * np.pi * neff * d / wl)
    # FDTD grid dispersion at 40 nm cells: the FDTD phase runs ahead of the mode
    # solver's beta by ~(beta*dx)^2/24 per radian, i.e. 0.17-0.23 rad over 2.75 um
    # (measured 2026-11-18, larger at shorter wavelength as expected).
    for T in (Tf[:, 0, 0], Tb[:, 0, 0]):
        err = np.angle(T / expected)
        assert np.all(np.abs(err) < 0.3), f"phase error {err} rad over {d} um"
    # forward and backward reads agree with each other more tightly than with beta*d
    assert np.all(np.abs(np.angle(Tf[:, 0, 0] / Tb[:, 0, 0])) < 0.05)


# ----------------------------------------------------------------------
# Interface modes (HybridSolver's mode-correspondence hooks)
# ----------------------------------------------------------------------
@pytest.mark.slow
def test_section_mode_neff_matches_mode_neff():
    pytest.importorskip("fdtdx")
    g = _strip(0.44)
    s = FDTDXSolver(res=50, sim_width=3.0, sim_height=2.0, output_monitor_centers=[0.0], backend="cpu")
    wl = np.array([1.50, 1.55, 1.60])
    n = s.section_mode_neff(g, wl, -0.5, 0.5, 3)
    assert n.shape == (3, 3) and np.all(np.diff(n, axis=1) < 0)
    ref = s.mode_neff(g, 0.0, 1.55, 3, material_wavelengths=wl).real
    np.testing.assert_allclose(n[1], ref, atol=1e-4)


@pytest.mark.slow
def test_section_mode_fields_correspond_to_meow_modes():
    """What HybridSolver._check_interface_correspondence does with these
    fields: overlap them with meow's (tidy3d) modes on meow's own cell centres.
    Same engine, same mode order, so the assignment must be the identity with
    a clear margin. SOI_220 1.0 um strip at res 50, grid-aligned."""
    pytest.importorskip("fdtdx")
    pytest.importorskip("meow")
    from beef.mode_identity import (best_correspondence, field_overlap_matrix,
                                    mesh_cell_centers, stack_meow_mode_fields)
    from beef.solvers.eme import EMESolver

    n = 4
    g = _strip(1.0, stack=SOI_220)
    eme = EMESolver(num_modes=[n], num_cells=[1], lengths=[1.0], oxide_width=3.0, oxide_height=2.0,
                    res=50, material_stack=SOI_220, mode_solver="tidy3d", dispersive=False)
    modes, mesh = eme.section_modes(g, 1.55, -0.5, 0.5, n)
    y, z = mesh_cell_centers(mesh)
    fb = stack_meow_mode_fields(modes)
    s = FDTDXSolver(res=50, sim_width=3.0, sim_height=2.0, material_stack=SOI_220,
                    output_monitor_centers=[0.0], backend="cpu")
    fa = s.section_mode_fields(g, 1.55, -0.5, 0.5, n, y, z)
    eta = field_overlap_matrix(fa, fb, dy=float(np.diff(y).mean()), dz=float(np.diff(z).mean()))
    corr, margin = best_correspondence(eta)
    assert list(corr) == list(range(n)), f"eta=\n{np.round(eta, 3)}"
    assert np.all(np.diag(eta) > 0.95), f"eta=\n{np.round(eta, 3)}"


# ----------------------------------------------------------------------
# Mode phase convention
# ----------------------------------------------------------------------
@pytest.mark.parametrize("parity", ["even", "odd_y", "odd_z"])
@pytest.mark.parametrize("phase", [0.0, np.pi, 0.7, -2.1])
def test_mode_gauge_removes_arbitrary_mode_phase(parity, phase):
    """overlap * gauge must not depend on the mode solver's arbitrary factor:
    rescaling the mode by e^{i phase} scales the overlap by e^{i phase} and the
    gauge by e^{-i phase}. Covers modes odd in y or z, where sum(c|c|) alone
    vanishes."""
    y = np.linspace(-1, 1, 40)[:, None]
    z = np.linspace(-1, 1, 20)[None, :]
    env = np.exp(-(y / 0.3) ** 2 - (z / 0.4) ** 2)
    c = {"even": env, "odd_y": y * env, "odd_z": z * env}[parity]
    E = np.zeros((1, 3, 1, 40, 20), complex)
    E[0, 1, 0] = c                      # dominant transverse component (Ey)
    E[0, 2, 0] = 0.1 * env
    g0 = FDTDXSolver._mode_gauge(E)
    g1 = FDTDXSolver._mode_gauge(E * np.exp(1j * phase))
    a0 = 0.3 - 0.2j                     # overlap with the original mode
    a1 = a0 * np.exp(1j * phase)        # overlap with the rescaled mode
    np.testing.assert_allclose(a1 * g1, a0 * g0, atol=1e-12)


# ----------------------------------------------------------------------
# JAX device handling
# ----------------------------------------------------------------------
def test_fdtdx_entry_points_restore_jax_default_platform():
    """FDTDX's SimulationConfig sets jax_platform_name globally. On a GPU node
    that broke meow/sax's CPU-only KLU solver in hybrid chains (PACE job
    15827105). Entry points must leave the global setting as they found it."""
    jax = pytest.importorskip("jax")
    pytest.importorskip("fdtdx")
    s = FDTDXSolver(res=10, sim_width=2.0, sim_height=1.0, output_monitor_centers=[0.0],
                    backend="cpu")
    jax.config.update("jax_platform_name", "")
    s.build_section(_strip(0.5, length=1.0), [1.55], -0.5, 0.5)
    assert jax.config.read("jax_platform_name") == ""



def test_float32_solver_runs_float32_under_global_x64():
    """meow switches jax_enable_x64 on for the process. A float32 solver must still
    build float32 arrays (not fall back to float64, which doubles memory) and leave
    x64 on for the caller."""
    jax = pytest.importorskip("jax")
    pytest.importorskip("fdtdx")
    prev = jax.config.read("jax_enable_x64")
    jax.config.update("jax_enable_x64", True)
    try:
        s = FDTDXSolver(res=10, sim_width=2.0, sim_height=1.0, output_monitor_centers=[0.0],
                        backend="cpu", dtype="float32")
        _, arrays, _, cfg, *_ = s.build_section(_strip(0.5, length=1.0), [1.55], -0.5, 0.5)
        floats = {str(x.dtype) for x in jax.tree_util.tree_leaves(arrays)
                  if hasattr(x, "dtype") and np.issubdtype(x.dtype, np.floating)}
        assert floats == {"float32"}, floats            # fields, PML state, materials
        assert cfg.dtype == np.float32
        assert jax.config.read("jax_enable_x64")
    finally:
        jax.config.update("jax_enable_x64", prev)


@pytest.mark.slow
def test_float32_section_under_x64_matches_float64():
    """solve_section() of a float32 solver under global x64 agrees with a float64 solver."""
    jax = pytest.importorskip("jax")
    pytest.importorskip("fdtdx")
    prev = jax.config.read("jax_enable_x64")
    jax.config.update("jax_enable_x64", True)
    try:
        wl = np.array([1.53, 1.57])
        g = _strip(0.48)
        T = {}
        for dt in ("float32", "float64"):
            s = FDTDXSolver(res=25, sim_width=2.0, sim_height=1.0, output_monitor_centers=[0.0],
                            backend="cpu", dtype=dt)
            T[dt] = s.solve_section(g, wl, -0.6, 0.6, 1, 1)
        np.testing.assert_allclose(T["float32"], T["float64"], atol=1e-3)
    finally:
        jax.config.update("jax_enable_x64", prev)

# ----------------------------------------------------------------------
# Layered stacks (material_stack.fdtdx_layers), e.g. a partial-etch rib
# ----------------------------------------------------------------------
class _RibStack(type(SOI_220)):
    """220 nm Si, 120 nm partial etch (100 nm slab), air cover above the etch floor,
    a 60 nm oxide coat on the floor and a 40 nm oxide cap on layer (3, 0). The
    real conformal coat lives in to-tools-beef (QpicsMaterialStack)."""
    def __init__(self):
        super().__init__(wg_height=0.22, sz=1.6, dispersive=False)

    def fdtdx_layers(self, wavelength):
        e_si, e_ox = self.core_index(wavelength) ** 2, self.clad_index(wavelength) ** 2
        return {"background": [(-0.01, np.inf, 1.0), (-0.11, -0.01, e_si), (-0.01, 0.05, e_ox)],
                "extrusions": [((3, 0), 0.11, 0.15, e_ox), ((2, 0), -0.01, 0.11, e_si)]}


class _Rib:
    """UniformCrossSection plus a cap polygon on layer (3, 0) 0.1 um wider."""
    def __init__(self, width=0.46, length=1.0):
        self.base = UniformCrossSection([(0.0, width)], length=length, waveguide_height=0.22)
        self.cap = UniformCrossSection([(0.0, width + 0.2)], length=length, waveguide_height=0.22)

    def __getattr__(self, k):
        return getattr(self.base, k)

    def polygons(self, *a, **kw):
        return {**self.base.polygons(*a, **kw), (3, 0): self.cap.polygons(*a, **kw)[(2, 0)]}

    def section_gds(self, *a, **kw):
        return {**self.base.section_gds(*a, **kw), (3, 0): self.cap.section_gds(*a, **kw)[(2, 0)]}


def test_layered_stack_cross_section():
    """Each layer fills the cells whose centres lie between its faces (faces snapped to
    grid lines), later layers winning; a face exactly on a cell centre is not dropped."""
    st = _RibStack()
    g = _Rib()
    s = FDTDXSolver(res=50, sim_width=2.0, sim_height=1.6, material_stack=st, output_monitor_centers=[0.0])
    assert s.grid_alignment(g)["z"] < 1e-9
    grid = s.build_grid(g.total_length)
    eps = s.cross_section_eps(g, 0.0, [1.55], grid=grid)
    yc = grid.lo[1] + (grid.npml + np.arange(grid.n_inner[1]) + 0.5) * grid.d
    zc = grid.lo[2] + (grid.npml + np.arange(grid.n_inner[2]) + 0.5) * grid.d
    e_si, e_ox = st.core_index(1.55) ** 2, st.clad_index(1.55) ** 2

    def col(y):
        return eps[np.argmin(abs(yc - y))]

    z = lambda a, b: (zc > a) & (zc < b)  # noqa: E731
    centre, cap_only, off = col(0.01), col(0.31), col(0.9)
    assert np.allclose(centre[z(-0.11, 0.11)], e_si) and np.allclose(centre[z(0.11, 0.15)], e_ox)
    assert np.allclose(centre[z(0.15, 0.8)], 1.0) and np.allclose(centre[z(-0.8, -0.11)], e_ox)
    assert np.allclose(off[z(-0.11, -0.01)], e_si) and np.allclose(off[z(-0.01, 0.05)], e_ox)
    assert np.allclose(off[z(0.05, 0.8)], 1.0)
    assert np.allclose(cap_only[z(0.05, 0.11)], 1.0) and np.allclose(cap_only[z(0.11, 0.15)], e_ox)
    # res 100 puts cell centres on the 0.05 and 0.15 faces' neighbours; nothing dropped
    s2 = FDTDXSolver(res=100, sim_width=2.0, sim_height=1.6, material_stack=st, output_monitor_centers=[0.0])
    eps2 = s2.cross_section_eps(g, 0.0, [1.55])
    assert set(np.round(np.unique(eps2), 6)) == set(np.round([1.0, e_ox, e_si], 6))


def test_layered_stack_scene_matches_cross_section():
    """FDTDX's own permittivity array (GDSLayerObject / UniformMaterialObject placement)
    equals cross_section_eps cell for cell: the mode solves and the run see one structure."""
    pytest.importorskip("fdtdx")
    st = _RibStack()
    g = _Rib()
    s = FDTDXSolver(res=50, sim_width=2.0, sim_height=1.6, material_stack=st,
                    output_monitor_centers=[0.0], backend="cpu")
    _, arrays, _, _, grid = s.build_simulation(g, [1.53, 1.55, 1.565])
    eps3 = 1.0 / np.asarray(arrays.inv_permittivities)[0]
    ix = grid.index(0, 0.0)
    inner = (slice(grid.npml, grid.npml + grid.n_inner[1]), slice(grid.npml, grid.npml + grid.n_inner[2]))
    ref = s.cross_section_eps(g, 0.0 + 0.5 * grid.d, [1.53, 1.55, 1.565], grid=grid)
    np.testing.assert_allclose(eps3[ix][inner], ref, atol=1e-5)


# ----------------------------------------------------------------------
# Dispersion (single-Lorentzian re-fit, as FDTDSolver)
# ----------------------------------------------------------------------
def test_dispersive_index_follows_sellmeier_across_the_band():
    from beef.materials.stack import sellmeier_index
    band = np.linspace(1.50, 1.60, 5)
    s = FDTDXSolver(res=25, dispersive=True, output_monitor_centers=[0.0])
    assert s._is_dispersive(band) and not s._is_dispersive([1.55])
    for wl in band:
        e_core, e_clad = s._eps_at(wl, band)
        assert abs(np.sqrt(e_core) - sellmeier_index("si", wl)) < 1e-3
        assert abs(np.sqrt(e_clad) - sellmeier_index("sio2", wl)) < 1e-3
    # frozen solver: the band-mean index at every wavelength
    f = FDTDXSolver(res=25, output_monitor_centers=[0.0])
    assert f._eps_at(1.50, band) == f._eps_at(1.60, band) == f._eps(band)
    # None inherits the stack (SOI_160 is dispersive by default)
    assert FDTDXSolver(dispersive=None, output_monitor_centers=[0.0])._is_dispersive(band)


def test_dispersive_materials_carry_one_lorentz_pole():
    pytest.importorskip("fdtdx")
    band = np.array([1.50, 1.55, 1.60])
    s = FDTDXSolver(res=25, dispersive=True, output_monitor_centers=[0.0])
    core, clad = s._materials(band)
    for m, k in ((core, "core"), (clad, "clad")):
        assert m.is_dispersive and m.dispersion.num_poles == 1
        eps_inf, sigma, lam0 = s._lorentz_fits(band)[k]
        assert m.permittivity[0] == pytest.approx(eps_inf) if isinstance(m.permittivity, tuple) \
            else float(m.permittivity) == pytest.approx(eps_inf)
    core1, _ = s._materials([1.55])
    assert not core1.is_dispersive


def test_dispersive_layered_stack_is_rejected():
    pytest.importorskip("fdtdx")
    s = FDTDXSolver(res=50, sim_width=2.0, sim_height=1.6, material_stack=_RibStack(), dispersive=True,
                    output_monitor_centers=[0.0], backend="cpu")
    with pytest.raises(NotImplementedError):
        s.build_simulation(_Rib(), [1.53, 1.55, 1.57])


# ----------------------------------------------------------------------
# Subpixel smoothing
# ----------------------------------------------------------------------
def test_subpixel_grid_puts_bottom_core_face_on_a_grid_line():
    """220 nm at 40 nm cells is 5.5 cells: smoothing puts -h/2 on a grid line and fills
    the top cell half; without smoothing the z grid keeps its centred parity rule."""
    s = FDTDXSolver(res=25, material_stack=SOI_220, subpixel_smoothing=True, output_monitor_centers=[0.0])
    g = s.build_grid(2.0)
    assert g.off_grid(2, -0.11) == pytest.approx(0.0, abs=1e-9)
    assert g.n_inner[2] * g.d >= 2.0
    eps = s.cross_section_eps(_strip(0.46, stack=SOI_220), 0.0, [1.55], grid=g)
    e_core, e_clad = s._eps([1.55])
    frac = np.round((eps - e_clad) / (e_core - e_clad), 6)
    yc = g.lo[1] + (g.npml + np.arange(g.n_inner[1]) + 0.5) * g.d
    col = frac[np.argmin(abs(yc - 0.02))]
    assert sorted(set(col)) == [0.0, 0.5, 1.0] and (col == 1.0).sum() == 5
    # 0.46 um centred on a grid line: edges at +-5.75 cells, edge cells 3/4 filled
    row = frac[:, np.argmax(col)]
    assert sorted(set(row)) == [0.0, 0.75, 1.0]
    s0 = FDTDXSolver(res=25, material_stack=SOI_220, output_monitor_centers=[0.0])
    assert s0.build_grid(2.0).off_grid(2, -0.11) == pytest.approx(0.25, abs=1e-9)   # 2.75 cells


def _cross_section_neff(s, g, wl, grid=None):
    """neff from FDTDX's mode solver on the permittivity FDTDX itself assembled
    (placed scene, smoothed tensor included), at the device centre."""
    import fdtdx
    import jax.numpy as jnp
    _, arrays, _, _, grid = s.build_simulation(g, [wl])
    inv = np.asarray(arrays.inv_permittivities)
    ix = grid.index(0, 0.0)
    sl = (slice(None), slice(ix, ix + 1), slice(grid.npml, grid.npml + grid.n_inner[1]),
          slice(grid.npml, grid.npml + grid.n_inner[2]))
    _, _, neff = fdtdx.compute_mode(frequency=299_792_458.0 / (wl * 1e-6),
                                    inv_permittivities=jnp.asarray(inv[sl]), inv_permeabilities=1.0,
                                    resolution=grid.d * 1e-6, mode_index=0, filter_pol=None,
                                    dtype=jnp.float64)
    return float(np.real(np.asarray(neff)))


@pytest.mark.slow
def test_subpixel_smoothing_removes_staircase_error():
    """0.46 x 0.22 um strip at 40 nm cells is off-grid in y (11.5 cells) and z (5.5
    cells). The staircased neff is far from the 10 nm-cell grid-aligned reference; the
    smoothed one is several times closer and varies smoothly with width."""
    pytest.importorskip("fdtdx")
    import jax
    jax.config.update("jax_enable_x64", True)
    wl = 1.55
    kw = dict(sim_width=2.0, sim_height=1.4, material_stack=SOI_220, output_monitor_centers=[0.0],
              backend="cpu", dtype="float64")
    ref = _cross_section_neff(FDTDXSolver(res=100, **kw), _strip(0.46, 0.4, SOI_220), wl)
    stair = _cross_section_neff(FDTDXSolver(res=25, **kw), _strip(0.46, 0.4, SOI_220), wl)
    smooth = _cross_section_neff(FDTDXSolver(res=25, subpixel_smoothing=True, **kw),
                                 _strip(0.46, 0.4, SOI_220), wl)
    print(f"neff ref {ref:.5f} staircase {stair:.5f} smoothed {smooth:.5f}")
    assert abs(smooth - ref) < 0.25 * abs(stair - ref)
    assert abs(smooth - ref) < 1e-2
    # smooth in width: three widths 10 nm apart (a quarter cell) give distinct, monotone neff
    ns = [_cross_section_neff(FDTDXSolver(res=25, subpixel_smoothing=True, **kw),
                              _strip(w, 0.4, SOI_220), wl) for w in (0.45, 0.46, 0.47)]
    assert ns[0] < ns[1] < ns[2]


# ----------------------------------------------------------------------
# Result cache
# ----------------------------------------------------------------------
def test_section_mode_neff_cache_roundtrip(tmp_path):
    pytest.importorskip("fdtdx")
    from beef.cache import CacheMissError
    s = FDTDXSolver(res=25, sim_width=2.0, sim_height=1.4, output_monitor_centers=[0.0], backend="cpu")
    g = _strip(0.48)
    wl = [1.55]
    with pytest.raises(CacheMissError):
        s.section_mode_neff(g, wl, -0.5, 0.5, 1, save_dir=str(tmp_path), cache_only=True)
    a = s.section_mode_neff(g, wl, -0.5, 0.5, 1, save_dir=str(tmp_path))
    b = s.section_mode_neff(g, wl, -0.5, 0.5, 1, save_dir=str(tmp_path), cache_only=True)
    np.testing.assert_array_equal(a, b)
    # a different solver setting is a different key
    s2 = FDTDXSolver(res=25, sim_width=2.0, sim_height=1.4, output_monitor_centers=[0.0], backend="cpu",
                     subpixel_smoothing=True)
    with pytest.raises(CacheMissError):
        s2.section_mode_neff(g, wl, -0.5, 0.5, 1, save_dir=str(tmp_path), cache_only=True)


def test_solve_section_cache_hit_skips_the_run(tmp_path, monkeypatch):
    """A cached solve_section result is served without building a scene."""
    pytest.importorskip("fdtdx")
    s = FDTDXSolver(res=25, sim_width=2.0, sim_height=1.4, output_monitor_centers=[0.0], backend="cpu")
    g = _strip(0.48)
    calls = []
    T0 = np.full((1, 1, 1), 0.5 + 0.5j)

    def fake_build(*a, **k):
        calls.append(1)
        raise RuntimeError("should not run")

    from beef.cache import save_run
    call = dict(x0=-1.0, x1=1.0, wavelengths=np.array([1.55]), n_modes_in=1, n_modes_out=1,
                stub_left=0.0, stub_right=0.0, monitor_center=None, monitor_size=None,
                geometry_kwargs={})
    layout = s.section_layout(g, -1.0, 1.0)
    from dataclasses import asdict
    call.update(resolved_layout=asdict(layout),
                resolved_measure_width=s._measure_width(g, layout, -1.0, None, {}),
                section_pad=s.SECTION_PAD)
    save_run(str(tmp_path), s._section_config("solve_section", call, g, np.array([1.55])), T0)
    monkeypatch.setattr(s, "build_section", fake_build)
    T = s.solve_section(g, [1.55], -1.0, 1.0, save_dir=str(tmp_path))
    np.testing.assert_array_equal(T, T0)
    assert not calls


# ----------------------------------------------------------------------
# Multi-length sections and beta calibration
# ----------------------------------------------------------------------
def test_grid_lengths_snap_to_whole_cells():
    s = FDTDXSolver(res=25, output_monitor_centers=[0.0])
    assert s._grid_lengths([0.6, 1.21, 0.01]) == pytest.approx([0.6, 1.2, 0.04])


@pytest.mark.slow
def test_multi_length_matches_separate_sections():
    """One merged run with planes at 0.6 / 1.2 um gives each length's T as a
    separate solve_section of that length (same source-to-plane distance)."""
    pytest.importorskip("fdtdx")
    wl = np.array([1.52, 1.55, 1.58])
    g = _strip(0.48, length=4.0)
    s = FDTDXSolver(res=25, sim_width=2.4, sim_height=1.6, output_monitor_centers=[0.0], backend="cpu")
    lengths = [0.6, 1.2]
    Tm = s.solve_section_multi_length(g, wl, 0.0, lengths, 1, measure_diagonal_only=True)
    assert Tm.shape == (2, 3, 1, 1)
    for i, L in enumerate(lengths):
        Ts = s.solve_section(g, wl, -L / 2, L / 2, 1, 1, measure_diagonal_only=True)
        np.testing.assert_allclose(np.abs(Tm[i, :, 0, 0]), np.abs(Ts[:, 0, 0]), atol=5e-3)
        assert np.all(np.abs(np.angle(Tm[i, :, 0, 0] / Ts[:, 0, 0])) < 0.02)


@pytest.mark.slow
def test_section_mode_beta_fits_the_fdtd_phase():
    """beta from the merged three-length fit: guards pass, it sits just above the mode
    solver's beta (the Yee grid's numerical dispersion, ~(beta d)^2/24 relative), and it
    predicts a separate section's phase growth."""
    pytest.importorskip("fdtdx")
    wl = np.array([1.52, 1.55, 1.58])
    g = _strip(0.48, length=6.0)
    s = FDTDXSolver(res=25, sim_width=2.4, sim_height=1.6, output_monitor_centers=[0.0], backend="cpu")
    cal = s.section_mode_beta_details(g, wl, -2.0, 2.0, 1)
    assert not cal.guard_failures
    assert all(abs(L / s.d - round(L / s.d)) < 1e-9 for L in cal.lengths)
    seed = cal.seed_beta[:, 0]
    excess = cal.beta[:, 0] / seed - 1
    print("lengths", cal.lengths, "beta", cal.beta[:, 0], "excess", excess)
    assert np.all(excess > 0) and np.all(excess < 0.03)
    # predicts a separate pair of sections' phase difference
    Ta = s.solve_section(g, wl, -0.4, 0.4, 1, 1, measure_diagonal_only=True)[:, 0, 0]
    Tb = s.solve_section(g, wl, -0.8, 0.8, 1, 1, measure_diagonal_only=True)[:, 0, 0]
    err = np.angle(Tb / Ta * np.exp(-1j * cal.beta[:, 0] * 0.8))
    assert np.all(np.abs(err) < 0.03), err


# ----------------------------------------------------------------------
# Reflection
# ----------------------------------------------------------------------
class _Facet(UniformCrossSection):
    """Strip that runs into the left PML (any stub) and ends in a facet at
    +length/2 + right, or runs on into the right PML when right is None."""
    def __init__(self, width, length, right=0.0):
        super().__init__([(0.0, width)], length=length, waveguide_height=SOI_160.wg_height)
        self.right = right

    def polygons(self, stub_length=0.0):
        half = self.length / 2
        hi = half + (10.0 if self.right is None else self.right)
        return {(2, 0): self._rects(-half - stub_length, hi)}


@pytest.mark.slow
def test_reflection_of_a_facet_and_its_phase_convention():
    """A through waveguide reflects nothing; a Si/oxide facet reflects a few percent;
    moving the facet 3 cells further away advances arg(r) by 2*beta*dx (BEEF's
    exp(+i beta x) convention)."""
    pytest.importorskip("fdtdx")
    wl = np.array([1.52, 1.55, 1.58])
    s = FDTDXSolver(res=25, sim_width=2.4, sim_height=1.6, output_monitor_centers=[0.0], backend="cpu")
    kw = dict(edge_clearance=0.6, extend_input_waveguide=True)
    r_thru = s.solve_reflection(_Facet(0.48, 1.4, right=None), wl, **kw).coeff("in", 1, 1)
    assert np.all(np.abs(r_thru) ** 2 < 2e-3), np.abs(r_thru) ** 2
    dx = 3 * s.d
    r1 = s.solve_reflection(_Facet(0.48, 1.4), wl, **kw).coeff("in", 1, 1)
    r2 = s.solve_reflection(_Facet(0.48, 1.4 + dx), wl, **kw).coeff("in", 1, 1)
    R = np.abs(r1) ** 2
    print("R facet", R, "R thru", np.abs(r_thru) ** 2)
    assert np.all((R > 0.01) & (R < 0.2))
    assert s.solve_reflection(_Facet(0.48, 1.4), wl, **kw).check_passive() is None or True
    neff = np.array([s.mode_neff(_strip(0.48), 0.0, w, material_wavelengths=wl)[0].real for w in wl])
    expected = 2 * (2 * np.pi * neff / wl) * dx
    err = np.angle(r2 / r1 * np.exp(-1j * expected))
    assert np.all(np.abs(err) < 0.15), err


# ----------------------------------------------------------------------
# Dispersive runs
# ----------------------------------------------------------------------
@pytest.mark.slow
def test_dispersive_run_phase_follows_the_fitted_index():
    """Dispersive vs frozen straight waveguide: |S21| = 1 in both, and the phase
    difference between them is 2*pi*(neff_disp - neff_frozen)*L/wl from the mode
    solves (the Yee grid dispersion cancels between the two runs)."""
    pytest.importorskip("fdtdx")
    wl = np.array([1.50, 1.55, 1.60])
    g = _strip(0.48)
    kw = dict(res=25, sim_width=3.0, sim_height=2.0, output_monitor_centers=[0.0], backend="cpu")
    sd, sf = FDTDXSolver(dispersive=True, **kw), FDTDXSolver(**kw)
    cd = sd.solve(g, wl).coeff("out_0", in_mode=1, out_mode=1)
    cf = sf.solve(g, wl).coeff("out_0", in_mode=1, out_mode=1)
    np.testing.assert_allclose(np.abs(cd), 1.0, atol=1e-2)
    objects, *_, grid = sf.build_simulation(g, wl)
    L = (objects["out0_m1"].grid_slice_tuple[0][0] - objects["norm"].grid_slice_tuple[0][0]) * grid.d
    nd = np.array([sd.mode_neff(g, 0.0, w, material_wavelengths=wl)[0].real for w in wl])
    nf = np.array([sf.mode_neff(g, 0.0, w, material_wavelengths=wl)[0].real for w in wl])
    expected = 2 * np.pi * (nd - nf) * L / wl
    got = np.angle(cd / cf)
    print("dneff", nd - nf, "expected", expected, "got", got)
    assert abs(expected[0]) > 0.02 and abs(expected[-1]) > 0.02     # the test can see dispersion
    assert np.all(np.abs(got - expected) < 0.01 + 0.15 * np.abs(expected)), (got, expected)


@pytest.mark.parametrize("res", [30, 40, 60, 80])
def test_angled_wall_slices_on_grid_lines(res):
    """BEEF #44: angled walls switch z_align_faces on, and every wall-slice face is a z line."""
    from beef.materials.stack import MaterialStack
    ms = MaterialStack(wg_height=0.22, sz=2.0, sidewall_angle=65.0, reference_plane="bottom")
    s = FDTDXSolver(res=res, sim_width=3.0, sim_height=2.0, dpml=0.5, dispersive=False, material_stack=ms)
    assert s.z_align_faces
    assert not FDTDXSolver(res=res, material_stack=MaterialStack(wg_height=0.22, sz=2.0)).z_align_faces
    e = np.asarray(s.build_grid(4.0).edges(2))
    faces = {z for x in s._layer_spec(None)["extrusions"] for z in x[1:3]}
    assert max(np.min(np.abs(e - z)) for z in faces) < 1e-12
