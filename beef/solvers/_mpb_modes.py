"""meow cross-section modes from MPB's own ModeSolver, with MPB's subpixel averaging (BEEF #39).

``meow.compute_modes_meep`` builds an ``mp.Simulation`` and calls ``sim.get_eigenmode``. That
hands MPB the permittivity Meep samples on its own Yee grid, so MPB's anisotropic subpixel
averaging never runs, and the modes read low: TE0 n_eff ~0.04 low on a 220 nm SOI strip at 40
px/um, 0.12-0.24 rad/um low on the 2x2 MMI body. Setting ``eps_averaging=True`` on that
Simulation (meow already does) does not change what MPB sees.

`compute_modes_mpb` solves the same cross-section with ``meep.mpb.ModeSolver`` directly: same
mesh window, same resolution (the mesh pitch), same geometry conversion and material lookup as
the Meep backend, MPB's default subpixel averaging (``mesh_size=3``), and ``find_k`` at the
fixed frequency 1/wl. It returns meow ``Mode``s on the cell-centred grid ``cs.mesh.x_/y_``,
sorted by n_eff and post-processed exactly as ``compute_modes_meep`` does, so it drops in
behind ``EMESolver(mode_solver="meep")``.

Axes: meow's cross-section is (x, y) with z the propagation axis, the same as the Meep
backend's 2-D cell, so MPB gets a 2-D (x, y) lattice and k along z; field components map
one-to-one (Ex..Hz). Slanted walls (``Polygon2D``) become z-centred prisms, the shape
`beef.geometry.sidewall.meow_meep_polygon_fix` gives the Meep backend.

Grid: MPB stores a field on N points per axis at ``x = -L/2 + i*dx`` (i = 0..N-1) in its
origin-centred lattice (measured with ``get_epsilon``; ``geometry_center`` does not move it).
Shifting the geometry so that point lands on the cell centre ``mesh.x_[i]`` makes the arrays
meow's directly, with no interpolation. The lattice size is the mesh window (N*dx), so the
periodic copies of the window abut as in the Meep backend's cell.
"""

from __future__ import annotations

from typing import Callable, Optional

import numpy as np

# find_k's root tolerance (on k, relative). The Meep backend asks get_eigenmode for 1e-12 on
# the eigensolver; MPB's eigensolver tolerance below matches that, and find_k converges k
# to well below the 1e-6 n_eff resolution anyone reads off these modes.
_FIND_K_TOL = 1e-10
_EIG_TOL = 1e-12


def _material(material, env, mp):
    """(n, mp.Medium) at env's wavelength, through meow's own Meep-backend helper when it has
    one (so both backends see the same index), else through ``Material.__call__``."""
    try:
        from meow.fde.meep import meep_material
        return meep_material(material, env)
    except ImportError:
        n = complex(np.asarray(material(env)).reshape(-1)[0])
        return n.real, mp.Medium(epsilon=n.real ** 2)


def _mpb_geometry(structure, env, mp, ox: float, oy: float, span: float = 1e3):
    """One meow Structure2D as a meep geometric object for MPB's 2-D (x, y) lattice, moved by
    (-ox, -oy) from meow's coordinates into MPB's."""
    from meow.geometries import Polygon2D, Rectangle
    _n, material = _material(structure.material, env, mp)
    g = structure.geometry
    if isinstance(g, Rectangle):
        return mp.Block(size=mp.Vector3(g.x_max - g.x_min, g.y_max - g.y_min, mp.inf),
                        center=mp.Vector3(0.5 * (g.x_max + g.x_min) - ox,
                                          0.5 * (g.y_max + g.y_min) - oy),
                        material=material)
    if isinstance(g, Polygon2D):
        return mp.Prism(vertices=[mp.Vector3(float(x) - ox, float(y) - oy, -0.5 * span)
                                  for x, y in g.poly],
                        height=span, axis=mp.Vector3(z=1), material=material)
    raise TypeError(f"Unsupported MPB cross-section geometry: {type(g).__name__}.")


def _max_index(cs, mp) -> float:
    from meow.structures import sort_structures
    return max(_material(s.material, cs.env, mp)[0] for s in sort_structures(cs.structures))


def _find_k_with_fields(ms, mp, omega, nb, tol, kmin, kmax, kguess):
    """``ModeSolver.find_k(NO_PARITY, omega, 1, nb, z, ...)`` that also returns each band's
    (E, H) fields at its own k.

    Same root finder (``mp.find_root_deriv`` on f(k) = omega_b(k) - omega with the group
    velocity as derivative), highest band first, warm-started from the previous solve. The
    difference from find_k with a band function: find_k re-solves every band once more at
    its k afterwards to evaluate the band function (doubling the cost); here the fields are
    read from the solve the root finder already ended on. The next band's first guess is a
    Newton step from that same solve's lower band."""
    kdir = mp.Vector3(z=1)
    state = {"k": None}

    def solve(b, k):
        ms.num_bands = b
        ms.k_points = [kdir.scale(k)]
        ms.run_parity(mp.NO_PARITY, False)
        state["k"] = k
        v = ms.mode_solver.compute_group_velocity_component(kdir)
        return list(ms.freqs), list(v)

    if ms.mode_solver:
        ms.randomize_fields()
    ks, fields = {}, {}
    guess = kguess
    for b in range(nb, 0, -1):
        def f(k, b=b):
            freqs, v = solve(b, k)
            return freqs[-1] - omega, v[-1]
        k_b = mp.find_root_deriv(f, tol, kmin, kmax, guess)
        if state["k"] != k_b:
            solve(b, k_b)
        freqs, v = list(ms.freqs), ms.mode_solver.compute_group_velocity_component(kdir)
        ks[b] = k_b
        e = np.asarray(ms.get_efield(b, bloch_phase=False))[:, :, 0, :].copy()
        h = np.asarray(ms.get_hfield(b, bloch_phase=False))[:, :, 0, :].copy()
        fields[b] = (e, h)
        if b > 1:   # band b-1 sits below omega at k_b; Newton step towards its root
            vb = v[b - 2]
            step = (omega - freqs[b - 2]) / vb if vb > 0 else 0.0
            guess = min(max(k_b + step, kmin), kmax)
    return [ks[b] for b in range(1, nb + 1)], fields


def compute_modes_mpb(cs, num_modes: int = 10, post_process: Optional[Callable] = None,
                      mesh_size: int = 3):
    """``Modes`` for a meow ``CrossSection`` from MPB with subpixel averaging (module docstring).

    Args:
        cs: the cross-section (uniform square mesh, as ``compute_modes_meep`` requires).
        num_modes: number of modes.
        post_process: applied to the n_eff-sorted list (default meow's ``post_process_modes``).
        mesh_size: MPB's subpixel-averaging sample count per axis (3 = MPB's default; 1 turns
            MPB's averaging off).
    """
    import meep as mp
    from meep import mpb
    from meow.fde.post_process import post_process_modes
    from meow.mode import Mode
    from meow.structures import sort_structures

    if num_modes < 1:
        raise ValueError("You need to request at least 1 mode.")
    post_process = post_process_modes if post_process is None else post_process
    x_steps, y_steps = np.diff(cs.mesh.x), np.diff(cs.mesh.y)
    dx, dy = float(x_steps[0]), float(y_steps[0])
    if (dx <= 0 or dy <= 0 or not np.allclose(x_steps, dx) or not np.allclose(y_steps, dy)
            or not np.isclose(dx, dy)):
        raise ValueError("compute_modes_mpb requires a uniform square mesh with positive, "
                         f"equal x/y spacing; got dx={x_steps}, dy={y_steps}.")
    x_c, y_c = np.asarray(cs.mesh.x_), np.asarray(cs.mesh.y_)
    nx, ny = len(x_c), len(y_c)
    lx, ly = float(cs.mesh.x[-1] - cs.mesh.x[0]), float(cs.mesh.y[-1] - cs.mesh.y[0])

    mp.verbosity(0)
    # Later objects win in MPB as in Meep; meow's descending mesh-order sort gives the
    # same priority as its rasterizer (as in compute_modes_meep).
    # MPB grid point i sits at -l/2 + i*d in MPB's (origin-centred) lattice; meow's field
    # point i is the cell centre mesh.x_[i] = mesh.x[0] + (i + 1/2) d. Moving the geometry by
    # -(mesh.x[0] + l/2 + d/2) makes the two coincide, so the arrays need no interpolation.
    ox = float(cs.mesh.x[0]) + 0.5 * lx + 0.5 * dx
    oy = float(cs.mesh.y[0]) + 0.5 * ly + 0.5 * dy
    geometry = [_mpb_geometry(s, cs.env, mp, ox, oy) for s in sort_structures(cs.structures)]
    ms = mpb.ModeSolver(
        geometry_lattice=mp.Lattice(size=mp.Vector3(lx, ly, 0)),
        geometry=geometry,
        # MPB's grid is ceil(resolution * size) per axis, so 1/dx can land one point over;
        # a resolution a hair under nx/lx gives exactly the mesh's nx (and ny) points.
        resolution=mp.Vector3((nx - 1e-6) / lx, (ny - 1e-6) / ly, 1),
        num_bands=num_modes,
        tolerance=_EIG_TOL,
        mesh_size=int(mesh_size),
        optimize_grid_size=False,
        ensure_periodicity=True,
        default_material=mp.Medium(epsilon=1.0),
    )
    omega = 1.0 / float(cs.env.wl)
    n_max = _max_index(cs, mp)
    kmags, fields = _find_k_with_fields(ms, mp, omega, num_modes, _FIND_K_TOL, 0.5 * omega,
                                        n_max * omega * 1.05, n_max * omega)
    grid = ms.mode_solver.get_dims()
    if tuple(grid[:2]) != (nx, ny):
        raise RuntimeError(f"MPB grid {grid} does not match the mesh ({nx}, {ny})")

    modes = []
    for band, kmag in zip(range(1, num_modes + 1), kmags):
        e, h = fields[band]
        comps = {"Ex": e[..., 0], "Ey": e[..., 1], "Ez": e[..., 2],
                 "Hx": h[..., 0], "Hy": h[..., 1], "Hz": h[..., 2]}
        modes.append(Mode(cs=cs, neff=float(kmag) * float(cs.env.wl),
                          **{k: np.ascontiguousarray(v, dtype=np.complex128)
                             for k, v in comps.items()}))
    modes = sorted(modes, key=lambda m: float(np.real(m.neff)), reverse=True)
    return post_process(modes)
