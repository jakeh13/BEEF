# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Ansys Lumerical MODE EME as a BEEF section solver (`LumericalEMESolver`).

An alternative to the meow `EMESolver` for the EME sections of a `HybridSolver` chain, with
the same `solve_section()` contract: T[n_wl, n_modes_out, n_modes_in] for the device span
[x0, x1]. Runs Lumerical's EME solver (MODE; needs a MODE license seat) through `lumapi`.

Status: phase 2, first cut. Implemented: `solve_section` (one EME run per wavelength,
`num_cells` uniform cells over the span, the transmission block of the user S-matrix),
`neff_override` (uniform spans: diagonal propagation on the given n_eff, no license needed),
the result cache. Not yet: `cell_neff_override`, `section_modes` (mode-correspondence
matching), `solve_section_length_sweep`, `solve`. Property names and the S-matrix port
ordering are checked on a real install before use (see docs/lumerical.md).
"""
from __future__ import annotations

import contextlib
import math
import os
from typing import Any, Dict, Optional

import numpy as np

from .. import timing as _timing
from ..materials.stack import MaterialStack, SOI_160
from .._log import get_logger
from .lumerical_solver import UM, LumericalFDTDSolver, lumerical_env

logger = get_logger(__name__)


class LumericalEMESolver:
    """Lumerical EME section solver. Same role, units and contract as ``EMESolver``.

    Args:
        num_cells: EME cells over the section (1: one uniform cell, the value BEEF's hybrid
            bodies use; more: cells along x with Lumerical's CVCS subcell method, for tapers).
        oxide_width, oxide_height: y / z span of the EME region (um), as ``EMESolver``.
        res: FDE mesh cells per um in y and z.
        material_stack, dispersive, dispersion_samples: as ``LumericalFDTDSolver``.
        license, lumerical_dir, hide: as ``LumericalFDTDSolver``.
    """

    def __init__(
        self,
        num_cells: int = 1,
        oxide_width: float = 4.0,
        oxide_height: float = 2.0,
        res: float = 40.0,
        material_stack: MaterialStack = SOI_160,
        dispersive: Optional[bool] = False,
        dispersion_samples: int = 11,
        license: Optional[str] = None,
        lumerical_dir: Optional[str] = None,
        hide: bool = True,
    ):
        if int(num_cells) < 1:
            raise ValueError("num_cells must be >= 1")
        self.num_cells = int(num_cells)
        self.oxide_width, self.oxide_height = float(oxide_width), float(oxide_height)
        self.res = float(res)
        self.material_stack = material_stack
        if hasattr(material_stack, "require_isotropic"):
            material_stack.require_isotropic("LumericalEMESolver")      # diagonal anisotropy: BEEF #29
        self.dispersive = bool(dispersive)
        self.dispersion_samples = int(dispersion_samples)
        self.license, self.lumerical_dir, self.hide = license, lumerical_dir, hide
        # drawing helpers (materials, layers, section polygons) shared with the FDTD solver;
        # composition, not inheritance: HybridSolver tells FDTD from EME sections by the
        # methods a solver has, so this class must not look like an FDTD solver.
        self._draw = LumericalFDTDSolver(
            res=self.res, sim_width=self.oxide_width, sim_height=self.oxide_height, dpml=0.0,
            material_stack=material_stack, dispersive=dispersive,
            dispersion_samples=dispersion_samples, lumerical_dir=lumerical_dir, run_mode="api")

    # ------------------------------------------------------------------
    @contextlib.contextmanager
    def _session(self):
        """A MODE session (one MODE license seat) for the duration of a call."""
        lumapi = lumerical_env(self.license, self.lumerical_dir)
        mode = lumapi.MODE(hide=self.hide)
        try:
            yield mode
        finally:
            with contextlib.suppress(Exception):
                mode.close()

    def _geometry(self, f, geometry, wavelengths, x0, x1, stub_left, stub_right, geometry_kwargs):
        """Materials and structures of [x0 - stub_left, x1 + stub_right]; returns (lo, hi)."""
        d = self._draw
        wl = np.asarray(wavelengths, float)
        background, extrusions = d._layers(wl)
        clad = d._clad_eps(wl)
        mats = d._materials(f, [b[2] for b in background] + [e[3] for e in extrusions]
                            + ([clad] if self.dispersive else []), wl)
        lo, hi = x0 - stub_left, x1 + stub_right
        big = 10 * max(self.oxide_width, self.oxide_height) + (hi - lo)
        if self.dispersive:
            f.addrect(name="clad", x=0.5 * (lo + hi) * UM, x_span=big * UM, y=0, y_span=big * UM,
                      z=0, z_span=big * UM, material=mats[d._mkey(clad)])
        for k, (z0, z1, e) in enumerate(background):
            z0c, z1c = max(z0, -big), min(z1, big)
            f.addrect(name=f"bg{k}", x=0.5 * (lo + hi) * UM, x_span=big * UM, y=0, y_span=big * UM,
                      z=0.5 * (z0c + z1c) * UM, z_span=(z1c - z0c) * UM, material=mats[d._mkey(e)])
        polys = self._section_polygons(geometry, x0, x1, stub_left, stub_right, geometry_kwargs)
        d._draw_extrusions(f, extrusions, polys, mats)     # angled walls as z slices
        return lo, hi

    # how far the end cross-sections are extruded past the EME region (um)
    END_EXTRUSION = 0.5

    def _section_polygons(self, geometry, x0, x1, stub_left, stub_right, geometry_kwargs):
        """{layer: [polygon (device frame, um)]} of [x0 - stub_left, x1 + stub_right], with
        the cross-sections at both ends extruded END_EXTRUSION outward.

        The geometry is cut exactly at the EME region's ends, which are valid cuts for any
        section the hybrid solver hands an EME body (a band endpoint or a uniform run), and
        then the vertices on the cut lines are moved outward, so the structure continues
        unchanged past the EME ports. The FDTD solver's own helper extends by its pad + PML
        (~1.5 um) of real geometry instead, and that cut landed inside the tapers next to an
        MMI body ("Cut/stub ... falls strictly inside a taper band")."""
        d = self._draw
        lo, hi = x0 - stub_left, x1 + stub_right
        gds = geometry.section_gds(x0, x1, d.sim_width, stub_left=stub_left, stub_right=stub_right,
                                   **geometry_kwargs)
        e, tol = self.END_EXTRUSION, 1e-9

        def move(x):
            x = x + lo
            return lo - e if abs(x - lo) < tol else hi + e if abs(x - hi) < tol else x

        return {layer: [[(move(x), y) for x, y in p] for p in polys]
                for layer, polys in gds.items() if layer != (1, 0)}

    def _build(self, f, geometry, wavelengths, x0, x1, stub_left, stub_right, n_modes,
               geometry_kwargs) -> None:
        """Materials, geometry and the EME region of [x0 - stub_left, x1 + stub_right]."""
        d = self._draw
        wl = np.asarray(wavelengths, float)
        lo, hi = self._geometry(f, geometry, wl, x0, x1, stub_left, stub_right, geometry_kwargs)
        eps_clad = d._eps(wl)[1]
        f.addeme(x_min=lo * UM, y=0, y_span=self.oxide_width * UM, z=0, z_span=self.oxide_height * UM,
                 background_index=math.sqrt(eps_clad), wavelength=float(np.mean(wl)) * UM)
        d._set(f, "EME", number_of_cell_groups=1, group_spans=np.array([[(hi - lo) * UM]]),
               cells=np.array([[self.num_cells]]),
               subcell_method=np.array([[0 if self.num_cells == 1 else 1]]),   # 0 none, 1 CVCS
               number_of_modes_for_all_cell_groups=int(n_modes),
               define_y_mesh_by="maximum mesh step", dy=UM / self.res,
               define_z_mesh_by="maximum mesh step", dz=UM / self.res)
        for port in ("port_1", "port_2"):
            obj = f"EME::Ports::{port}"
            d._set(f, obj, mode_selection="user select")
            d._set_modes(f, obj, list(range(1, n_modes + 1)))

    # ------------------------------------------------------------------
    # Modes (MODE's FDE solver; HybridSolver's mode-correspondence hook)
    # ------------------------------------------------------------------
    def _fde_modes(self, f, geometry, wavelength, x0, x1, n_modes, monitor_center, monitor_size,
                   geometry_kwargs):
        """Draw [x0, x1] and solve the first n_modes modes of its mid cross-section with FDE
        (metal walls, the EME window and mesh). Returns [(neff, {"E": ..., "H": ..., "y", "z"})]."""
        d = self._draw
        wl = np.atleast_1d(float(wavelength))
        self._geometry(f, geometry, wl, x0, x1, 0.0, 0.0, geometry_kwargs)
        c = 0.0 if monitor_center is None else float(monitor_center)
        w = self.oxide_width if monitor_size is None else float(monitor_size)
        f.addfde(solver_type="2D X normal", x=0.5 * (x0 + x1) * UM, y=c * UM, y_span=w * UM, z=0,
                 z_span=self.oxide_height * UM, background_index=math.sqrt(d._eps(wl)[1]))
        d._set(f, "FDE", define_y_mesh_by="maximum mesh step", dy=UM / self.res,
               define_z_mesh_by="maximum mesh step", dz=UM / self.res)
        f.setanalysis("wavelength", float(wl[0]) * UM)
        f.setanalysis("number of trial modes", int(n_modes))
        f.findmodes()
        out = []
        for k in range(1, n_modes + 1):
            name = f"FDE::data::mode{k}"
            neff = complex(np.asarray(f.getdata(name, "neff")).ravel()[0])
            out.append((neff, {"E": f.getresult(name, "E"), "H": f.getresult(name, "H")}))
        return out

    @_timing.timed("lumerical_eme.section_mode_neff")
    def section_mode_neff(self, geometry, wavelengths, x0, x1, n_modes, monitor_center=None,
                          monitor_size=None, pad=None, **geometry_kwargs) -> np.ndarray:
        """Effective indices [n_wl, n_modes] (real) at the section's mid cross-section from
        MODE's FDE solver, as ``FDTDSolver.section_mode_neff``. `pad` is accepted and ignored."""
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        out = np.zeros((len(wl), n_modes))
        for i, w in enumerate(wl):
            with self._session() as f:
                out[i] = [n.real for n, _ in self._fde_modes(f, geometry, w, x0, x1, n_modes, monitor_center,
                                                             monitor_size, geometry_kwargs)]
        return out

    def section_mode_fields(self, geometry, wavelength, x0, x1, n_modes, y_grid, z_grid,
                            monitor_center=None, monitor_size=None, pad=None,
                            **geometry_kwargs) -> Dict[str, np.ndarray]:
        """neff and transverse fields of the first n_modes modes at the section's mid
        cross-section (MODE FDE, the EME's own window and metal walls), sampled at the
        caller's device-frame (y_grid, z_grid), as ``FDTDSolver.section_mode_fields``:
        {"neff": [n_modes], "Ex".."Hz": [n_modes, len(y_grid), len(z_grid)]}, 0 outside the
        window. Normalization is Lumerical's; HybridSolver's correspondence check only uses
        the field shapes. `pad` is accepted and ignored."""
        from scipy.interpolate import RegularGridInterpolator

        Y, Z = np.meshgrid(np.asarray(y_grid, float), np.asarray(z_grid, float), indexing="ij")
        pts = np.stack([Y.ravel(), Z.ravel()], axis=-1)
        names = ("Ex", "Ey", "Ez", "Hx", "Hy", "Hz")
        out = {k: np.zeros((n_modes, *Y.shape), complex) for k in names}
        neff = np.zeros(n_modes)
        with self._session() as f:
            modes = self._fde_modes(f, geometry, wavelength, x0, x1, n_modes, monitor_center, monitor_size,
                                    geometry_kwargs)
        for m, (n, res) in enumerate(modes):
            neff[m] = n.real
            for fld, comps in (("E", names[:3]), ("H", names[3:])):
                prof = res[fld]
                y = np.asarray(prof["y"], float).ravel() / UM
                z = np.asarray(prof["z"], float).ravel() / UM
                data = np.asarray(prof[fld])
                data = data.reshape(-1, len(y), len(z), data.shape[-2], 3)[0, :, :, 0]
                for j, k in enumerate(comps):
                    interp = [RegularGridInterpolator((y, z), part, bounds_error=False, fill_value=0.0)
                              for part in (data[..., j].real, data[..., j].imag)]
                    out[k][m] = (interp[0](pts) + 1j * interp[1](pts)).reshape(Y.shape)
        return dict(neff=neff, **out)

    @staticmethod
    def _transmission(S: np.ndarray, n_out: int, n_in: int) -> np.ndarray:
        """T[out, in] from Lumerical's internal S-matrix, ordered [port 1 modes, port 2 modes]
        (2N x 2N for the cell's N modes): the port-2-from-port-1 block S[N + out, in]. The
        "user s matrix" is not used: in 2025 R1 it kept only mode 1 although the ports
        selected modes [1, 2]."""
        S = np.asarray(S, complex)
        S = S.reshape(int(round(math.sqrt(S.size))), -1)
        N = S.shape[0] // 2
        if N < max(n_out, n_in):
            raise ValueError(f"EME internal S-matrix carries {N} modes per port, need {max(n_out, n_in)}")
        return S[N:N + n_out, :n_in]

    @_timing.timed("lumerical_eme.solve_section")
    def solve_section(self, geometry, wavelengths, x0, x1, n_modes_in=1, n_modes_out=1,
                      stub_left=0.0, stub_right=0.0, neff_override: Optional[np.ndarray] = None,
                      save_dir: Optional[str] = None, cache_only: bool = False, *,
                      cell_neff_override: Optional[np.ndarray] = None, **geometry_kwargs) -> np.ndarray:
        """Modal transfer matrix [len(wavelengths), n_modes_out, n_modes_in] of [x0, x1], as
        ``EMESolver.solve_section``. `neff_override` [n_wl, n_modes]: diagonal propagation
        exp(2i pi n_eff L / lambda) over the span (uniform spans; no Lumerical run)."""
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        n_modes = max(n_modes_in, n_modes_out)
        length = (x1 - x0) + stub_left + stub_right
        if cell_neff_override is not None:
            raise NotImplementedError("LumericalEMESolver: cell_neff_override is not implemented yet")
        if neff_override is not None:
            neff = np.asarray(neff_override, complex)
            if neff.shape != (len(wl), n_modes):
                raise ValueError(f"neff_override must be [n_wl, n_modes] = {(len(wl), n_modes)}, got {neff.shape}")
            T = np.zeros((len(wl), n_modes_out, n_modes_in), complex)
            for m in range(min(n_modes_in, n_modes_out)):
                T[:, m, m] = np.exp(2j * np.pi * neff[:, m] * length / wl)
            return T

        def compute():
            T = np.zeros((len(wl), n_modes_out, n_modes_in), complex)
            # the session closes before its project folder is removed (Windows file locks)
            with self._draw._fsp_dir() as d, self._session() as f:
                self._build(f, geometry, wl, x0, x1, stub_left, stub_right, n_modes, geometry_kwargs)
                # an unsaved project makes MODE ask for a file name on run (a dialog, even
                # with hide=True): save first, as the FDTD path does
                f.save(os.path.join(d, "section_eme.lms"))
                for i, w in enumerate(wl):
                    f.switchtolayout()
                    f.setnamed("EME", "wavelength", float(w) * UM)
                    f.run()
                    f.emepropagate()
                    T[i] = self._transmission(f.getresult("EME", "internal s matrix"), n_modes_out, n_modes_in)
            return T

        def config():
            from ..cache import build_run_config
            call = dict(x0=x0, x1=x1, wavelengths=wl, n_modes_in=n_modes_in, n_modes_out=n_modes_out,
                        stub_left=stub_left, stub_right=stub_right, geometry_kwargs=geometry_kwargs,
                        lumerical=self._draw._version_key())
            return build_run_config(self, "solve_section", call, geometry)

        return LumericalFDTDSolver._cached("solve_section", save_dir, cache_only, compute, config)
