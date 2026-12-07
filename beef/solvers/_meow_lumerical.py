# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""meow cross-section modes from Lumerical MODE's FDE solver, for EMESolver(mode_solver="lumerical").

A copy of meow.fde.lumerical.compute_modes_lumerical (meow 0.15) with two fixes, using meow's own
geometry and field-conversion helpers otherwise:

1. the cell is passed explicitly. meow reads `cs._cell`, which `CrossSection.from_cell` never sets
   (it passes `_cell=cell` to the pydantic constructor, and pydantic v2 drops private keyword
   arguments), so meow's version always fails with "'ModelPrivateAttr' object has no attribute
   'mesh'";
2. "no bend" is `bend_radius` NaN. `Mesh2D` turns `bend_radius=None` into NaN, but meow's check is
   `bend_radius is None`, so it rejects every mesh ("Setting mesh.bend_radius is currently not
   supported in the Lumerical Backend").

Both are meow bugs; once fixed upstream this module can call meow directly again.
"""
from __future__ import annotations

import numpy as np


def compute_modes_lumerical(cs, cell, num_modes: int, sim, unit: float = 1e-6) -> list:
    """Modes of the meow CrossSection `cs` (built from `cell`) at cs.env.wl, solved by the FDE
    solver of the open lumapi.MODE session `sim`; sorted by n_eff, post-processed as meow's."""
    from meow.fde.lumerical import _lumerical_fields_to_mode, create_lumerical_geometries
    from meow.fde.post_process import post_process_modes

    mesh = cell.mesh
    br = getattr(mesh, "bend_radius", None)
    if mesh.angle_phi != 0 or mesh.angle_theta != 0 or not (br is None or np.isnan(br) or np.isinf(br)):
        raise NotImplementedError("Lumerical FDE modes: rotated or bent cross-sections are not supported")
    create_lumerical_geometries(sim, cell.structures, cs.env, unit)
    sim.select("FDE")
    sim.delete()
    pml, num_pml_y, num_pml_z = {}, 0, 0
    if mesh.num_pml[0] > 0:
        pml.update(y_min_bc="PML", y_max_bc="PML")
        num_pml_y = 22
    if mesh.num_pml[1] > 0:
        pml.update(z_min_bc="PML", z_max_bc="PML")
        num_pml_z = 22
    sim.addfde(background_index=1.0, solver_type="2D X normal", x=float(cell.z * unit),
               y_min=float(mesh.x.min() * unit), y_max=float(mesh.x.max() * unit),
               z_min=float(mesh.y.min() * unit), z_max=float(mesh.y.max() * unit),
               define_y_mesh_by="number of mesh cells", define_z_mesh_by="number of mesh cells",
               mesh_cells_y=mesh.x_.shape[0], mesh_cells_z=mesh.y_.shape[0], **pml)
    if mesh.num_pml[0] > 0:          # PML changes the cell count; set it again (as meow)
        sim.setnamed("FDE", "mesh cells y", mesh.x_.shape[0] - num_pml_y)
    if mesh.num_pml[1] > 0:
        sim.setnamed("FDE", "mesh cells z", mesh.y_.shape[0] - num_pml_z)
    sim.setanalysis("number of trial modes", int(num_modes))
    sim.setanalysis("search", "near n")
    sim.setanalysis("use max index", True)
    sim.setanalysis("wavelength", float(cs.env.wl * unit))
    sim.findmodes()
    modes = []
    for j in range(1, int(num_modes) + 1):
        try:
            modes.append(_lumerical_fields_to_mode(
                cs=cs, lneff=sim.getdata(f"mode{j}", "neff"),
                lEx=sim.getdata(f"mode{j}", "Ex"), lEy=sim.getdata(f"mode{j}", "Ey"),
                lEz=sim.getdata(f"mode{j}", "Ez"), lHx=sim.getdata(f"mode{j}", "Hx"),
                lHy=sim.getdata(f"mode{j}", "Hy"), lHz=sim.getdata(f"mode{j}", "Hz")))
        except Exception:                        # fewer modes found than requested
            break
    modes = sorted(modes, key=lambda m: float(np.real(m.neff)), reverse=True)
    return post_process_modes(modes)
