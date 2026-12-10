"""Licensed check of LumericalFDTDSolver.solve_source (BEEF issue #34, sources stage).

Cases (3-D, res 20 by default, 1.50-1.60 um):

- free_*: a Gaussian beam (w0 1.5 um) injected downwards from z = +1.2 um into homogeneous
  SiO2 (the "core" is oxide too). The power through a full plane 2.4 um below the source must
  equal the source power (flux_down ~ 1) and nothing must come back up (flux_up ~ 0), at normal
  incidence and tilted by 10 degrees; at 60 degrees the beam leaves through a side, which shows
  the sign of `angle_theta` (flux through x+ vs x-).
- dipole_free: a y dipole at the origin of the same oxide; the net power out of a closed box of
  planes must be close to the source power, which the planes' overlapping edges overcount by a
  few %, and the Purcell factor must be 1.
- tfsf_free: a TFSF plane wave (10 deg) in a 3 x 3 x 1.6 um box in the same oxide: no power may
  cross the planes outside the box (nothing scatters).
- butt_Ey / butt_Ez: the beam (w0 0.5 um) injected along +x in oxide onto the facet of a
  0.5 x 0.22 um Si strip 1.2 um downstream: the full-plane flux just after the source must be ~1,
  the modes' power (T, modes 1-2) must not exceed the net power through the output port window,
  and E along y must couple to the TE mode, E along z to the TM mode.
- gc_*: a full-etch 220 nm Si grating (period 0.67 um by default, 50% fill, 14 periods, 7 um wide) into a
  7 um wide output guide, fibre beam w0 2.5 um 1.2 um above the chip at +-10 degrees, s (TE) and
  p polarization: coupling efficiency into out_0's mode 1, plus a power balance:
  port window + up + down + x- + y+- planes ~ 1.

    python scripts/lumerical_gaussian_check.py --out gauss_check [--threads 8] [--only free_0 gc_te_p10]
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np

WL = np.linspace(1.50, 1.60, 5)


def grating_geometry(period=0.67, fill=0.5, n_periods=14, width=7.0, out_len=3.0):
    """A plain full-etch 1-D grating along x feeding a straight guide of the same width (+x side)."""
    from beef.geometry.base import DeviceGeometry

    class Grating(DeviceGeometry):
        L = n_periods * period + out_len

        @property
        def total_length(self):
            return self.L

        @property
        def input_ys(self):
            return [0.0]

        def eme_lengths(self, straight_length):
            return [self.L]

        def to_gds_eme(self, *a, **k):
            raise NotImplementedError

        def polygons(self, stub_length=0.0):
            x0, y0, y1 = -self.L / 2, -width / 2, width / 2
            teeth = []
            for k in range(n_periods):
                xa = x0 + k * period + (1 - fill) * period      # trench first, then the tooth
                teeth.append([(xa, y0), (x0 + (k + 1) * period, y0), (x0 + (k + 1) * period, y1), (xa, y1)])
            xg = x0 + n_periods * period
            guide = [(xg, y0), (self.L / 2 + stub_length, y0), (self.L / 2 + stub_length, y1), (xg, y1)]
            return {(2, 0): teeth + [guide]}

    return Grating()


def facet_strip_geometry(width=0.5, length=5.0, facet=-1.0):
    """A 0.5 um strip starting at a facet at x = `facet`, running out through the +x PML."""
    from beef.geometry.base import DeviceGeometry

    class Facet(DeviceGeometry):
        @property
        def total_length(self):
            return length

        @property
        def input_ys(self):
            return [0.0]

        def eme_lengths(self, straight_length):
            return [length]

        def to_gds_eme(self, *a, **k):
            raise NotImplementedError

        def polygons(self, stub_length=0.0):
            x1 = length / 2 + stub_length
            return {(2, 0): [[(facet, -width / 2), (x1, -width / 2), (x1, width / 2), (facet, width / 2)]]}

    return Facet()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, default=Path("lumerical_gaussian_check"))
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--res", type=float, default=20)
    p.add_argument("--backend", default="cpu")
    p.add_argument("--period", type=float, default=0.67, help="grating period (um)")
    p.add_argument("--only", nargs="*", help="case names to run")
    a = p.parse_args()
    from beef import DipoleSource, GaussianBeam, LumericalFDTDSolver, TFSFSource
    from beef.geometry.uniform import UniformCrossSection
    from beef.materials.stack import MaterialStack

    a.out.mkdir(parents=True, exist_ok=True)
    common = dict(res=a.res, dpml=0.5, threads=a.threads, backend=a.backend, dispersive=False,
                  source_margin=0.25, monitor_margin=0.25)
    oxide = MaterialStack(wg_height=0.22, sz=3.2, core_kind="sio2", clad_kind="sio2")
    soi = MaterialStack(wg_height=0.22, sz=3.2, core_kind="si", clad_kind="sio2")
    cases = {}
    # free space (homogeneous oxide): domain x [-3.5, 3.5], y [-3.5, 3.5], z [-1.6, 1.6]
    free_geo = UniformCrossSection([(0.0, 0.5)], length=6.0, waveguide_height=0.22)
    free_solver = dict(sim_width=7.0, sim_height=3.2, material_stack=oxide)
    free_planes = {"down": ("z", -1.2), "up": ("z", 1.4), "x+": ("x", 3.3), "x-": ("x", -3.3),
                   "y+": ("y", 3.3), "y-": ("y", -3.3)}
    for th in (0, 10, 60, -60):
        w0 = 1.5 if abs(th) < 30 else 1.0
        cases[f"free_{th}"] = (free_geo, free_solver, GaussianBeam(center=(0, 0, 1.2), waist_radius=w0,
                                                                    angle_theta=th, polarization_angle=90),
                               dict(flux_planes=free_planes))
    # a dipole in the same oxide: closed box of planes 0.1 um inside the region; the radiated power
    # must equal the source power and the Purcell factor must be 1
    box = {"down": ("z", -1.5), "up": ("z", 1.5), "x+": ("x", 3.4), "x-": ("x", -3.4),
           "y+": ("y", 3.4), "y-": ("y", -3.4)}
    cases["dipole_free"] = (free_geo, free_solver, DipoleSource(center=(0, 0, 0), theta=90, phi=90),
                            dict(flux_planes=box))
    # TFSF plane wave in the same oxide: nothing scatters, so no power may cross the planes outside
    cases["tfsf_free"] = (free_geo, free_solver, TFSFSource(center=(0, 0, 0), size=(3.0, 3.0, 1.6),
                                                            angle_theta=10, polarization_angle=90),
                          dict(flux_planes=box))
    # butt coupling from oxide onto the facet of a Si strip (facet at x = -1), along +x; the
    # injection plane must lie in one medium (Lumerical's source power assumes it)
    facet = facet_strip_geometry()
    for pol, pa in (("y", 0), ("z", 90)):
        cases[f"butt_E{pol}"] = (facet, dict(sim_width=3.0, sim_height=2.0, material_stack=soi,
                                             output_monitor_centers=[0.0]),
                                 GaussianBeam(center=(-2.2, 0, 0), waist_radius=0.5, injection_axis="x",
                                              direction="forward", polarization_angle=pa),
                                 dict(flux_planes={"after_src": ("x", -2.0)}, n_modes=2))
    # grating coupler; the beam is centred on the grating
    g = grating_geometry(period=a.period)
    xc = -g.total_length / 2 + 14 * a.period / 2
    gc_solver = dict(sim_width=8.0, sim_height=3.2, material_stack=soi, output_monitor_centers=[0.0],
                     output_monitor_widths=[7.6])
    half = g.total_length / 2 + 0.5
    gc_planes = {"up": ("z", 1.4), "down": ("z", -1.4), "x-": ("x", -half + 0.15),
                 "y+": ("y", 3.9), "y-": ("y", -3.9)}
    for pol, pa in (("te", 90), ("tm", 0)):
        for th in (10, -10):
            if pol == "tm" and th < 0:
                continue
            cases[f"gc_{pol}_{'p' if th > 0 else 'm'}{abs(th)}"] = (
                g, gc_solver, GaussianBeam(center=(xc, 0, 1.2), waist_radius=2.5, angle_theta=th,
                                           polarization_angle=pa),
                dict(flux_planes=gc_planes))

    only = set(a.only or [])
    rows = []
    for name, (geo, skw, src, call) in cases.items():
        if only and name not in only:
            continue
        t0 = time.time()
        try:
            s = LumericalFDTDSolver(**common, **skw)
            call = dict(call); n_modes = call.pop("n_modes", 1)
            r = s.solve_source(geo, WL, src, n_modes=n_modes, **call)
            row = dict(case=name, wavelengths=WL.tolist(),
                       T={k: v.T.tolist() for k, v in r["T"].items()},
                       port_flux={k: v.tolist() for k, v in r["port_flux"].items()},
                       flux={k: v.tolist() for k, v in r["flux"].items()},
                       source_power=r["source_power"].tolist(), wall_s=round(time.time() - t0, 1))
            fl = r["flux"]
            if "purcell" in r:
                row["purcell"] = r["purcell"].tolist()
            if name.startswith(("free", "dipole", "tfsf")):
                # out of the box below the source: -down (flows -z) + x+ - x- + y+ - y- + up (back up)
                row["balance"] = (-fl["down"] + fl["x+"] - fl["x-"] + fl["y+"] - fl["y-"] + fl["up"]).tolist()
            elif name.startswith("gc"):
                row["balance"] = (r["port_flux"]["out_0"] + fl["up"] - fl["down"] - fl["x-"]
                                  + fl["y+"] - fl["y-"]).tolist()
        except Exception as e:                                   # noqa: BLE001
            row = dict(case=name, error=repr(e)[:800])
        rows.append(row)
        print(json.dumps(row), flush=True)
        (a.out / "gaussian_check.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
