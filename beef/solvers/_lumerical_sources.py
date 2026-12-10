# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""`LumericalFDTDSolver.solve_source`: whole-device runs driven by a Gaussian beam, a dipole or a
TFSF plane wave instead of a mode source (BEEF #34), e.g. grating-coupler efficiency.

Kept in its own module (a mixin of `LumericalFDTDSolver`) so the mode-source code paths stay
untouched; it reuses the solver's scene, band, mode-expansion and run machinery.
"""
from __future__ import annotations

import math
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np

from .._log import get_logger
from .sources import DipoleSource, GaussianBeam, SOURCE_TYPES, TFSFSource

logger = get_logger(__name__)

UM = 1e-6
C0 = 299792458.0
_AX = {"x": 0, "y": 1, "z": 2}


class LumericalSourceRuns:
    """Mixin: `solve_source` and its scene helpers (see the module docstring)."""

    SOURCE_RUNS_VERSION = "v1"     # enters the cache key: bump when the scene rules change

    def _source_region(self, half: float) -> Tuple[Tuple[float, float], ...]:
        """((x_min, x_max), (y_min, y_max), (z_min, z_max)) of solve()'s whole-device region
        (inside the PML), um, as _scene draws it with pad=0."""
        x_min = -half
        x_max = x_min + self._whole(2 * half)
        ys = 0.5 * self._whole(self.sim_width)
        zs = 0.5 * self._whole(self.sim_height) if self.three_d else 0.0
        return (x_min, x_max), (-ys, ys), (-zs, zs)

    def _check_inside(self, what: str, lo: Sequence[float], hi: Sequence[float], region) -> None:
        axes = "xyz" if self.three_d else "xy"
        for a in axes:
            i = _AX[a]
            r0, r1 = region[i]
            if lo[i] < r0 - 1e-9 or hi[i] > r1 + 1e-9:
                raise ValueError(f"{what} spans {a} = [{lo[i]:g}, {hi[i]:g}] um, outside the simulation "
                                 f"region [{r0:g}, {r1:g}] um (inside the PML)")

    def _gaussian_spans(self, src: GaussianBeam, region) -> Dict[str, float]:
        """{transverse axis: span (um)} of the Gaussian's injection plane."""
        axes = [a for a in ("xyz" if self.three_d else "xy") if a != src.injection_axis]
        if src.span is not None:
            if len(src.span) != len(axes):
                raise ValueError(f"GaussianBeam.span needs {len(axes)} value(s) ({', '.join(axes)} span) "
                                 f"for injection along {src.injection_axis} in a {'3' if self.three_d else '2'}-D run")
            spans = dict(zip(axes, src.span))
        else:      # the widest plane centred on the beam that stays inside the region
            spans = {a: 2 * min(src.center[_AX[a]] - region[_AX[a]][0], region[_AX[a]][1] - src.center[_AX[a]])
                     for a in axes}
        for a, s in spans.items():
            if s < 3 * src.waist_radius:
                logger.warning("GaussianBeam: the %s span %.3g um is under 3 waist radii (w0 = %.3g um); "
                               "the beam is truncated", a, s, src.waist_radius)
        return spans

    def _add_free_source(self, f, src, region) -> None:
        """Draw `src` as the scene's "source" object (positions in um -> m)."""
        c = src.center if self.three_d else (src.center[0], src.center[1], 0.0)
        pos = {a: c[_AX[a]] * UM for a in "xyz"}
        if isinstance(src, (GaussianBeam, TFSFSource)) and not self.three_d and src.injection_axis == "z":
            raise ValueError("a 2-D run lies in the x-y plane: inject along x or y")
        if isinstance(src, GaussianBeam):
            spans = self._gaussian_spans(src, region)
            lo = [c[i] - 0.5 * spans.get(a, 0.0) for a, i in _AX.items()]
            hi = [c[i] + 0.5 * spans.get(a, 0.0) for a, i in _AX.items()]
            self._check_inside("GaussianBeam", lo, hi, region)
            f.addgaussian(name="source")
            # orientation first: changing the injection axis re-lays out the source
            f.setnamed("source", "injection axis", f"{src.injection_axis}-axis")
            f.setnamed("source", "direction", src.direction.capitalize())
            props = dict(pos, **{f"{a} span": s * UM for a, s in spans.items()})
            props.update({"angle theta": float(src.angle_theta), "angle phi": float(src.angle_phi),
                          "polarization angle": float(src.polarization_angle),
                          "waist radius w0": float(src.waist_radius) * UM,
                          "distance from waist": float(src.distance_from_waist) * UM,
                          # the waist (and tilt) hold at every wavelength, not only the centre one
                          "frequency dependent profile": True})
        elif isinstance(src, TFSFSource):
            size = src.size if self.three_d else (src.size[0], src.size[1], 0.0)
            lo = [c[i] - 0.5 * size[i] for i in range(3)]
            hi = [c[i] + 0.5 * size[i] for i in range(3)]
            self._check_inside("TFSFSource", lo, hi, region)
            f.addtfsf(name="source")
            f.setnamed("source", "injection axis", f"{src.injection_axis}-axis")
            f.setnamed("source", "direction", src.direction.capitalize())
            props = dict(pos, **{f"{a} span": size[_AX[a]] * UM for a in ("xyz" if self.three_d else "xy")})
            props.update({"angle theta": float(src.angle_theta), "angle phi": float(src.angle_phi),
                          "polarization angle": float(src.polarization_angle)})
        elif isinstance(src, DipoleSource):
            self._check_inside("DipoleSource", c, c, region)
            f.adddipole(name="source")
            props = dict(pos, **{"dipole type": f"{src.dipole_type.capitalize()} dipole",
                                 "theta": float(src.theta), "phi": float(src.phi)})
        else:
            raise TypeError(f"source must be one of {[t.__name__ for t in SOURCE_TYPES]}, got {type(src).__name__}")
        for k, v in props.items():
            f.setnamed("source", k, v)
        # a script-added source overrides the global band (0.4-0.7 um) unless told not to
        f.setnamed("source", "override global source settings", False)

    def _flux_plane(self, f, name: str, axis: str, pos: float, region) -> None:
        """Full-region DFT power monitor normal to `axis` at `pos` (um)."""
        if axis not in ("xyz" if self.three_d else "xy"):
            raise ValueError(f"flux plane {name!r}: axis must be x, y{' or z' if self.three_d else ''}")
        r0, r1 = region[_AX[axis]]
        if not r0 < pos < r1:
            raise ValueError(f"flux plane {name!r} at {axis} = {pos:g} um lies outside the region [{r0:g}, {r1:g}]")
        kw = {axis: pos * UM}
        for a in ("xyz" if self.three_d else "xy"):
            if a != axis:
                lo, hi = region[_AX[a]]
                kw[a], kw[f"{a}_span"] = 0.5 * (lo + hi) * UM, (hi - lo) * UM
        if self.three_d:
            mtype = f"2D {axis.upper()}-normal"
        else:
            mtype = "Linear Y" if axis == "x" else "Linear X"
        f.addpower(name=name, monitor_type=mtype, **kw)

    @staticmethod
    def _spectrum(r, key: str, wl) -> np.ndarray:
        """[n_wl] result `key` of a monitor result dict, reordered to the caller's wavelengths."""
        lam = np.asarray(r["lambda"], float).ravel() / UM
        val = np.asarray(r[key], float).ravel()
        order = [int(np.argmin(np.abs(lam - w))) for w in np.asarray(wl, float)]
        if np.max(np.abs(lam[order] - np.asarray(wl, float))) > 1e-6:
            raise ValueError("Lumerical monitor wavelengths do not match the requested ones")
        return val[order]

    def solve_source(self, geometry, wavelengths, source, n_modes: Optional[int] = None,
                     measure_inputs: bool = False, flux_planes: Optional[Mapping[str, Tuple[str, float]]] = None,
                     save_dir: Optional[str] = None, cache_only: bool = False, **kwargs) -> Dict[str, Any]:
        """Whole-device run excited by a `GaussianBeam`, `DipoleSource` or `TFSFSource` (BEEF #34).

        Same domain as ``solve()``: the device plus `waveguide_length` of access guide each side,
        its polygons extended into the PML, y over `sim_width` and z over `sim_height` (put a
        grating coupler's beam below the top of that window). Measured:

        - mode-expansion ports "out_i" monitor_margin before the far (+x) PML at each
          ``output_monitor_centers`` entry, light travelling +x, as ``solve()``;
        - with `measure_inputs`, "in_k" at the near (-x) normalization plane of each
          ``geometry.input_ys`` entry, light travelling -x (e.g. a grating coupler's
          other direction);
        - `flux_planes`: {name: (axis, position um)} full-region power planes.

        Returns a dict:
            "wavelengths": [n_wl]; "ports": port names;
            "amplitudes": {port: [n_wl, n_modes] complex}: power-normalized mode amplitudes,
                |a|^2 = power in that mode / source power. Their phase is relative to the
                source's own and is not referenced to a mode plane;
            "T": {port: [n_wl, n_modes]} = |amplitudes|^2 (the coupling efficiency into each
                mode, e.g. a grating coupler's, of mode 1);
            "port_flux": {port: [n_wl]}: net power through the port window / source power
                (sign: + along +x);
            "flux": {name: [n_wl]}: net power through each flux plane / source power
                (sign: + along +axis);
            "source_power": [n_wl] Lumerical's source power (W) everything is normalized to;
            "purcell" (DipoleSource only): [n_wl] radiated / homogeneous-medium power.

        Not with symmetry planes or varFDTD. `n_modes`: modes per port (default
        num_output_modes)."""
        if not isinstance(source, SOURCE_TYPES):
            raise TypeError(f"source must be one of {[t.__name__ for t in SOURCE_TYPES]}, got {type(source).__name__}")
        if self.varfdtd_reference is not None:
            raise NotImplementedError("solve_source: 3-D / 2-D FDTD only (not varFDTD)")
        if self.y_symmetry is not None or self.z_symmetry is not None:
            raise ValueError("solve_source: symmetry planes are not supported (the source power "
                             "would refer to the half domain)")
        wl = np.atleast_1d(np.asarray(wavelengths, float))
        if wl.size > 2 and np.ptp(np.diff(wl)) > 1e-9 * np.mean(wl):
            raise ValueError("LumericalFDTDSolver: wavelengths must be evenly spaced")
        n_modes = int(self.num_output_modes if n_modes is None else n_modes)
        if n_modes < 1:
            raise ValueError("n_modes must be >= 1")
        flux_planes = {str(k): (str(v[0]), float(v[1])) for k, v in dict(flux_planes or {}).items()}
        half = geometry.total_length / 2 + self.waveguide_length
        region = self._source_region(half)
        x_in, x_out = -half + self.monitor_margin, half - self.monitor_margin
        ports = [(f"out_{i}", x_out, float(yc), float(w), "Forward")
                 for i, (yc, w) in enumerate(zip(self.output_monitor_centers, self._output_widths()))]
        if measure_inputs:
            aperture_at = getattr(geometry, "source_aperture_at", None)
            for k, y in enumerate(getattr(geometry, "input_ys", [0.0])):
                w = self.sim_width - 2 * abs(float(y))
                if aperture_at is not None:
                    ap = aperture_at(-half + self.source_margin, input_idx=k, **kwargs)
                    if ap is not None:
                        w = min(ap, w)
                ports.append((f"in_{k}", x_in, float(y), float(w), "Backward"))
        if not ports and not flux_planes:
            raise ValueError("solve_source measures nothing: set output_monitor_centers, "
                             "measure_inputs=True or flux_planes")
        stub = self.waveguide_length + self.dpml + self.SECTION_PAD

        def compute():
            polys = {layer: [[tuple(map(float, v)) for v in p] for p in ps]
                     for layer, ps in geometry.polygons(stub_length=stub).items() if layer != (1, 0)}
            out = {"wavelengths": wl, "ports": [p[0] for p in ports], "amplitudes": {}, "T": {},
                   "port_flux": {}, "flux": {}}
            with self._fsp_dir() as d, self._session() as f:
                self._scene(f, geometry, wl, -half, half, 0.0, 0.0, kwargs, polys=polys, pad=0.0)
                self._add_free_source(f, source, region)
                self._band(f, wl)
                for name, x, yc, w, _ in ports:
                    self._expansion_plane(f, name, x, yc, w, range(1, n_modes + 1))
                for name, (axis, pos) in flux_planes.items():
                    self._flux_plane(f, f"flux_{name}", axis, pos, region)
                fsp = self._project_path(d, f"source_{source.kind}")
                f.save(fsp)
                self._run(f, fsp)
                freq = C0 / (wl * UM)
                out["source_power"] = np.abs(np.asarray(f.sourcepower(freq), float)).ravel()
                for name, _, _, _, direction in ports:
                    a = self._amplitudes(f, name, direction, wl)
                    out["amplitudes"][name] = np.conj(a) if self.CONJUGATE else a
                    out["T"][name] = np.abs(a) ** 2
                    out["port_flux"][name] = self._spectrum(f.getresult(f"{name}_dft", "T"), "T", wl)
                for name in flux_planes:
                    out["flux"][name] = self._spectrum(f.getresult(f"flux_{name}", "T"), "T", wl)
                if isinstance(source, DipoleSource):
                    out["purcell"] = (np.abs(np.asarray(f.dipolepower(freq), float)).ravel()
                                      / out["source_power"])
            return out

        def config():
            from ..cache import build_whole_device_config
            call = dict(wavelengths=wl, kwargs=kwargs, source=source.cache_key(), n_modes=n_modes,
                        ports=[p[:4] for p in ports], flux_planes=flux_planes,
                        source_runs=self.SOURCE_RUNS_VERSION, lumerical=self._version_key())
            return build_whole_device_config(self, "solve_source", call, geometry,
                                             geometry.polygons(stub_length=stub))

        return self._cached("solve_source", save_dir, cache_only, compute, config)
