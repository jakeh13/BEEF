# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Eigenmode amplitudes on FDTD monitor planes with one MPB solve per mode.

``Simulation.get_eigenmode_coefficients()`` runs a fresh MPB solve for every
(band, frequency) on every call. A hybrid FDTD section calls it once per
(excited band, measured band, monitor plane), so the same measure-plane mode is
solved ``n_excite`` times, and a merged multi-length calibration domain solves
the identical straight-waveguide mode again at every one of its monitors. In
the C1 benchmark that solve count, not the time stepping, dominated the FDTD
stages (2x2 MMI, 11 wavelengths: 3,570 MPB solves, 4,886 s of 19,605 s
stepping).

:class:`ModeReadBatch` collects every read of a sequence of runs that share one
structure (one ``solve_section()`` / ``solve_section_multi_length()`` call),
keeps each run's monitor DFT data (``get_flux_data``), and evaluates the reads
after the last run with

* one ``fields::get_eigenmode`` solve per (plane class, band, read direction,
  frequency), solved with the frequency-to-frequency k guess
  ``fields::get_eigenmode_coefficients`` uses;
* meep's own ``fields::get_mode_flux_overlap`` / ``get_mode_mode_overlap`` and
  the normalization/direction formula of ``fields::get_eigenmode_coefficients``
  (meep 1.36 ``src/mpb.cpp``), so the Yee-grid interpolation, the MPB-to-Yee
  renormalization and the forward/backward assignment are meep's, not a copy.

A *plane class* is a set of monitor planes with the same normal, transverse
centre, size and permittivity on the plane (``Simulation.get_array`` of
``Dielectric``). MPB samples only the permittivity on the plane, and an
eigenmode solved at plane ``c1`` evaluated at ``c2`` is the ``c2`` solve times
``exp(i 2 pi Gk.(c1 - c2))`` (``eigenmode_amplitude`` is ``u(r_perp)
exp(i 2 pi Gk.(r - center))``), so the class shares one solve and each member
gets that phase. Backward reads keep the reversed-k solve (fdtd.py
``_BACKWARD_READ_KEY``) and the NaN marking of failed reversed-k solves
(``_mark_failed_reads``).

The two overlap routines take a ``std::complex<double>[2]`` that meep's SWIG
layer has no typemap for, so they are called through ``ctypes`` on the
extension's own symbols. The path is skipped (legacy per-read
``get_eigenmode_coefficients``) when the symbols cannot be found, the
simulation has symmetries, or ``FDTDSolver(shared_mode_reads=False)``.
``BEEF_MODE_READ_CHECK=1`` evaluates every read both ways and logs the largest
difference (validation only: it costs the legacy solves on top).

MPI: every call here is collective in the same order on every rank (the MPB
solve samples the permittivity collectively, the overlaps ``sum_to_all``), and
each rank keeps only its own chunks' DFT data. The solves are not distributed
over ranks the way ``EMESolver`` distributes meow solves (68ba9dc): the
overlap needs the eigenmode data on every rank that owns part of the plane.
"""
from __future__ import annotations

import ctypes
import logging
import os
from collections import OrderedDict
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from .. import timing as _timing

logger = logging.getLogger(__name__)

__all__ = ["ModeReadBatch", "overlap_functions", "available", "legacy_count"]

# Mangled names of fields::get_mode_flux_overlap / get_mode_mode_overlap
# (libc++ first, then libstdc++).
_SYMBOLS = {
    "flux": (
        "_ZN4meep6fields21get_mode_flux_overlapEPvNS_8dft_fluxEiPNSt3__17complexIdEE",
        "_ZN4meep6fields21get_mode_flux_overlapEPvNS_8dft_fluxEiPSt7complexIdE",
    ),
    "mode": (
        "_ZN4meep6fields21get_mode_mode_overlapEPvS1_NS_8dft_fluxEPNSt3__17complexIdEE",
        "_ZN4meep6fields21get_mode_mode_overlapEPvS1_NS_8dft_fluxEPSt7complexIdE",
    ),
}
_FNS: Any = None  # None = not looked up yet, False = unavailable


def overlap_functions():
    """(mode_flux, mode_mode) ctypes callables, or None when unavailable.

    ``dft_flux`` has a user-declared copy constructor and destructor, so the
    Itanium C++ ABI passes it by reference to a caller-owned copy; passing the
    address of the live object is equivalent (the callee only reads it, and
    the caller -- us -- destroys nothing)."""
    global _FNS
    if _FNS is None:
        _FNS = False
        try:
            import meep._meep as _m
            lib = ctypes.CDLL(_m.__file__)
            found = {}
            for key, names in _SYMBOLS.items():
                for name in names:
                    try:
                        found[key] = getattr(lib, name)
                        break
                    except AttributeError:
                        continue
            if len(found) == 2:
                f, m = found["flux"], found["mode"]
                f.restype = None
                f.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                              ctypes.c_int, ctypes.c_void_p]
                m.restype = None
                m.argtypes = [ctypes.c_void_p] * 5
                _FNS = (f, m)
        except Exception as exc:  # noqa: BLE001 - fall back to the legacy read
            logger.info("shared mode reads unavailable (%s); using "
                        "get_eigenmode_coefficients() per read", exc)
    return _FNS or None


def available(sim) -> bool:
    """True when ``sim`` can use the shared path (symbols found, no symmetries)."""
    return overlap_functions() is not None and not getattr(sim, "symmetries", None)


def _ptr(obj) -> int:
    return int(getattr(obj, "this", obj))


def legacy_count(n: int) -> None:
    """Count ``n`` MPB solves done by a legacy get_eigenmode_coefficients read."""
    _timing.note_count("mpb_solves", n)


def _coefficient_pair(sim, em, flux, nf: int, phase: complex) -> Tuple[complex, complex]:
    """meep's fields::get_eigenmode_coefficients() pair (index 0, index 1) of
    mode ``em`` on ``flux`` at frequency index ``nf``; ``phase`` multiplies the
    mode-flux overlap (translation of the mode within its plane class)."""
    fo, mo = overlap_functions()
    mf = np.zeros(2, dtype=np.complex128)
    mm = np.zeros(2, dtype=np.complex128)
    fptr = _ptr(sim.fields)
    xptr = _ptr(flux.swigobj)
    eptr = _ptr(em)
    fo(fptr, eptr, xptr, int(nf), mf.ctypes.data)
    mo(fptr, eptr, eptr, xptr, mm.ctypes.data)
    mf = mf * phase
    cplus = 0.5 * (mf[0] + mf[1])
    cminus = 0.5 * (mf[0] - mf[1])
    normfac = 0.5 * (mm[0] + mm[1])
    if normfac == 0:
        normfac = 1.0
    csc = np.sqrt(1.0 / abs(normfac))
    if em.group_velocity > 0.0:
        return cplus * csc, cminus * csc
    return cminus * csc, cplus * csc


def _destroy(em) -> None:
    import meep as mp
    try:
        em.thisown = False
        mp.destroy_eigenmode_data(em, True)
    except Exception:  # noqa: BLE001 - a leak is better than a crash
        pass


class _Request:
    __slots__ = ("run", "name", "band", "axis", "alpha_idx")

    def __init__(self, run, name, band, axis, alpha_idx):
        self.run, self.name, self.band, self.axis, self.alpha_idx = run, name, band, axis, alpha_idx


class ModeReadBatch:
    """Deferred eigenmode reads of several runs over one structure.

    Usage (every rank, same order)::

        batch = ModeReadBatch(parity)
        for k in runs:
            sim = ...; flux = sim.add_mode_monitor(...)
            batch.begin_run()
            sim.run(...)
            h = batch.request("norm", flux, band, "x", alpha_idx)
            batch.end_run(sim)          # snapshots this run's monitors
            if not last: sim.reset_meep()
        amps = batch.resolve(sim)       # sim = the last run, not yet reset
        amps[h]  # == _mode_amplitude(sim_k, flux, band, parity, "x", alpha_idx)

    Every run must create the same named monitors (same regions, same
    structure); only the sources may differ."""

    def __init__(self, parity):
        self.parity = parity
        self._runs: List[Dict[str, Any]] = []
        self._cur: "OrderedDict[str, Any]" = OrderedDict()
        self._requests: List[_Request] = []

    def begin_run(self) -> None:
        self._runs.append({})
        self._cur = OrderedDict()

    def request(self, name: str, flux, band: int, axis: str, alpha_idx: int) -> int:
        prev = self._cur.get(name)
        if prev is not None and prev is not flux:
            raise ValueError(f"ModeReadBatch: monitor name {name!r} reused for a second monitor")
        self._cur[name] = flux
        self._requests.append(_Request(len(self._runs) - 1, name, int(band), axis, int(alpha_idx)))
        return len(self._requests) - 1

    def end_run(self, sim) -> None:
        run = self._runs[-1]
        for name, flux in self._cur.items():
            run[name] = sim.get_flux_data(flux)

    # -- evaluation ---------------------------------------------------------

    def _plane_classes(self, sim) -> Dict[str, Tuple[int, str, float]]:
        """{name: (class id, reference name, offset along the normal from it)}."""
        import meep as mp
        reps: List[Tuple[Tuple, np.ndarray, str, float]] = []
        out: Dict[str, Tuple[int, str, float]] = {}
        for name, flux in self._cur.items():
            reg = flux.regions[0]
            c, s = reg.center, reg.size
            normal = int(flux.normal_direction)
            along = (c.x, c.y, c.z)[normal]
            trans = tuple(round(v, 9) for i, v in enumerate((c.x, c.y, c.z)) if i != normal)
            size = tuple(round(v, 9) for v in (s.x, s.y, s.z))
            freqs = tuple(np.round(np.asarray(mp.get_flux_freqs(flux), dtype=float), 12))
            sig = (normal, trans, size, freqs)
            eps = np.asarray(sim.get_array(component=mp.Dielectric, center=c, size=s), dtype=float)
            cid = None
            for i, (rsig, reps_eps, rname, ralong) in enumerate(reps):
                if (rsig == sig and reps_eps.shape == eps.shape
                        and np.allclose(eps, reps_eps, rtol=0.0, atol=1e-6 * max(1.0, float(np.max(eps))))):
                    cid = i
                    out[name] = (i, rname, along - ralong)
                    break
            if cid is None:
                reps.append((sig, eps, name, along))
                out[name] = (len(reps) - 1, name, 0.0)
        return out

    def _solve_chain(self, sim, flux, band: int, axis: str, alpha_idx: int):
        """[(eigenmode_data | None)] over the monitor frequencies, k guesses
        chained as in fields::get_eigenmode_coefficients()."""
        import meep as mp
        import meep._meep as _m
        freqs = np.asarray(mp.get_flux_freqs(flux), dtype=float)
        if alpha_idx == 1:
            kback = mp.vec(-1, 0, 0) if axis == "x" else mp.vec(0, -1, 0)
            d = mp.NO_DIRECTION
        else:
            d = flux.normal_direction
        kp = mp.vec(0.0, 0.0, 0.0)
        modes = []
        for nf, f in enumerate(freqs):
            kdom = np.zeros(3)
            kpt = kback if alpha_idx == 1 else kp
            em = _m._get_eigenmode(sim.fields, float(f), d, flux.where, flux.where, int(band),
                                   kpt, True, self.parity, 0.0, 1e-12, kdom)
            _timing.note_count("mpb_solves", 1)
            if em is None:
                modes.append(None)
                continue
            modes.append(em)
            if alpha_idx == 0 and nf + 1 < len(freqs):
                g = _gk(em)
                kabs = float(np.linalg.norm(g))
                nz = np.count_nonzero(g)
                vg = float(em.group_velocity)
                if kabs > 0 and nz <= 1 and vg != 0:
                    g2 = g + g * ((freqs[nf + 1] - f) / (vg * kabs))
                    kp = mp.vec(float(g2[0]), float(g2[1]), float(g2[2]))
        return modes

    def resolve(self, sim) -> List[np.ndarray]:
        """Amplitudes of every request, in request order ([nfreq], monitor order)."""
        from .fdtd import _mark_failed_reads  # lazy: fdtd imports this module
        import meep as mp
        if not self._runs:
            return []
        live = self._cur
        check = os.environ.get("BEEF_MODE_READ_CHECK", "") not in ("", "0")
        with _timing.stage("fdtd.mode_reads", requests=len(self._requests),
                           runs=len(self._runs)) as rec:
            classes = self._plane_classes(sim)
            rec["plane_classes"] = len({c[0] for c in classes.values()})
            nfreq = len(mp.get_flux_freqs(next(iter(live.values()))))
            out: List[Optional[np.ndarray]] = [None] * len(self._requests)
            groups: "OrderedDict[Tuple, List[int]]" = OrderedDict()
            for i, r in enumerate(self._requests):
                cid, ref, _ = classes[r.name]
                groups.setdefault((cid, ref, r.band, r.axis, r.alpha_idx), []).append(i)
            loaded: Optional[Tuple[int, str]] = None
            max_abs = max_rel = 0.0
            for (cid, ref, band, axis, alpha_idx), idxs in groups.items():
                modes = self._solve_chain(sim, live[ref], band, axis, alpha_idx)
                try:
                    # load each (run, monitor) once per group
                    by_data: "OrderedDict[Tuple[int, str], List[int]]" = OrderedDict()
                    for i in idxs:
                        r = self._requests[i]
                        by_data.setdefault((r.run, r.name), []).append(i)
                    for (run, name), ids in by_data.items():
                        flux = live[name]
                        if loaded != (run, name):
                            sim.load_flux_data(flux, self._runs[run][name])
                            loaded = (run, name)
                        shift = classes[name][2]
                        a = np.zeros(nfreq, dtype=complex)
                        for nf, em in enumerate(modes):
                            if em is None:
                                continue
                            # mode solved at the class reference plane, read
                            # `shift` further along the normal (module docstring)
                            gk = _gk(em)[int(flux.normal_direction)]
                            phase = np.exp(2j * np.pi * gk * shift)
                            a[nf] = _coefficient_pair(sim, em, flux, nf, phase)[0]
                        if alpha_idx == 1:
                            a = _mark_failed_reads(a, band, sim, flux)
                        if check:
                            from .fdtd import _mode_amplitude_legacy
                            ref_a = _mode_amplitude_legacy(sim, flux, band, self.parity, axis,
                                                           alpha_idx)
                            ok = np.isfinite(ref_a) & np.isfinite(a)
                            if ok.any():
                                d = np.abs(a[ok] - ref_a[ok])
                                scale = max(float(np.max(np.abs(ref_a[ok]))), 1e-300)
                                max_abs = max(max_abs, float(d.max()))
                                max_rel = max(max_rel, float(d.max()) / scale)
                        for i in ids:
                            out[i] = a
                finally:
                    for em in modes:
                        if em is not None:
                            _destroy(em)
            if check:
                rec["check_max_abs"] = max_abs
                rec["check_max_rel"] = max_rel
                logger.info("BEEF_MODE_READ_CHECK: shared vs legacy reads max|d| %.3e, "
                            "max|d|/max|a| %.3e over %d requests", max_abs, max_rel,
                            len(self._requests))
            rec["groups"] = len(groups)
        return out  # type: ignore[return-value]


def _gk(em) -> np.ndarray:
    import meep._meep as _m
    v = _m._get_eigenmode_Gk(em)
    return np.array([v.x, v.y, v.z], dtype=float)
