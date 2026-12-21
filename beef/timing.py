# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Per-stage wall-clock and memory bookkeeping.

Every solver stage BEEF times (``FDTDSolver.solve_section``,
``EMESolver.compute_modes``, the n_eff calibration, the cascade product,
``solve_length_sweep``, ...) runs inside :func:`stage`. That does three things:

* measures the stage's wall time with ``time.perf_counter``;
* appends a record to a process-wide timeline (:func:`records`), which
  ``HybridSolver`` copies into ``result.timings`` / ``last_timings``;
* lets ``beef.cache.save_run`` write the innermost active stage's record as
  ``timing.json`` next to ``config.json``, so a later cache hit still reports
  what the original solve cost. A cache hit never calls ``save_run``, so it
  leaves ``timing.json`` untouched.

Memory scope: ``peak_rss_mb`` is ``ru_maxrss`` of the **calling process** (one
MPI rank; the master rank in ``timing.json``) over its **whole lifetime up to
the end of the stage**. It is not a per-stage peak and not a job total; use
the scheduler's accounting (e.g. ``sacct MaxRSS``) for job-level memory.

The bookkeeping costs a few microseconds per stage and needs no opt-in.
"""
from __future__ import annotations

import contextvars
import functools
import os
import resource
import socket
import sys
import time
from contextlib import contextmanager
from typing import Any, Callable, Dict, Iterator, List, Optional

__all__ = [
    "stage", "timed", "records", "clear", "since", "summarize",
    "current_stage_record", "note_meep_run", "note_count", "peak_rss_mb", "n_ranks",
]

_STACK: contextvars.ContextVar[tuple] = contextvars.ContextVar("beef_stage_stack", default=())
_RECORDS: List[Dict[str, Any]] = []

_RANK_COUNT_VARS = ("SLURM_NTASKS", "OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "PMIX_SIZE")


def peak_rss_mb() -> float:
    """Process-lifetime peak RSS of this process, in MB (ru_maxrss)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Linux reports kB, macOS bytes.
    return rss / (1024.0 * 1024.0) if sys.platform == "darwin" else rss / 1024.0


def n_ranks() -> int:
    """MPI rank count: meep's own count when meep is loaded, else the launcher's."""
    mp = sys.modules.get("meep")
    if mp is not None:
        try:
            return int(mp.count_processors())
        except Exception:  # noqa: BLE001 - a bookkeeping helper must never raise
            pass
    for var in _RANK_COUNT_VARS:
        value = os.environ.get(var)
        if value and value.isdigit():
            return int(value)
    return 1


class _Active:
    __slots__ = ("record", "t0")

    def __init__(self, record: Dict[str, Any], t0: float):
        self.record = record
        self.t0 = t0


@contextmanager
def stage(name: str, **info: Any) -> Iterator[Dict[str, Any]]:
    """Time the enclosed block as stage ``name``; yields its (mutable) record."""
    record: Dict[str, Any] = {"stage": name, **info, "start_unix": time.time()}
    active = _Active(record, time.perf_counter())
    token = _STACK.set(_STACK.get() + (active,))
    try:
        yield record
    finally:
        _STACK.reset(token)
        _finish(active)
        _RECORDS.append(record)


def timed(name: str) -> Callable:
    """Decorator form of :func:`stage` for a method or function.

    A method's stage name is ``"<prefix>.<method>"``. When the instance has a
    ``_timing_prefix`` attribute, that prefix replaces the decorator's, so a
    method borrowed from another solver class is attributed to the solver that
    actually ran it (LumericalFDTDSolver calls FDTDXSolver's and FDTDSolver's
    calibration code, which would otherwise be labelled ``fdtdx.*``/``fdtd.*``)."""
    def deco(fn: Callable) -> Callable:
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            label = name
            prefix = getattr(args[0], "_timing_prefix", None) if args else None
            if isinstance(prefix, str):
                label = f"{prefix}.{name.split('.', 1)[-1]}"
            with stage(label):
                return fn(*args, **kwargs)
        wrapper._beef_stage = name
        return wrapper
    return deco


def _finish(active: _Active) -> Dict[str, Any]:
    rec = active.record
    rec["wall_s"] = time.perf_counter() - active.t0
    rec["peak_rss_mb"] = peak_rss_mb()
    rec["peak_rss_scope"] = "process lifetime, this rank"
    rec["ranks"] = n_ranks()
    rec["host"] = socket.gethostname()
    return rec


def current_stage_record() -> Optional[Dict[str, Any]]:
    """Snapshot of the innermost active stage, timed up to now (None if none)."""
    stack = _STACK.get()
    if not stack:
        return None
    active = stack[-1]
    snap = _finish(_Active(dict(active.record), active.t0))
    return snap


def mark_saved(folder: str) -> None:
    """Note on the innermost active stage that it wrote cache entry ``folder``."""
    stack = _STACK.get()
    if stack:
        stack[-1].record.setdefault("cache_entries", []).append(os.path.basename(folder))


def note_meep_run(sim) -> None:
    """Record a finished ``meep.Simulation.run`` on the innermost stage:
    meep time, executed time steps and grid-cell count."""
    stack = _STACK.get()
    if not stack:
        return
    try:
        res = float(sim.resolution)
        cs = sim.cell_size
        cells = 1
        for extent in (cs.x, cs.y, cs.z):
            n = int(round(float(extent) * res))
            cells *= max(n, 1)
        run = {
            "meep_time": float(sim.meep_time()),
            "timesteps": int(sim.timestep()),
            "grid_cells": cells,
            "resolution": res,
        }
    except Exception:  # noqa: BLE001 - bookkeeping must never break a solve
        return
    stack[-1].record.setdefault("meep_runs", []).append(run)


def note_count(key: str, n: int = 1) -> None:
    """Add ``n`` to counter ``key`` (e.g. ``"mpb_solves"``) on the innermost stage
    and every enclosing one, so a parent stage reports its children's total."""
    for active in _STACK.get():
        counts = active.record.setdefault("counts", {})
        counts[key] = counts.get(key, 0) + int(n)


def records() -> List[Dict[str, Any]]:
    """Every stage finished in this process so far (oldest first)."""
    return list(_RECORDS)


def since(n: int) -> List[Dict[str, Any]]:
    """Stages finished after ``len(records()) == n``."""
    return list(_RECORDS[n:])


def clear() -> None:
    _RECORDS.clear()


def summarize(recs: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
    """{stage: {"calls", "wall_s", "computed"}} totals. ``computed`` counts the
    calls that wrote a cache entry (i.e. actually ran, not cache hits)."""
    out: Dict[str, Dict[str, Any]] = {}
    for r in recs:
        s = out.setdefault(r["stage"], {"calls": 0, "wall_s": 0.0, "computed": 0})
        s["calls"] += 1
        s["wall_s"] += float(r.get("wall_s", 0.0))
        s["computed"] += 1 if r.get("cache_entries") else 0
    return out


def _write_records_at_exit(path: str) -> None:
    """atexit hook behind BEEF_TIMINGS_JSON: this process's stage records and
    their per-stage summary, written by the master rank only."""
    import json
    try:
        from .cache.store import is_master
        if not is_master():
            return
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w") as f:
            json.dump({"summary": summarize(_RECORDS), "records": _RECORDS}, f, indent=1)
    except Exception:  # noqa: BLE001 - never fail an exiting job over bookkeeping
        pass


if os.environ.get("BEEF_TIMINGS_JSON"):
    import atexit
    atexit.register(_write_records_at_exit, os.environ["BEEF_TIMINGS_JSON"])
