# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Concurrent independent Lumerical runs (BEEF #35).

`run_concurrent` runs independent solver calls (sections of a hybrid chain, the lengths of an
EME-body calibration, separate wavelength bands, ...) with at most `max_concurrent` running at
once, each in a worker thread with its own Lumerical session and engine subprocess. A session
is a separate Lumerical process and the engine a subprocess, so the threads overlap the solves
(the GIL is released while they wait); BEEF's result cache (`save_dir`) is safe to share.

Why not Lumerical's own job manager (``addjob`` / ``runjobs``)? It launches through the
resource manager, which, like ``fdtd.run()``, does not start runs on headless Linux (PACE,
2025 R1: ``runjobs`` returned after 2 s with neither project run), and it can only queue projects
that one session built: the result reading of every BEEF method would have to be split from its
scene building. A thread per call reuses BEEF's engine route (``run_mode="engine"``, MPI
included) unchanged.

Licenses (PACE, 2025 R1, FlexNet ``lmstat``): each engine holds one ``lum_fdtd_solve`` seat,
whatever its thread count (1-24 measured; MPI with 4-16 processes on one node too); the
sessions (``lum_fdtd_gui``) of one user on one host share a single seat (8 concurrent: 1). A failed checkout does not queue: the
engine exits with "License error" in under a second and a session fails to open
("Failed to start messaging, check licenses"), so `retries` re-runs calls that failed on a
license error after `retry_delay` seconds. See docs/lumerical.md.

    from functools import partial
    from beef.solvers.lumerical_jobs import run_concurrent

    s = LumericalFDTDSolver(res=25, threads=6)            # 4 x 6 threads on a 24-core node
    calls = [partial(s.solve_section, geo, wl, x0, x1, 1, 2, save_dir="cache")
             for (x0, x1) in sections]
    Ts = run_concurrent(calls, max_concurrent=4)          # results in the order of `calls`
"""
from __future__ import annotations

import time
from concurrent.futures import ThreadPoolExecutor
from typing import Any, Callable, List, Optional, Sequence

from .._log import get_logger

logger = get_logger(__name__)


def is_license_error(exc: BaseException) -> bool:
    """True for a failure that names a license (engine checkout, session start-up's
    "Failed to start messaging, check licenses"), the failures worth retrying later."""
    return "licen" in str(exc).lower()


def run_concurrent(calls: Sequence[Callable[[], Any]], max_concurrent: int = 2, *, retries: int = 0,
                   retry_delay: float = 60.0, retry_if: Callable[[BaseException], bool] = is_license_error,
                   return_exceptions: bool = False) -> List[Any]:
    """Run independent zero-argument `calls` (e.g. ``functools.partial(solver.solve_section,
    ...)``) with at most `max_concurrent` at once; returns their results in the order given.

    Each call opens its own Lumerical session (one GUI seat) and engine (its solve seats), so
    `max_concurrent` bounds the seats held at once. Give each engine its share of the cores
    (``threads=cores // max_concurrent``); with ``threads=None`` every engine takes all of them.
    Use ``run_mode="engine"`` (the default except for GPU on Windows): API-started runs share the
    per-user resource manager settings.

    Args:
        max_concurrent: simultaneous calls (sessions and engines); 1 runs them one by one.
        retries: extra attempts for a call whose exception satisfies `retry_if` (default: a
            license error, which the engine reports instead of waiting for a seat).
        retry_delay: seconds before a retry.
        return_exceptions: True puts a failed call's exception in its result slot; False
            (default) raises the first failure (by call order) once all calls have finished.
    """
    calls = list(calls)
    if int(max_concurrent) < 1:
        raise ValueError("max_concurrent must be >= 1")
    if int(retries) < 0:
        raise ValueError("retries must be >= 0")

    def attempt(i: int):
        for k in range(int(retries) + 1):
            try:
                return calls[i]()
            except Exception as e:                       # noqa: BLE001 - re-raised below
                if k == int(retries) or not retry_if(e):
                    raise
                logger.warning("run_concurrent: call %d failed (%s); retry %d/%d in %.0f s",
                               i, str(e)[-300:], k + 1, retries, retry_delay)
                time.sleep(retry_delay)

    results: List[Any] = [None] * len(calls)
    first_error: Optional[BaseException] = None
    with ThreadPoolExecutor(max_workers=int(max_concurrent), thread_name_prefix="beef-lumerical") as pool:
        futures = [pool.submit(attempt, i) for i in range(len(calls))]
        for i, fut in enumerate(futures):
            try:
                results[i] = fut.result()
            except Exception as e:                       # noqa: BLE001
                if return_exceptions:
                    results[i] = e
                elif first_error is None:
                    first_error = e
    if first_error is not None:
        n = sum(f.exception() is not None for f in futures)
        logger.error("run_concurrent: %d of %d calls failed", n, len(calls))
        raise first_error
    return results
