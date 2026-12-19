"""beef.timing: stage records, timing.json in cache entries, cache-hit behaviour.
No meep/meow needed."""
from __future__ import annotations

import json
import os

import numpy as np

from beef import timing
from beef.cache.store import lookup, save_run


def test_stage_records_wall_time_and_nesting():
    n0 = len(timing.records())
    with timing.stage("outer", tag=1):
        with timing.stage("inner"):
            pass
    recs = timing.since(n0)
    assert [r["stage"] for r in recs] == ["inner", "outer"]
    for r in recs:
        assert r["wall_s"] >= 0.0
        assert r["peak_rss_mb"] > 0.0
        assert r["ranks"] >= 1
        assert r["host"]
    assert recs[1]["tag"] == 1
    summary = timing.summarize(recs)
    assert summary["outer"]["calls"] == 1 and summary["inner"]["computed"] == 0


def test_timed_decorator_preserves_signature():
    import inspect

    @timing.timed("fn")
    def fn(a, save_dir=None):
        return a

    assert "save_dir" in inspect.signature(fn).parameters
    n0 = len(timing.records())
    assert fn(3) == 3
    assert timing.since(n0)[-1]["stage"] == "fn"


def test_save_run_writes_timing_json_and_hit_leaves_it(tmp_path):
    save_dir = str(tmp_path)
    cfg = {"solver_type": "Fake", "method": "solve_section", "x": 1.0}
    with timing.stage("fake.solve_section") as rec:
        folder = save_run(save_dir, cfg, np.zeros(3))
    path = os.path.join(folder, "timing.json")
    assert os.path.isfile(path)
    with open(path) as f:
        written = json.load(f)
    assert written["stage"] == "fake.solve_section"
    assert written["wall_s"] >= 0.0 and "peak_rss_mb" in written
    assert rec["cache_entries"] == [os.path.basename(folder)]

    mtime = os.path.getmtime(path)
    # A cache hit is a lookup with no save_run(): timing.json is untouched.
    with timing.stage("fake.solve_section"):
        assert lookup(save_dir, cfg) == folder
    assert os.path.getmtime(path) == mtime
    with open(path) as f:
        assert json.load(f) == written


def test_save_run_outside_a_stage_writes_no_timing(tmp_path):
    folder = save_run(str(tmp_path), {"solver_type": "Fake", "method": "m"}, np.ones(2))
    assert not os.path.exists(os.path.join(folder, "timing.json"))


class _FakeSim:
    resolution = 10.0

    class cell_size:  # noqa: N801 - mimics mp.Vector3
        x, y, z = 1.0, 2.0, 0.5

    def meep_time(self):
        return 12.5

    def timestep(self):
        return 250


def test_note_meep_run():
    with timing.stage("fake.run") as rec:
        timing.note_meep_run(_FakeSim())
    assert rec["meep_runs"] == [
        {"meep_time": 12.5, "timesteps": 250, "grid_cells": 10 * 20 * 5, "resolution": 10.0}]


def test_timings_json_at_exit(tmp_path):
    import subprocess
    import sys
    out = tmp_path / "t.json"
    code = ("from beef import timing\n"
            "with timing.stage('x'):\n    pass\n")
    env = dict(os.environ, BEEF_TIMINGS_JSON=str(out))
    subprocess.run([sys.executable, "-c", code], env=env, check=True)
    data = json.loads(out.read_text())
    assert data["summary"]["x"]["calls"] == 1


def test_timing_prefix_relabels_borrowed_methods():
    class Borrower:
        _timing_prefix = "lumerical"

    @timing.timed("fdtdx.section_mode_beta")
    def borrowed(self):
        return 1

    n0 = len(timing.records())
    borrowed(Borrower())
    borrowed(object())
    assert [r["stage"] for r in timing.since(n0)] == [
        "lumerical.section_mode_beta", "fdtdx.section_mode_beta"]


def test_lumerical_solver_methods_are_timed():
    from beef.solvers.lumerical_solver import LumericalFDTDSolver
    from beef.solvers.lumerical_eme import LumericalEMESolver
    for m in ("solve", "solve_section", "solve_section_multi_length", "solve_reflection",
              "section_mode_neff"):
        assert getattr(LumericalFDTDSolver, m)._beef_stage == f"lumerical.{m}"
    for m in ("solve_section", "section_mode_neff"):
        assert getattr(LumericalEMESolver, m)._beef_stage == f"lumerical_eme.{m}"
    # Not part of any cache key: a class attribute, not instance state.
    assert "_timing_prefix" not in vars(LumericalFDTDSolver(res=20.0))
