"""beef.cache.migrate: pre-fix entries (decay_tol stored as 0.0, no backward_read
key) become hits under current keys; backward-read entries only on opt-in."""
from __future__ import annotations

import copy
import json
import os

import numpy as np

from beef.cache.config import _solver_config
from beef.cache.migrate import migrate
from beef.cache.store import _lookup_local, load_result, save_run
from beef.solvers.fdtd import FDTDSolver


def _current_config(backward: bool):
    """A config as current code fingerprints it (decay_tol=1e-11 kept)."""
    call = {"x0": 0.0, "x1": 4.0, "wavelengths": [1.55],
            "resolved_layout": {"alpha_idx": 1 if backward else 0}}
    if backward:
        call["backward_read"] = "reversed_k"
    return {
        "cache_schema_version": 1, "solver_type": "FDTDSolver",
        "solver_config": _solver_config(FDTDSolver(decay_tol=1e-11), "solve_section"),
        "method": "solve_section", "call_kwargs": call,
        "geometry_class": "MMI", "geometry_polygons": {},
    }


def _old_style(config):
    """The same entry as the pre-fix code wrote it."""
    old = copy.deepcopy(config)
    assert old["solver_config"]["decay_tol"] == 1e-11
    old["solver_config"]["decay_tol"] = 0.0
    old["call_kwargs"].pop("backward_read", None)
    return old


def test_migrated_forward_entry_hits(tmp_path):
    save_dir = str(tmp_path)
    current = _current_config(backward=False)
    old_folder = save_run(save_dir, _old_style(current), np.arange(4.0))
    assert _lookup_local(save_dir, current) is None          # the miss being fixed

    rows = migrate(save_dir, decay_tol=1e-11)
    assert [r["status"] for r in rows] == ["migrated"]
    hit = _lookup_local(save_dir, current)
    assert hit is not None and hit != old_folder
    np.testing.assert_array_equal(load_result(hit), np.arange(4.0))
    with open(os.path.join(hit, "migrated_from.json")) as f:
        assert json.load(f)["from_entry"] == os.path.basename(old_folder)
    assert os.path.isfile(os.path.join(old_folder, "config.json"))   # original kept

    # Idempotent: nothing new on a second pass.
    n = len(os.listdir(save_dir))
    statuses = sorted(r["status"] for r in migrate(save_dir, decay_tol=1e-11))
    assert statuses == ["already migrated", "current"]
    assert len(os.listdir(save_dir)) == n


def test_backward_entry_needs_opt_in(tmp_path):
    save_dir = str(tmp_path)
    current = _current_config(backward=True)
    save_run(save_dir, _old_style(current), np.ones(2))

    rows = migrate(save_dir, decay_tol=1e-11)
    assert rows[0]["status"].startswith("skipped")
    assert _lookup_local(save_dir, current) is None

    rows = migrate(save_dir, decay_tol=1e-11, include_backward=True)
    assert rows[0]["status"] == "migrated"
    assert _lookup_local(save_dir, current) is not None


def test_dry_run_writes_nothing(tmp_path):
    save_dir = str(tmp_path)
    save_run(save_dir, _old_style(_current_config(backward=False)), np.ones(1))
    before = sorted(os.listdir(save_dir))
    assert migrate(save_dir, decay_tol=1e-11, dry_run=True)[0]["status"] == "would migrate"
    assert sorted(os.listdir(save_dir)) == before
