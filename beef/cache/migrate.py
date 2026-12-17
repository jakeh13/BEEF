# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""One-time migration of cache entries written before two key changes.

1. **decay_tol.** Keys used to round every float to 9 decimals, so a solver
   ``decay_tol`` below 5e-10 was stored as ``0.0``. Keys now keep small solver
   parameters to 12 significant figures (see ``config._round_param``), so those
   old entries never match again. The real tolerance is not recoverable from
   the entry; the caller states it (``--decay-tol``, 1e-11 for every shipped
   example that used a tolerance below 5e-10).
2. **backward_read.** FDTD results that read a backward mode amplitude carry
   ``call_kwargs["backward_read"] = "reversed_k"`` since the grid-aligned
   backward-read fix (``fdtd._BACKWARD_READ_KEY``). Older entries lack the key
   on purpose: they were computed with the OLD read, which undercounts on a
   grid-aligned monitor plane. Adding the key serves those old numbers as if
   they used the fixed read, so this is opt-in (``--include-backward``) and the
   migrated entry records that it did so in ``migrated_from.json``.

Migrated entries are written under their new keys next to the originals.
Nothing is deleted or overwritten, and re-running is a no-op. Mode-family
pointers (superset reuse) are not migrated: exact-key lookups hit; a request
for fewer modes than an entry holds re-simulates once.

    python -m beef.cache.migrate SAVE_DIR --decay-tol 1e-11 [--include-backward] [--dry-run]
"""
from __future__ import annotations

import argparse
import copy
import json
import os
from typing import Any, Dict, List, Optional

from .store import _folder, _lookup_local, load_result, save_run

BACKWARD_READ = ("backward_read", "reversed_k")   # == solvers.fdtd._BACKWARD_READ_KEY


def reads_backward(config: Dict[str, Any]) -> bool:
    """True when this FDTD entry's result includes a backward mode-amplitude read
    (the same conditions under which current code adds the backward_read key)."""
    if config.get("solver_type") != "FDTDSolver":
        return False
    ck = config.get("call_kwargs") or {}
    if config.get("method") == "solve_reflection":
        return True
    ports = [ck.get(p) for p in ("excite_port", "measure_port")]
    if any(isinstance(p, dict) for p in ports):
        return any(isinstance(p, dict) and p.get("sign") == -1 for p in ports)
    layout = ck.get("resolved_layout") or {}
    return layout.get("alpha_idx") == 1


def migrated_config(
    config: Dict[str, Any], decay_tol: Optional[float], include_backward: bool,
) -> Optional[Dict[str, Any]]:
    """The config this entry would have under current keys, or None when it needs
    no migration or must not be migrated (backward read without opt-in)."""
    new = copy.deepcopy(config)
    changes: List[str] = []
    sc = new.get("solver_config") or {}
    if sc.get("decay_tol") == 0.0:
        if decay_tol is None:
            return None
        sc["decay_tol"] = float(f"{decay_tol:.12g}")
        changes.append(f"decay_tol 0.0 -> {sc['decay_tol']!r}")
    ck = new.get("call_kwargs")
    if reads_backward(config) and isinstance(ck, dict) and BACKWARD_READ[0] not in ck:
        if not include_backward:
            return None
        ck[BACKWARD_READ[0]] = BACKWARD_READ[1]
        changes.append("backward_read added (result computed with the pre-fix backward read)")
    if not changes:
        return None
    new["_migration_changes"] = changes   # popped by migrate(); never part of a key
    return new


def migrate(save_dir: str, decay_tol: Optional[float], include_backward: bool = False,
            dry_run: bool = False) -> List[Dict[str, Any]]:
    """Migrate every entry of save_dir; returns one report row per entry considered."""
    rows = []
    for name in sorted(os.listdir(save_dir)):
        folder = os.path.join(save_dir, name)
        cfg_path = os.path.join(folder, "config.json")
        if not os.path.isfile(cfg_path):
            continue
        with open(cfg_path) as f:
            config = json.load(f)
        row = {"entry": name, "method": config.get("method"),
               "backward": reads_backward(config)}
        new = migrated_config(config, decay_tol, include_backward)
        if new is None:
            needs = ((config.get("solver_config") or {}).get("decay_tol") == 0.0
                     or (row["backward"] and BACKWARD_READ[0] not in (config.get("call_kwargs") or {})))
            row["status"] = "skipped (backward read, not opted in)" if needs else "current"
            rows.append(row)
            continue
        changes = new.pop("_migration_changes")
        row["changes"] = changes
        target = _folder(save_dir, new)
        row["new_entry"] = os.path.basename(target)
        if _lookup_local(save_dir, new) is not None:
            row["status"] = "already migrated"
        elif dry_run:
            row["status"] = "would migrate"
        else:
            out = save_run(save_dir, new, load_result(folder))
            with open(os.path.join(out, "migrated_from.json"), "w") as f:
                json.dump({"from_entry": name, "changes": changes}, f, indent=2)
            row["status"] = "migrated"
        rows.append(row)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description="Migrate pre-fix BEEF cache entries to current keys.")
    ap.add_argument("save_dir")
    ap.add_argument("--decay-tol", type=float,
                    help="tolerance the entries stored as decay_tol=0.0 were really run at")
    ap.add_argument("--include-backward", action="store_true",
                    help="also migrate backward-read entries (computed with the pre-fix read)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)
    rows = migrate(args.save_dir, args.decay_tol, args.include_backward, args.dry_run)
    counts: Dict[str, int] = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
        if r["status"] != "current":
            print(f"{r['status']:40s} {r['entry']} -> {r.get('new_entry', '')}  {r.get('changes', '')}")
    print(counts)


if __name__ == "__main__":
    main()
