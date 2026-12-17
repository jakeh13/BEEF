"""Print the per-entry cost recorded in a cache directory's timing.json files.

    python scripts/collect_timings.py SAVE_DIR [SAVE_DIR ...] [--json OUT.json]

One row per cache entry: stage, wall time, Meep time steps and grid cells (FDTD
entries), ranks, host and the process-lifetime peak RSS of the master rank
(see beef/timing.py for that measurement's scope). Entries written before
timing was recorded have no timing.json and are listed as such.
"""
from __future__ import annotations

import argparse
import glob
import json
import os


def collect(save_dirs):
    rows = []
    for save_dir in save_dirs:
        for cfg in sorted(glob.glob(os.path.join(save_dir, "*", "config.json"))):
            folder = os.path.dirname(cfg)
            path = os.path.join(folder, "timing.json")
            row = {"save_dir": save_dir, "entry": os.path.basename(folder)}
            if os.path.isfile(path):
                with open(path) as f:
                    row.update(json.load(f))
            rows.append(row)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("save_dirs", nargs="+")
    ap.add_argument("--json", dest="json_out")
    args = ap.parse_args(argv)
    rows = collect(args.save_dirs)
    print(f"{'stage':34s} {'wall_s':>10s} {'steps':>9s} {'cells':>12s} {'ranks':>5s} "
          f"{'rss_MB':>8s}  entry")
    total = 0.0
    for r in rows:
        runs = r.get("meep_runs", [])
        steps = sum(x["timesteps"] for x in runs) if runs else ""
        cells = max((x["grid_cells"] for x in runs), default="")
        wall = r.get("wall_s")
        total += wall or 0.0
        print(f"{r.get('stage', '(no timing.json)'):34s} "
              f"{'' if wall is None else f'{wall:10.1f}':>10s} {steps!s:>9s} {cells!s:>12s} "
              f"{r.get('ranks', '')!s:>5s} {r.get('peak_rss_mb', 0):8.0f}  {r['entry']}")
    print(f"sum of entry wall times: {total:.1f} s (nested stages are not double-counted: "
          f"each entry holds only the stage that wrote it)")
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump(rows, f, indent=2)


if __name__ == "__main__":
    main()
