"""save_run() writes atomically (result first, config last) and lookup() treats a truncated
config.json as a miss: the per-rank redundant solves under srun look the cache up on their own
schedule, and used to read half-written entries (EOFError / JSONDecodeError)."""
import json
import os

import numpy as np

from beef.cache.store import _folder, load_result, lookup, save_run

CFG = {"cache_schema_version": 1, "solver_type": "X", "method": "m", "k": [1, 2, 3]}


def test_save_run_writes_both_files_and_no_temp_files(tmp_path):
    folder = save_run(str(tmp_path), CFG, np.arange(4.0))
    assert lookup(str(tmp_path), CFG) == folder
    np.testing.assert_array_equal(load_result(folder), np.arange(4.0))
    assert sorted(f for f in os.listdir(folder) if not f.endswith(".png")) == ["config.json", "result.pkl"]


def test_truncated_config_is_a_miss_not_an_exception(tmp_path):
    folder = _folder(str(tmp_path), CFG)
    os.makedirs(folder)
    with open(os.path.join(folder, "config.json"), "w") as f:
        f.write(json.dumps(CFG)[:7])                    # what a half-finished write leaves
    assert lookup(str(tmp_path), CFG) is None
    save_run(str(tmp_path), CFG, np.ones(2))            # and the next save heals it
    assert lookup(str(tmp_path), CFG) == folder
