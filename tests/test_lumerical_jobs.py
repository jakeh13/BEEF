"""BEEF #35: concurrent independent Lumerical runs (lumerical_jobs.run_concurrent) and project /
monitor-data retention (keep_fsp_subdirs, export_data), against the fake lumapi of
test_lumerical_solver (no license needed)."""
import json
import os
import threading
import time

import numpy as np
import pytest

from beef.solvers import lumerical_solver as L
from beef.solvers.lumerical_jobs import is_license_error, run_concurrent
from beef.solvers.lumerical_solver import LumericalFDTDSolver
from tests.test_lumerical_solver import FakeFDTD, _strip, fake  # noqa: F401  (fixture)


# ---------------------------------------------------------------- run_concurrent itself
def test_run_concurrent_order_and_bound():
    lock, state = threading.Lock(), {"now": 0, "peak": 0}

    def call(i):
        def f():
            with lock:
                state["now"] += 1
                state["peak"] = max(state["peak"], state["now"])
            time.sleep(0.02 * (5 - i % 5))           # finish out of order
            with lock:
                state["now"] -= 1
            return i * i
        return f

    assert run_concurrent([call(i) for i in range(10)], max_concurrent=3) == [i * i for i in range(10)]
    assert state["peak"] == 3
    state["peak"] = 0
    assert run_concurrent([call(i) for i in range(4)], max_concurrent=1) == [0, 1, 4, 9]
    assert state["peak"] == 1


def test_run_concurrent_errors_and_validation():
    done = []

    def ok(i):
        return lambda: (time.sleep(0.01), done.append(i), i)[2]

    def bad():
        raise ValueError("geometry")

    with pytest.raises(ValueError, match="geometry"):
        run_concurrent([ok(0), bad, ok(2), ok(3)], max_concurrent=2)
    assert sorted(done) == [0, 2, 3]                 # the others still ran (and cached)
    out = run_concurrent([ok(0), bad], return_exceptions=True)
    assert out[0] == 0 and isinstance(out[1], ValueError)
    with pytest.raises(ValueError):
        run_concurrent([ok(0)], max_concurrent=0)
    with pytest.raises(ValueError):
        run_concurrent([ok(0)], retries=-1)
    assert run_concurrent([]) == []


def test_run_concurrent_retries_license_errors_only():
    tries = {"lic": 0, "other": 0}

    def lic():
        tries["lic"] += 1
        if tries["lic"] < 3:
            raise RuntimeError("Lumerical engine failed (1): License checkout failed for lum_fdtd_solve")
        return "ok"

    def other():
        tries["other"] += 1
        raise RuntimeError("Lumerical engine failed (1): out of memory")

    assert run_concurrent([lic], retries=2, retry_delay=0) == ["ok"] and tries["lic"] == 3
    tries["lic"] = 0
    with pytest.raises(RuntimeError, match="License"):
        run_concurrent([lic], retries=1, retry_delay=0)
    with pytest.raises(RuntimeError, match="memory"):
        run_concurrent([other], retries=3, retry_delay=0)
    assert tries["other"] == 1
    assert is_license_error(RuntimeError("appOpen error: Failed to start messaging, check licenses"))


# ---------------------------------------------------------------- with the solver (fake lumapi)
@pytest.fixture
def shared_resources(fake, monkeypatch):
    """Resource-manager settings persist per user: one store shared by every session, with a
    pause in save() so concurrent sessions overlap."""
    store = {("FDTD", 1, "device type"): "GPU"}
    monkeypatch.setattr(FakeFDTD, "setresource", lambda self, *a: store.__setitem__(a[:-1], a[-1]))
    monkeypatch.setattr(FakeFDTD, "getresource", lambda self, *a: store.get(a, "GPU"))
    orig = FakeFDTD.save
    monkeypatch.setattr(FakeFDTD, "save", lambda self, p: (time.sleep(0.02), orig(self, p)))
    return store


def test_concurrent_sections_match_serial_and_restore_user_settings(shared_resources, fake, tmp_path):
    from functools import partial
    s = LumericalFDTDSolver(res=25, run_mode="engine", threads=2)
    lens = [(-1.0, 1.0), (-0.5, 0.5), (-1.5, 1.5), (-0.75, 0.75)]
    serial = [s.solve_section(_strip(), [1.5, 1.55], a, b, 1, 2, 0.5, 0.5) for a, b in lens]
    n_serial = len(fake.instances)
    calls = [partial(s.solve_section, _strip(), [1.5, 1.55], a, b, 1, 2, 0.5, 0.5,
                     save_dir=str(tmp_path / "c")) for a, b in lens]
    conc = run_concurrent(calls, max_concurrent=4)
    for a, b in zip(serial, conc):
        np.testing.assert_array_equal(a, b)
    sessions = fake.instances[n_serial:]
    assert len(sessions) == 4 and all(f.closed for f in sessions)
    assert shared_resources[("FDTD", 1, "device type")] == "GPU"     # the user's default is back
    # the cache written concurrently serves every call
    hits = run_concurrent([partial(c.func, *c.args, **{**c.keywords, "cache_only": True}) for c in calls])
    for a, b in zip(serial, hits):
        np.testing.assert_array_equal(a, b)
    assert len(fake.instances) == n_serial + 4


def test_keep_fsp_concurrent_calls_get_own_folders(shared_resources, fake, tmp_path):
    s = LumericalFDTDSolver(res=25, run_mode="engine", keep_fsp=str(tmp_path / "k"))
    run_concurrent([lambda: s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)] * 3, max_concurrent=3)
    saved = sorted(f.saved for f in fake.instances)
    assert len(set(saved)) == 3 and all(os.path.basename(p) == "section_exc1.fsp" for p in saved)
    # one call alone keeps the flat folder (single-job default unchanged)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
    assert fake.instances[-1].saved == str(tmp_path / "k" / "section_exc1.fsp")


def test_keep_fsp_subdirs(fake, tmp_path):
    s = LumericalFDTDSolver(res=25, keep_fsp=str(tmp_path), keep_fsp_subdirs=True)
    for _ in range(2):
        s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
    dirs = [os.path.dirname(f.saved) for f in fake.instances]
    assert dirs[0] != dirs[1] and all(os.path.dirname(d) == str(tmp_path) for d in dirs)
    assert all(os.path.basename(d).startswith("run-") for d in dirs)


def _exporting_fake(monkeypatch):
    orig = FakeFDTD.getresult

    def getresult(self, name=None, what=None):
        if name is None:                                  # Lumerical: objects with results
            return "\n".join(["source", "norm", "norm_dft", "mea0", "mea0_dft",
                              *[k for k in self.objects if k.startswith("beef_export")]])
        if name.endswith("_dft") or name == "beef_export_fields":
            x = np.linspace(0, 1, 3)
            return {"x": x, "y": x, "z": np.zeros(1), "lambda": np.array([[1.55e-6]]),
                    what: np.ones((3, 3, 1, 1, 3), complex), "Lumerical_dataset": {"geometry": "rectilinear"}}
        if name == "beef_export_index":
            return {"x": np.zeros(2), "index_x": np.full((2, 1, 1, 1), 3.48)}
        return orig(self, name, what)
    monkeypatch.setattr(FakeFDTD, "getresult", getresult)
    monkeypatch.setattr(FakeFDTD, "getnamednumber", lambda self, n: int(n in self.objects), raising=False)


@pytest.mark.parametrize("fmt", ["npz", "mat"])
def test_export_data(fake, monkeypatch, tmp_path, fmt):
    _exporting_fake(monkeypatch)
    s = LumericalFDTDSolver(res=25, keep_fsp=str(tmp_path), export_data=("ports", "fields", "index"),
                            export_format=fmt)
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
    f = fake.instances[0]
    assert f.objects["beef_export_fields"][0] == "addprofile"
    assert f.objects["beef_export_index"][0] == "addindex"
    assert f.objects["beef_export_index"][1]["monitor_type"] == "2D Z-normal"
    path = tmp_path / f"section_exc1.{fmt}"
    if fmt == "npz":
        data = dict(np.load(path))
    else:
        from scipy.io import loadmat
        data = {k: v for k, v in loadmat(path).items() if not k.startswith("__")}
    assert {"norm_dft__E", "norm_dft__H", "mea0_dft__E", "beef_export_fields__E",
            "beef_export_index__index_x"} <= set(data)
    assert "norm__E" not in data and not any("Lumerical_dataset" in k for k in data)
    np.testing.assert_allclose(np.ravel(data["beef_export_index__index_x"]), 3.48)


def test_export_options_validated_and_outside_cache_key(fake, monkeypatch, tmp_path):
    with pytest.raises(ValueError, match="keep_fsp"):
        LumericalFDTDSolver(export_data=("fields",))
    with pytest.raises(ValueError, match="export_data"):
        LumericalFDTDSolver(keep_fsp=str(tmp_path), export_data=("power",))
    with pytest.raises(ValueError, match="export_format"):
        LumericalFDTDSolver(keep_fsp=str(tmp_path), export_data="fields", export_format="h5")
    assert LumericalFDTDSolver(keep_fsp=str(tmp_path), export_data="fields").export_data == ("fields",)
    _exporting_fake(monkeypatch)
    cache = str(tmp_path / "c")
    a = LumericalFDTDSolver(res=25, keep_fsp=str(tmp_path / "k"), keep_fsp_subdirs=True,
                            export_data=("ports", "fields", "index"))
    a.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5, save_dir=cache)
    text = "".join(p.read_text() for p in (tmp_path / "c").rglob("*.json"))
    assert "export" not in text and "keep_fsp" not in text
    b = LumericalFDTDSolver(res=25)                       # defaults: same key, served from cache
    b.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5, save_dir=cache, cache_only=True)
    assert len(fake.instances) == 1


def test_defaults_unchanged(fake):
    s = LumericalFDTDSolver()
    assert (s.keep_fsp, s.keep_fsp_subdirs, s.export_data, s.export_format) == (None, False, (), "npz")
    s.solve_section(_strip(), [1.55], -1.0, 1.0, 1, 1, 0.5, 0.5)
    f = fake.instances[0]
    assert not any(k.startswith("beef_export") for k in f.objects)
    assert os.path.basename(os.path.dirname(f.saved)).startswith("beef_lum_")    # temp dir
    assert not os.path.exists(os.path.dirname(f.saved))                             # cleaned up


def test_native_ports_cache_config_has_no_license(fake, tmp_path):
    from beef.cache.config import _solver_config
    s = LumericalFDTDSolver(res=20, license="1055@private.host", keep_fsp=str(tmp_path), threads=4,
                            output_monitor_centers=[0.0])
    text = json.dumps(_solver_config(s, "solve_native_ports"))
    assert "private.host" not in text and "keep_fsp" not in text and "threads" not in text
    assert "res" in text
