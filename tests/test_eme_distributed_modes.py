"""EMESolver._modes_batch: serial fallback, MPI distribution order/gather, and
error propagation -- with fake meep/mpi4py modules (no MPI needed)."""
from __future__ import annotations

import sys
import types

import pytest

from beef.solvers.eme import EMESolver


def _solver(**kw):
    s = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], mode_solver="meep", **kw)
    s.calls = []

    def fake_compute(cs, nm):
        s.calls.append(cs)
        if cs == "boom":
            raise ValueError("no modes")
        return [f"{cs}:{k}" for k in range(nm)]
    s.compute_modes = fake_compute
    return s


class _FakeMeep(types.ModuleType):
    def __init__(self, n):
        super().__init__("meep")
        self.n, self.log = n, []

    def count_processors(self):
        return self.n

    def divide_parallel_processes(self, g):
        self.log.append(("divide", g))

    def end_divide_parallel(self):
        self.log.append(("end",))


class _FakeComm:
    """Rank `rank` of `size`; allgather returns this rank's part plus what the other
    ranks would have produced (each rank solving every size-th task)."""

    def __init__(self, rank, size, others):
        self.rank, self.size, self.others = rank, size, others

    def Get_size(self):
        return self.size

    def Get_rank(self):
        return self.rank

    def allgather(self, obj):
        return [obj if r == self.rank else self.others(r) for r in range(self.size)]


def _install(monkeypatch, n, rank, others):
    mp = _FakeMeep(n)
    monkeypatch.setitem(sys.modules, "meep", mp)
    mpi = types.ModuleType("mpi4py")
    mpi.MPI = types.SimpleNamespace(COMM_WORLD=_FakeComm(rank, n, others))
    monkeypatch.setitem(sys.modules, "mpi4py", mpi)
    return mp


def test_serial_without_mpi(monkeypatch):
    monkeypatch.delitem(sys.modules, "meep", raising=False)
    s = _solver()
    out = s._modes_batch([("a", 1), ("b", 2)])
    assert out == [["a:0"], ["b:0", "b:1"]] and s.calls == ["a", "b"]


def test_distributed_matches_serial_and_restores_groups(monkeypatch):
    tasks = [(f"t{i}", 2) for i in range(5)]
    serial = [[f"t{i}:0", f"t{i}:1"] for i in range(5)]

    def others(r):   # rank r of 2 solves tasks r, r+2, ...
        return ({i: serial[i] for i in range(r, 5, 2)}, None)
    mp = _install(monkeypatch, 2, 0, others)
    s = _solver()
    assert s._modes_batch(tasks) == serial
    assert s.calls == ["t0", "t2", "t4"]          # this rank's share only
    assert mp.log == [("divide", 2), ("end",)]   # groups always restored


def test_error_on_another_rank_raises_everywhere(monkeypatch):
    mp = _install(monkeypatch, 2, 0, lambda r: ({}, "rank 1: ValueError: no modes"))
    s = _solver()
    with pytest.raises(RuntimeError, match="rank 1"):
        s._modes_batch([("a", 1), ("b", 1)])
    assert mp.log[-1] == ("end",)


def test_opt_out_is_serial(monkeypatch):
    _install(monkeypatch, 4, 0, lambda r: ({}, None))
    s = _solver(distribute_mode_solves=False)
    assert s._modes_batch([("a", 1), ("b", 1)]) == [["a:0"], ["b:0"]]


def test_flag_not_in_cache_key():
    from beef.cache.config import _solver_config
    a = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0])
    b = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], distribute_mode_solves=False)
    for method in ("solve_section", "solve_section_length_sweep", "solve", "solve_length_sweep"):
        assert _solver_config(a, method) == _solver_config(b, method)
    # Default value omitted everywhere, so existing keys are unchanged.
    assert "distribute_mode_solves" not in _solver_config(a, "some_unlisted_method")
