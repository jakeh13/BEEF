"""EMESolver(mode_solver="lumerical"): meow's EME with Lumerical MODE's FDE modes.

No Lumerical needed: lumerical_env and meow.compute_modes_lumerical are replaced by fakes, so
these check the plumbing (session reuse and release, options, dispatch), not the physics. The
physics check (Lumerical modes vs the tidy3d / meep backends, EME on a real device) is a
licensed run: scripts/eme_lumerical_modes_check.py.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

import meow
from beef import EMESolver, SOI_160
from beef.solvers import _meow_lumerical, lumerical_solver


class _FakeMODE:
    opened = 0

    def __init__(self, hide=True):
        type(self).opened += 1
        self.hide, self.closed = hide, False

    def close(self):
        self.closed = True


@pytest.fixture
def fake(monkeypatch):
    _FakeMODE.opened = 0
    calls = []
    monkeypatch.setattr(lumerical_solver, "lumerical_env",
                        lambda license=None, lumerical_dir=None: type("L", (), {"MODE": _FakeMODE}))

    def compute(cs, cell, num_modes, sim):
        calls.append((cs.name, num_modes, sim))
        return [f"mode{k}" for k in range(num_modes)]

    monkeypatch.setattr(_meow_lumerical, "compute_modes_lumerical", compute)
    return calls


def _cs(name):
    """A cross-section stand-in carrying its meow cell (as beef's _cross_section sets it)."""
    return SimpleNamespace(name=name, _cell=SimpleNamespace(mesh=object()))


def _solver(**kw):
    return EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], material_stack=SOI_160,
                     mode_solver="lumerical", guard_duplicate_modes=False, **kw)


def test_dispatches_to_meow_lumerical_with_one_reused_session(fake):
    s = _solver(lumerical_options={"hide": False})
    assert s.compute_modes(_cs("cs0"), 2) == ["mode0", "mode1"]
    s.compute_modes(_cs("cs1"), 3)
    assert _FakeMODE.opened == 1                      # one MODE session (one seat) per solver
    sims = {id(c[2]) for c in fake}
    assert len(sims) == 1 and fake[0][2].hide is False
    assert [c[:2] for c in fake] == [("cs0", 2), ("cs1", 3)]


def test_close_releases_the_session_and_reopens_on_demand(fake):
    s = _solver()
    s.compute_modes(_cs("cs"), 1)
    sess = s._lumerical_session
    s.close()
    assert sess.closed and s._lumerical_session is None
    s.close()                                         # idempotent
    s.compute_modes(_cs("cs"), 1)
    assert _FakeMODE.opened == 2


def test_no_session_for_other_mode_solvers(fake, monkeypatch):
    s = EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], mode_solver="tidy3d",
                  guard_duplicate_modes=False)
    monkeypatch.setattr(meow, "compute_modes_tidy3d", lambda cs, num_modes: ["t"] * num_modes)
    assert s.compute_modes("cs", 2) == ["t", "t"]
    assert _FakeMODE.opened == 0 and not fake


def test_needs_the_cell(fake):
    with pytest.raises(ValueError, match="meow cell"):
        _solver().compute_modes(SimpleNamespace(name="bare"), 1)


def test_rejects_unknown_mode_solver_and_options():
    with pytest.raises(ValueError, match="mode_solver"):
        EMESolver(num_modes=[2], num_cells=[1], lengths=[1.0], mode_solver="mpb")
    with pytest.raises(ValueError, match="lumerical_options"):
        _solver(lumerical_options={"threads": 4})
