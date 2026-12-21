"""HybridSolver._align_interface_gauges: a multi-cell EME section between two FDTD
sections must give the same device T whatever sign each engine gives each port mode.

Every engine fixes a mode's arbitrary sign its own way. The cascade contracts mode i
of one section with mode i of the next, so a sign that differs between the FDTD port
read and the EME port mode turns a non-diagonal body T_ij into s_i s_j T_ij (the
tapered 2x2's 0.377/0.584 after the meep 1.36 update). The alignment overlaps both
port bases and re-signs the EME section; a diagonal section is left untouched.
"""
from __future__ import annotations

import numpy as np
import pytest

from beef.solvers.hybrid import HybridSolver

N, NY, NZ, M = 4, 12, 8, 3


class _Mesh:
    x = np.linspace(-1.0, 1.0, NY + 1)
    y = np.linspace(-0.5, 0.5, NZ + 1)


class _FDTD:
    def section_mode_fields(self, *a, **k):  # marker: FDTD-type port reads
        raise AssertionError("fields come from the patched _interface_fields")

    def solve_section(self, *a, **k):
        raise AssertionError("not called")


class _EME:
    def section_modes(self, *a, **k):  # marker: EME-type section
        raise AssertionError("fields come from the patched _interface_fields")

    def solve_section(self, *a, **k):
        raise AssertionError("not called")

    def _build_mesh(self):
        return _Mesh()


def _basis(rng):
    """N orthonormal (Ey, Ez) transverse profiles."""
    q, _ = np.linalg.qr(rng.normal(size=(2 * NY * NZ, N)))
    ey = q[: NY * NZ].T.reshape(N, NY, NZ)
    ez = q[NY * NZ:].T.reshape(N, NY, NZ)
    return ey, ez


def _fields(ey, ez, signs):
    s = np.asarray(signs, dtype=float)[:, None, None]
    z = np.zeros_like(ey)
    return {"Ex": z, "Ey": ey * s, "Ez": ez * s, "Hx": z, "Hy": z, "Hz": z}


def _hybrid(monkeypatch, fields_by_key):
    h = HybridSolver([_FDTD(), _EME(), _FDTD()], [-3.0, -1.0, 1.0, 3.0], [N, N],
                     material_consistency_action="ignore")
    calls = []

    def fake_fields(self, solver, geometry, wl, x0, x1, n, mesh, kw):
        x = round((x0 + x1) / 2, 6)
        calls.append((type(solver).__name__, x))
        return fields_by_key[(type(solver).__name__, x)], None

    monkeypatch.setattr(HybridSolver, "_interface_fields", fake_fields)
    return h, calls


def _engine_mats(rng, sL, eL, eR, sR, diagonal_body=False):
    """Physical section matrices expressed in each engine's own signed port basis."""
    t_in = rng.normal(size=(M, N, 1)) + 1j * rng.normal(size=(M, N, 1))
    if diagonal_body:
        t_body = np.einsum("mi,ij->mij", np.exp(1j * rng.normal(size=(M, N))), np.eye(N))
    else:
        t_body = rng.normal(size=(M, N, N)) + 1j * rng.normal(size=(M, N, N))
    t_out = rng.normal(size=(M, 1, N)) + 1j * rng.normal(size=(M, 1, N))
    phys = t_out @ t_body @ t_in
    mats = [np.diag(sL) @ t_in, np.diag(eR) @ t_body @ np.diag(eL), t_out @ np.diag(sR)]
    return phys, mats


@pytest.mark.parametrize("seed", [0, 1, 2, 3])
def test_two_cell_body_device_T_is_sign_invariant(monkeypatch, seed):
    rng = np.random.default_rng(seed)
    ey, ez = _basis(rng)
    sL, eL, eR, sR = (rng.choice([-1.0, 1.0], size=N) for _ in range(4))
    fields = {("_FDTD", -1.0): _fields(ey, ez, sL), ("_EME", -1.0): _fields(ey, ez, eL),
              ("_EME", 1.0): _fields(ey, ez, eR), ("_FDTD", 1.0): _fields(ey, ez, sR)}
    h, _ = _hybrid(monkeypatch, fields)
    phys, mats = _engine_mats(rng, sL, eL, eR, sR)
    naive = mats[2] @ mats[1] @ mats[0]
    aligned = h._align_interface_gauges(None, np.ones(M) * 1.55, mats, [{}, {}, {}],
                                        [1, N, N], [N, N, 1])
    full = aligned[2] @ aligned[1] @ aligned[0]
    np.testing.assert_allclose(full, phys, atol=1e-10)
    if np.any(sL * eL != 1) or np.any(sR * eR != 1):
        assert not np.allclose(naive, phys)  # the bug the alignment fixes
    assert set(h.last_interface_gauges) == {(1, "in"), (1, "out")}


def test_diagonal_body_is_untouched_and_solves_nothing(monkeypatch):
    rng = np.random.default_rng(5)
    s = rng.choice([-1.0, 1.0], size=N)
    h, calls = _hybrid(monkeypatch, {})
    _, mats = _engine_mats(rng, s, s, s, s, diagonal_body=True)
    aligned = h._align_interface_gauges(None, np.ones(M), mats, [{}, {}, {}],
                                        [1, N, N], [N, N, 1])
    assert calls == []
    for a, b in zip(aligned, mats):
        assert a is b or np.array_equal(a, b)


def test_poorly_matched_mode_is_left_alone(monkeypatch):
    rng = np.random.default_rng(9)
    ey, ez = _basis(rng)
    ey2, ez2 = ey.copy(), ez.copy()
    ey2[2], ez2[2] = _basis(np.random.default_rng(99))[0][0], _basis(np.random.default_rng(99))[1][0]
    flips = np.array([1.0, 1.0, -1.0, 1.0])
    fields = {("_FDTD", -1.0): _fields(ey2, ez2, flips), ("_EME", -1.0): _fields(ey, ez, np.ones(N)),
              ("_EME", 1.0): _fields(ey, ez, np.ones(N)), ("_FDTD", 1.0): _fields(ey, ez, np.ones(N))}
    h, _ = _hybrid(monkeypatch, fields)
    _, mats = _engine_mats(rng, np.ones(N), np.ones(N), np.ones(N), np.ones(N))
    h._align_interface_gauges(None, np.ones(M), mats, [{}, {}, {}], [1, N, N], [N, N, 1])
    d = h.last_interface_gauges[(1, "in")]
    assert np.allclose(d[:, 2], 1.0)          # unmatched: not re-signed
    assert np.allclose(d[:, [0, 1, 3]], 1.0)  # matched, same sign


def test_length_sweep_shape(monkeypatch):
    rng = np.random.default_rng(3)
    ey, ez = _basis(rng)
    sL, eL = rng.choice([-1.0, 1.0], size=N), rng.choice([-1.0, 1.0], size=N)
    fields = {("_FDTD", -1.0): _fields(ey, ez, sL), ("_EME", -1.0): _fields(ey, ez, eL),
              ("_EME", 1.0): _fields(ey, ez, eL), ("_FDTD", 1.0): _fields(ey, ez, sL)}
    h, _ = _hybrid(monkeypatch, fields)
    phys, mats = _engine_mats(rng, sL, eL, eL, sL)
    swept = [np.stack([m, m]) for m in mats]  # [n_L, M, out, in]
    aligned = h._align_interface_gauges(None, np.ones(M), swept, [{}, {}, {}],
                                        [1, N, N], [N, N, 1])
    full = np.einsum("Lmij,Lmjk->Lmik", aligned[2], np.einsum("Lmij,Lmjk->Lmik", aligned[1], aligned[0]))
    np.testing.assert_allclose(full[0], phys, atol=1e-10)
    np.testing.assert_allclose(full[1], phys, atol=1e-10)
