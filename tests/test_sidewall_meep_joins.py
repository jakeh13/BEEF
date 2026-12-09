"""MEEP slanted walls on touching same-layer polygons: no trench at the shared edge (#24)."""
import numpy as np
import pytest

mp = pytest.importorskip("meep")

from beef import FDTDSolver, MMI  # noqa: E402
from beef.materials.stack import MaterialStack  # noqa: E402

mp.verbosity(0)
SI = mp.Medium(epsilon=12)


def _solver(ref):
    return FDTDSolver(res=20, three_d=True, dispersive=False,
                      material_stack=MaterialStack(wg_height=0.22, sz=2.0, sidewall_angle=65,
                                                   reference_plane=ref))


def _inside(prisms, x, y, z):
    return any(mp.is_point_in_object(mp.Vector3(x, y, z), p) for p in prisms)


@pytest.mark.parametrize("ref", ["bottom", "top"])
def test_split_rectangles_have_no_seam_trench(ref):
    halves = [mp.Prism(vertices=[mp.Vector3(x, y, -0.11) for x, y in [(a, -0.25), (b, -0.25), (b, 0.25), (a, 0.25)]],
                       height=0.22, material=SI) for a, b in [(-1.0, 0.0), (0.0, 1.0)]]
    whole = [mp.Prism(vertices=[mp.Vector3(x, y, -0.11) for x, y in [(-1, -0.25), (1, -0.25), (1, 0.25), (-1, 0.25)]],
                      height=0.22, material=SI)]
    s = _solver(ref)
    split, joined = s._place_prisms(halves), s._place_prisms(whole)
    assert len(split) == 1                                       # joined into one outline
    for z in (-0.1, 0.0, 0.1):
        for x in (-0.003, 0.0, 0.003):
            assert _inside(split, x, 0.0, z) == _inside(joined, x, 0.0, z) == True  # noqa: E712
        for y in (0.2, 0.23):                                    # same wall position as the single prism
            assert _inside(split, 0.5, y, z) == _inside(joined, 0.5, y, z)


def test_mmi_pieces_join_and_vertical_unchanged():
    m = MMI(2, 2, 10.0, 3.0, taper_length=2.0, taper_width=1.0, waveguide_height=0.22)
    pieces = m.to_meep_prisms(SI, stub_length=0.5, wg_height=0.22)
    angled = _solver("bottom")._place_prisms(pieces)
    assert len(angled) < len(pieces)
    xb = -m.mm_length / 2
    for z in (-0.1, 0.0, 0.1):
        assert _inside(angled, xb, m.input_ys[0], z)            # taper|body seam is silicon
    vertical = FDTDSolver(res=20, three_d=True, dispersive=False,
                          material_stack=MaterialStack(wg_height=0.22, sz=2.0))._place_prisms(pieces)
    assert len(vertical) == len(pieces)                          # vertical scenes keep their pieces


def test_vertical_cache_key_unchanged_and_angled_key_marks_joins():
    assert MaterialStack(wg_height=0.22, sz=2.0).cache_key() == {"wg_height": 0.22, "sz": 2.0}
    assert MaterialStack(wg_height=0.22, sz=2.0, sidewall_angle=65).cache_key()["slanted_joins"] == "union-v1"
