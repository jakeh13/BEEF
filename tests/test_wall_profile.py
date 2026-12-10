"""Slanted and blazed wall profiles (BEEF #28): WallProfile, MaterialStack(wall_profile=).

A lean shears the cross-section along a device-frame direction. The drawn polygon stays the
true outline at the reference plane (a "top" mask is the top face); every solver must draw the
same outline at the bottom, middle and top, symmetric-etch stacks must keep their cache keys
bit for bit, and combinations a solver cannot represent must raise.
"""
import math

import numpy as np
import pytest

from beef import WallProfile
from beef.geometry import sidewall as sw
from beef.materials.stack import SOI_220, MaterialStack, RibStack

RECT = [(-1.0, -0.25), (1.0, -0.25), (1.0, 0.25), (-1.0, 0.25)]
H = 0.22
Z0, Z1 = -H / 2, H / 2
ZS = (Z0, 0.0, Z1)                       # bottom, middle, top


def lean_stack(profile, **kw):
    return MaterialStack(wg_height=H, sz=2.0, wall_profile=profile, **kw)


def walls(profile, z):
    """(y_lo, y_hi) of RECT's outline at height z under `profile` (the closed form)."""
    off = profile.offset_at(z, Z0, Z1)
    dy = profile.shift_at(z, Z0, Z1)[1]
    return -(0.25 + off) + dy, 0.25 + off + dy


def bounds(polys):
    pts = np.concatenate([np.asarray(p, float) for p in polys])
    return pts.min(0), pts.max(0)


SLANT_Y = WallProfile.slanted(15.0, 90.0)              # top moves toward +y, mask at the top
BLAZE_Y = WallProfile.blazed(70.0, 90.0)               # +y wall vertical, -y wall at 70 deg
T15 = math.tan(math.radians(15))
C70 = 1 / math.tan(math.radians(70))


# ---------------------------------------------------------------------------------------
# data model
# ---------------------------------------------------------------------------------------
class TestWallProfile:
    def test_slanted(self):
        w = SLANT_Y
        assert w.kind == "slanted" and w.reference_plane == "top" and w.sidewall_angle == 90.0
        assert w.front_angle == pytest.approx(105.0) and w.back_angle == pytest.approx(75.0)
        assert w.shear == (0.0, pytest.approx(T15))           # exact 0 x component at 90 deg

    def test_blazed(self):
        w = BLAZE_Y
        assert w.kind == "blazed"
        assert w.front_angle == pytest.approx(90.0, abs=1e-9) and w.back_angle == pytest.approx(70.0)
        assert w.lean > 0                                      # leans toward +y

    def test_from_wall_angles_roundtrip(self):
        w = WallProfile.from_wall_angles(80.0, 60.0, 30.0, "middle")
        assert w.kind == "general" and w.lean_direction == 30.0 and w.reference_plane == "middle"
        assert (w.front_angle, w.back_angle) == (pytest.approx(80.0), pytest.approx(60.0))

    def test_equal_angles_is_symmetric(self):
        w = WallProfile.from_wall_angles(65.0, 65.0, 0.0, "bottom")
        assert w == WallProfile.symmetric(65.0) and w.kind == "symmetric" and w.cache_key() == {}

    def test_direction_reduced(self):
        assert WallProfile.slanted(5.0, -90.0).lean_direction == 270.0
        assert WallProfile.slanted(5.0, 270.0).shear == (0.0, pytest.approx(-math.tan(math.radians(5))))

    @pytest.mark.parametrize("lean,direction", [(90.0, 0.0), (-95.0, 0.0), (float("nan"), 0.0),
                                                (10.0, float("inf"))])
    def test_bad_lean(self, lean, direction):
        with pytest.raises(ValueError, match="lean"):
            WallProfile.slanted(lean, direction)

    def test_bad_wall_angle(self):
        with pytest.raises(ValueError, match="sidewall_angle"):
            WallProfile.blazed(0.0)

    def test_top_mask_preserved(self):
        """reference "top": the drawn polygon is the top face for every leaning profile."""
        for w in (SLANT_Y, BLAZE_Y, WallProfile.from_wall_angles(80, 60, 45)):
            (top,) = w.outline_at([RECT], Z1, Z0, Z1)
            assert np.allclose(np.sort(np.asarray(top), 0), np.sort(np.asarray(RECT), 0), atol=1e-9)

    @pytest.mark.parametrize("z", ZS)
    def test_slanted_outline(self, z):
        (p,) = SLANT_Y.outline_at([RECT], z, Z0, Z1)
        lo, hi = bounds([p])
        dz = z - Z1
        assert lo[1] == pytest.approx(-0.25 + dz * T15, abs=1e-9)
        assert hi[1] == pytest.approx(0.25 + dz * T15, abs=1e-9)
        assert hi[1] - lo[1] == pytest.approx(0.5, abs=1e-9)            # parallel walls
        assert (lo[0], hi[0]) == (pytest.approx(-1.0), pytest.approx(1.0))   # x walls untouched

    @pytest.mark.parametrize("z", ZS)
    def test_blazed_outline(self, z):
        (p,) = BLAZE_Y.outline_at([RECT], z, Z0, Z1)
        lo, hi = bounds([p])
        # 1e-6: the shared offset's precision (1 pm)
        assert hi[1] == pytest.approx(0.25, abs=1e-6)                 # front (+y) wall vertical
        assert lo[1] == pytest.approx(-0.25 - (Z1 - z) * C70, abs=1e-6)  # back wall at 70 deg

    def test_lean_along_x_keeps_cross_section(self):
        (p,) = WallProfile.slanted(20.0, 0.0).outline_at([RECT], Z0, Z0, Z1)
        lo, hi = bounds([p])
        sx = -H * math.tan(math.radians(20))
        assert (lo[0], hi[0]) == (pytest.approx(-1 + sx), pytest.approx(1 + sx))
        assert (lo[1], hi[1]) == (pytest.approx(-0.25), pytest.approx(0.25))

    def test_profile_slices_without_lean_are_wall_slices(self):
        w = WallProfile.symmetric(65.0, "top")
        got = sw.profile_slices(Z0, Z1, w, 0.02)
        assert [g[:3] for g in got] == sw.wall_slices(Z0, Z1, 65.0, "top", 0.02)
        assert all(g[3] == (0.0, 0.0) for g in got)

    def test_slices_follow_outline(self):
        for za, zb, pl in sw.slice_outlines([RECT], Z0, Z1, BLAZE_Y, 0.02):
            (want,) = BLAZE_Y.outline_at([RECT], 0.5 * (za + zb), Z0, Z1)
            assert np.allclose(bounds(pl), bounds([want]), atol=1e-9)


class TestExtrusionProtocol:
    def test_eight_tuple(self):
        e = sw.as_extrusion(((2, 0), Z0, Z1, 12.0, 90.0, "top", 10.0, 450.0))
        assert e.lean == 10.0 and e.lean_direction == 90.0 and not e.vertical
        assert e.profile == WallProfile.slanted(10.0, 90.0)

    def test_profile_five_tuple(self):
        e = sw.as_extrusion(((2, 0), Z0, Z1, 12.0, BLAZE_Y))
        assert e.profile == BLAZE_Y

    def test_six_tuple_has_no_lean(self):
        e = sw.as_extrusion(((2, 0), Z0, Z1, 12.0, 65.0, "top"))
        assert e.lean == 0.0 and e.profile == WallProfile.symmetric(65.0, "top")

    def test_bad_lean(self):
        with pytest.raises(ValueError, match="lean"):
            sw.as_extrusion(((2, 0), Z0, Z1, 12.0, 90.0, "top", 90.0))


# ---------------------------------------------------------------------------------------
# stacks and cache keys
# ---------------------------------------------------------------------------------------
class TestStackAndKeys:
    def test_default_profile(self):
        s = MaterialStack()
        assert s.wall_profile == WallProfile() and not s.has_leaning_walls()

    def test_symmetric_keys_bit_identical(self):
        """The symmetric etch's keys, exactly as before wall_profile existed."""
        old = {"wg_height": 0.22, "sz": 2.0, "sidewall_angle": 65.0, "reference_plane": "bottom",
               "slanted_joins": "union-v1"}
        assert MaterialStack(0.22, 2.0, sidewall_angle=65.0).cache_key() == old
        assert lean_stack(WallProfile.symmetric(65.0)).cache_key() == old
        assert SOI_220.cache_key() == {"wg_height": 0.22, "sz": 2.0}
        rib = RibStack(sidewall_angle=70.0)
        assert "wall_lean" not in rib.cache_key()
        assert rib.fdtdx_layers(1.55)["extrusions"][0][4:] == (70.0, "top")

    def test_lean_keyed(self):
        a = lean_stack(SLANT_Y).cache_key()
        assert a == {"wg_height": 0.22, "sz": 2.0, "sidewall_angle": 90.0, "reference_plane": "top",
                     "slanted_joins": "union-v1", "wall_lean": 15.0, "lean_direction": 90.0,
                     "wall_profile": "lean-shear-v1"}
        keys = {str(lean_stack(w).cache_key()) for w in
                (SLANT_Y, WallProfile.slanted(15.0, 0.0), WallProfile.slanted(10.0, 90.0),
                 WallProfile.slanted(15.0, 90.0, "bottom"), BLAZE_Y)}
        assert len(keys) == 5

    def test_solver_configs_keyed(self):
        from beef.cache.config import _solver_config
        from beef.solvers.fdtd import FDTDSolver
        from beef.solvers.eme import EMESolver
        eme = dict(num_modes=[2], num_cells=[1], lengths=[1.0])
        for cls, kw in ((FDTDSolver, {}), (EMESolver, eme)):
            sym = _solver_config(cls(material_stack=MaterialStack(0.22, 2.0, sidewall_angle=65.0), **kw), "solve")
            sym2 = _solver_config(cls(material_stack=lean_stack(WallProfile.symmetric(65.0)), **kw), "solve")
            lean = _solver_config(cls(material_stack=lean_stack(SLANT_Y), **kw), "solve")
            assert sym == sym2 and lean != sym and lean["material_stack"]["wall_lean"] == 15.0

    def test_lumerical_tidy3d_version_keys(self):
        from beef.solvers.lumerical_solver import LumericalFDTDSolver
        sym = LumericalFDTDSolver(material_stack=MaterialStack(0.22, 2.0, sidewall_angle=65.0))._version_key()
        lean = LumericalFDTDSolver(material_stack=lean_stack(SLANT_Y))._version_key()
        assert "wall_lean_geometry" not in sym
        assert lean == {**sym, "wall_lean_geometry": "shifted-slices-v1"}
        pytest.importorskip("tidy3d")
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        sym = Tidy3DFDTDSolver(material_stack=MaterialStack(0.22, 2.0, sidewall_angle=65.0))._version_key()
        lean = Tidy3DFDTDSolver(material_stack=lean_stack(SLANT_Y))._version_key()
        assert sym["sidewall_geometry"] == "union-before-extrusion-v1" and "wall_lean_geometry" not in sym
        assert lean == {**sym, "wall_lean_geometry": "sheared-mesh-v1"}

    def test_conflicting_angle(self):
        with pytest.raises(ValueError, match="disagrees"):
            MaterialStack(0.22, 2.0, sidewall_angle=65.0, wall_profile=SLANT_Y)
        with pytest.raises(TypeError):
            MaterialStack(0.22, 2.0, wall_profile=(90.0, "top", 10.0, 0.0))

    def test_rib_stack_lean(self):
        rib = RibStack(wall_profile=WallProfile.slanted(8.0, 90.0))
        (ridge,) = rib.fdtdx_layers(1.55)["extrusions"]
        assert ridge[4:] == (90.0, "top", 8.0, 90.0)
        assert rib.cache_key()["wall_lean"] == 8.0


# ---------------------------------------------------------------------------------------
# solvers: the drawn representation at the bottom, middle and top
# ---------------------------------------------------------------------------------------
class TestMeep:
    @pytest.mark.parametrize("profile", [SLANT_Y, BLAZE_Y], ids=["slanted", "blazed"])
    def test_eps_follows_profile(self, profile):
        """MEEP's eps (no averaging) at the bottom, middle and top: walls where the profile
        puts them, to within the slice staircase and one sample step."""
        mp = pytest.importorskip("meep")
        mp.verbosity(0)
        res = 100
        p = mp.Prism([mp.Vector3(x, y, Z0) for x, y in RECT], height=H, material=mp.Medium(epsilon=12))
        q = sw.meep_prisms([p], sidewall_angle=profile.sidewall_angle,
                           reference_plane=profile.reference_plane, lean=profile.lean,
                           lean_direction=profile.lean_direction, dz=1 / res)
        assert len(q) == round(H * res)                       # one vertical prism per slice
        sim = mp.Simulation(cell_size=mp.Vector3(0.1, 1.2, 0.4), resolution=res, geometry=q,
                            eps_averaging=False)
        sim.init_sim()
        ys = np.arange(-0.5, 0.5, 0.0025)
        for z in (Z0 + 0.006, 0.0, Z1 - 0.006):               # inside the bottom / top slices
            core = np.array([sim.get_epsilon_point(mp.Vector3(0, y, z)).real > 6 for y in ys])
            lo, hi = walls(profile, z)
            tol = 0.5 / res * abs(math.tan(math.radians(profile.lean))) + 2 / res
            assert ys[core].min() == pytest.approx(lo, abs=tol)
            assert ys[core].max() == pytest.approx(hi, abs=tol)

    def test_solver_builds_slices(self):
        mp = pytest.importorskip("meep")
        from beef.geometry.uniform import UniformCrossSection
        from beef.solvers.fdtd import FDTDSolver
        g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=H)
        s0 = FDTDSolver(material_stack=lean_stack(SLANT_Y), three_d=True, res=50)
        with pytest.raises(NotImplementedError, match="eps_averaging=False"):
            s0._build_geometry(g, s0._media(1.55)[0], None, 4.0, 3.0, 0.0)
        s = FDTDSolver(material_stack=lean_stack(SLANT_Y), three_d=True, res=50, eps_averaging=False)
        prisms = s._build_geometry(g, s._media(1.55)[0], None, 4.0, 3.0, 0.0)
        assert len(prisms) == 11 and all(not getattr(p, "sidewall_angle", 0) for p in prisms)
        ys = [max(v.y for v in p.vertices) for p in prisms]
        assert np.all(np.diff(ys) > 0)                        # top moves toward +y
        assert ys[-1] == pytest.approx(0.25 - 0.5 * (H / 11) * T15, abs=1e-9)
        with pytest.raises(NotImplementedError, match="three_d"):
            s2 = FDTDSolver(material_stack=lean_stack(SLANT_Y), three_d=False, eps_averaging=False)
            s2._build_geometry(g, s2._media(1.55)[0], None, 4.0, 3.0, 0.0)
        with pytest.raises(NotImplementedError, match="leaning"):
            s3 = FDTDSolver(material_stack=lean_stack(SLANT_Y), three_d=True, geometry_mode="materialgrid")
            s3._build_geometry(g, s3._media(1.55)[0], None, 4.0, 3.0, 0.0)
        s4 = FDTDSolver(material_stack=lean_stack(SLANT_Y), three_d=True, eig_parity=mp.EVEN_Y + mp.ODD_Z,
                        eps_averaging=False)
        with pytest.raises(ValueError, match="y symmetry"):
            s4._build_geometry(g, s4._media(1.55)[0], None, 4.0, 3.0, 0.0)
        # a lean along x keeps the y mirror
        s5 = FDTDSolver(material_stack=lean_stack(WallProfile.slanted(15.0, 0.0)), three_d=False,
                        eig_parity=mp.EVEN_Y, eps_averaging=False)
        s5._check_lean()

    def test_x_lean_eps_equals_vertical_without_averaging(self):
        """Without averaging, slices leaning along x draw exactly the vertical strip's
        cross-section (the case MEEP's averaging got 0.026 wrong in n_eff)."""
        mp = pytest.importorskip("meep")
        mp.verbosity(0)
        res = 40

        def eps(**kw):
            p = mp.Prism([mp.Vector3(x, y, Z0) for x, y in RECT], height=H, material=mp.Medium(epsilon=12))
            sim = mp.Simulation(cell_size=mp.Vector3(0.5, 1.2, 0.6), resolution=res, eps_averaging=False,
                                geometry=sw.meep_prisms([p], **kw), default_material=mp.Medium(epsilon=2))
            sim.init_sim()
            return sim.get_array(center=mp.Vector3(), size=mp.Vector3(0, 1.2, 0.6), component=mp.Dielectric)
        np.testing.assert_array_equal(eps(), eps(lean=15.0, lean_direction=0.0, reference_plane="top", dz=1 / res))

    def test_layered_rib_lean(self):
        pytest.importorskip("meep")
        from beef.geometry.uniform import UniformCrossSection
        from beef.solvers.fdtd import FDTDSolver
        rib = RibStack(film_height=0.6, etch_depth=0.4, wall_profile=WallProfile.slanted(10.0, 90.0))
        g = UniformCrossSection([(0.0, 1.0)], length=2.0, waveguide_height=0.6)
        s = FDTDSolver(material_stack=rib, three_d=True, res=50, dispersive=False, sim_height=3.0,
                       eps_averaging=False)
        s._media(1.55)
        prisms = [p for p in s._place_prisms(g.to_meep_prisms(s._media(1.55)[0], stub_length=0.5,
                                                              wg_height=0.6))
                  if hasattr(p, "vertices")]
        assert len(prisms) == 20                              # 0.4 um / 20 nm
        assert max(v.y for v in prisms[-1].vertices) == pytest.approx(0.5 - 0.01 * math.tan(math.radians(10)))


class TestFDTDX:
    @pytest.mark.parametrize("profile", [SLANT_Y, BLAZE_Y], ids=["slanted", "blazed"])
    def test_slices_follow_profile(self, profile):
        from beef.solvers.fdtdx_solver import FDTDXSolver
        s = FDTDXSolver(material_stack=lean_stack(profile), res=50)
        assert s.z_align_faces
        spec = s._layer_spec([1.55])
        keys = [e[0] for e in spec["extrusions"]]
        assert len(keys) == 11
        polys = s._layer_polygons(spec, {(2, 0): [RECT]})
        for i in (0, 5, 10):                                   # bottom, middle, top slices
            _, za, zb, _ = spec["extrusions"][i]
            lo, hi = bounds(polys[keys[i]])
            want_lo, want_hi = walls(profile, 0.5 * (za + zb))
            assert lo[1] == pytest.approx(want_lo - s.TIE_GROW, abs=1e-6)
            assert hi[1] == pytest.approx(want_hi + s.TIE_GROW, abs=1e-6)

    def test_symmetric_slices_unchanged(self):
        """No lean: slice entries are (layer, offset), as before."""
        from beef.solvers.fdtdx_solver import FDTDXSolver
        spec = FDTDXSolver(material_stack=MaterialStack(0.22, 2.0, sidewall_angle=65.0), res=50)._layer_spec([1.55])
        assert all(len(v) == 2 for v in spec["slices"].values())

    def test_section_cut_sees_lean(self):
        """The cross-section raster (what FDTDX's mode solver / cross_section_eps sees)."""
        from beef.solvers.fdtdx_solver import FDTDXGrid, FDTDXSolver
        s = FDTDXSolver(material_stack=lean_stack(SLANT_Y), res=50)
        spec = s._layer_spec([1.55])
        polys = s._layer_polygons(spec, {(2, 0): [RECT]})
        grid = FDTDXGrid(d=0.02, npml=0, n_inner=(10, 60, 11), lo=(-0.1, -0.6, Z0))
        yc = -0.6 + 0.02 * (np.arange(60) + 0.5)
        eps = s._raster_layers(spec, polys, 0.0, yc, np.arange(11), grid, 2.0)
        core = eps > 6
        lo_y = [yc[core[:, k]].min() for k in range(11)]
        assert np.all(np.diff(lo_y) >= 0) and lo_y[-1] - lo_y[0] > 0.04   # walls move toward +y


class _FakeLumerical:
    def __init__(self):
        self.polys = []

    def addpoly(self, **kw):
        self.polys.append(kw)


class TestLumerical:
    @pytest.mark.parametrize("profile", [SLANT_Y, BLAZE_Y], ids=["slanted", "blazed"])
    def test_slices_follow_profile(self, profile):
        from beef.solvers.lumerical_solver import LumericalFDTDSolver
        s = LumericalFDTDSolver(material_stack=lean_stack(profile), res=50)
        _, ex = s._layers(np.array([1.55]))
        f = _FakeLumerical()
        s._draw_extrusions(f, ex, {(2, 0): [RECT]}, {s._mkey(ex[0].eps): "si"})
        assert len(f.polys) == 11
        for i in (0, 5, 10):
            p = f.polys[i]
            want_lo, want_hi = walls(profile, p["z"] * 1e6)
            v = np.asarray(p["vertices"]) * 1e6
            assert v[:, 1].min() == pytest.approx(want_lo, abs=1e-6)
            assert v[:, 1].max() == pytest.approx(want_hi, abs=1e-6)

    def test_symmetry_refused(self):
        from beef.solvers.lumerical_solver import LumericalFDTDSolver
        with pytest.raises(ValueError, match="y symmetry"):
            LumericalFDTDSolver(material_stack=lean_stack(SLANT_Y), y_symmetry="anti-symmetric")
        with pytest.raises(ValueError, match="z symmetry"):
            LumericalFDTDSolver(material_stack=lean_stack(WallProfile.slanted(5.0, 0.0)), z_symmetry="symmetric")
        LumericalFDTDSolver(material_stack=lean_stack(WallProfile.slanted(5.0, 0.0)), y_symmetry="symmetric")
        with pytest.raises(ValueError, match="vertical walls"):
            LumericalFDTDSolver(material_stack=lean_stack(SLANT_Y), three_d=False)

    def test_fde_lumadd_slices(self):
        pytest.importorskip("meow")
        st = lean_stack(SLANT_Y).extrusion_rules_at(1.55)[(2, 0)][1](np.asarray(RECT))
        f = _FakeLumerical()
        st.geometry._lumadd(f, "si", 1)
        assert len(f.polys) == 22                              # 10 nm FDE slices
        for p in (f.polys[0], f.polys[11], f.polys[-1]):
            z = 0.5 * (p["z_min"] + p["z_max"]) * 1e6
            v = np.asarray(p["vertices"]) * 1e6
            assert (v[:, 1].min(), v[:, 1].max()) == (pytest.approx(walls(SLANT_Y, z)[0], abs=1e-6),
                                                      pytest.approx(walls(SLANT_Y, z)[1], abs=1e-6))


class TestTidy3D:
    @staticmethod
    def _slice(structures, z):
        from shapely import union_all
        return union_all([g for st in structures for g in st.geometry.intersections_plane(z=z)])

    @pytest.mark.parametrize("profile", [SLANT_Y, BLAZE_Y, WallProfile.from_wall_angles(80, 60, 30)],
                             ids=["slanted", "blazed", "general"])
    def test_mesh_follows_profile(self, profile):
        """One exact sheared solid (TriangleMesh) per joined outline; its cuts at the bottom,
        middle and top are the shared outline."""
        pytest.importorskip("tidy3d")
        pytest.importorskip("trimesh")
        from shapely import Polygon
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        s = Tidy3DFDTDSolver(material_stack=lean_stack(profile), res=50)
        structs = s._structures(None, np.array([1.55]), -1.0, 1.0, 0.0, 0.0, {}, polys={(2, 0): [RECT]})
        (st,) = structs
        assert st.geometry.type == "TriangleMesh"
        for z in (Z0 + 1e-4, 0.0, Z1 - 1e-4):
            (want,) = profile.outline_at([RECT], z, Z0, Z1)
            # 1e-5 um^2 over a ~5 um perimeter: the shared offset's 1 pm precision
            assert self._slice(structs, z).symmetric_difference(Polygon(want)).area < 1e-5

    def test_x_lean_cut_is_vertical_cross_section(self):
        pytest.importorskip("tidy3d")
        pytest.importorskip("trimesh")
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        s = Tidy3DFDTDSolver(material_stack=lean_stack(WallProfile.slanted(15.0, 0.0)), res=50)
        (st,) = s._structures(None, np.array([1.55]), -1.0, 1.0, 0.0, 0.0, {}, polys={(2, 0): [RECT]})
        (cut,) = st.geometry.intersections_plane(x=0.0)
        assert np.allclose(cut.bounds, (-0.25, Z0, 0.25, Z1))

    def test_collapsing_wall_raises(self):
        pytest.importorskip("trimesh")
        narrow = [(-1, -0.02), (1, -0.02), (1, 0.02), (-1, 0.02)]
        with pytest.raises((NotImplementedError, ValueError)):
            sw.sheared_prism_mesh(narrow, Z0, Z1, WallProfile.blazed(60.0, 90.0, "bottom"))

    def test_refusals(self):
        pytest.importorskip("tidy3d")
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        with pytest.raises(NotImplementedError, match="three_d"):
            Tidy3DFDTDSolver(material_stack=lean_stack(SLANT_Y), three_d=False)
        with pytest.raises(ValueError, match="y symmetry"):
            Tidy3DFDTDSolver(material_stack=lean_stack(SLANT_Y), y_symmetry="anti-symmetric")

    def test_holes_refused(self):
        pytest.importorskip("tidy3d")
        from shapely import box
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        ring = box(-1, -1, 1, 1).difference(box(-0.4, -0.4, 0.4, 0.4))
        pieces = [box(-1, -1, 1, -0.4), box(-1, 0.4, 1, 1), box(-1, -0.4, -0.4, 0.4), box(0.4, -0.4, 1, 0.4)]
        assert ring.area == pytest.approx(sum(p.area for p in pieces))
        s = Tidy3DFDTDSolver(material_stack=lean_stack(SLANT_Y))
        with pytest.raises(NotImplementedError, match="holes"):
            s._structures(None, np.array([1.55]), -1.0, 1.0, 0.0, 0.0, {},
                          polys={(2, 0): [list(p.exterior.coords) for p in pieces]})


class TestMeow:
    def test_parallelogram(self):
        pytest.importorskip("meow")
        st = lean_stack(SLANT_Y).extrusion_rules_at(1.55)[(2, 0)][1](np.asarray(RECT))
        (g2,) = st.geometry._project(0.0)
        s = H * T15
        assert np.allclose(g2.poly, [(-0.25 - s, Z0), (0.25 - s, Z0), (0.25, Z1), (-0.25, Z1)], atol=1e-6)

    def test_blazed_trapezoid(self):
        pytest.importorskip("meow")
        st = lean_stack(BLAZE_Y).extrusion_rules_at(1.55)[(2, 0)][1](np.asarray(RECT))
        (g2,) = st.geometry._project(0.0)
        assert np.allclose(g2.poly, [(-0.25 - H * C70, Z0), (0.25, Z0), (0.25, Z1), (-0.25, Z1)], atol=1e-6)

    def test_symmetric_rule_has_no_lean_fields_set(self):
        pytest.importorskip("meow")
        rule = MaterialStack(0.22, 2.0, sidewall_angle=65.0).extrusion_rules_at(1.55)[(2, 0)][1]
        assert not {"lean", "lean_direction"} & set(rule.model_fields_set)

    def test_lean_through_corner_raises(self):
        """A lean along x moves a corner of the outline through the cut: not a trapezoid."""
        kinked = [(-1, -0.25), (0, -0.25), (1, -0.5), (1, 0.5), (0, 0.25), (-1, 0.25)]
        with pytest.raises(NotImplementedError, match="linearly"):
            sw.slanted_cross_section(kinked, 0.04, Z0, Z1, 90.0, "top", 20.0, 180.0)
        with pytest.raises(NotImplementedError, match="topology"):   # the end leaves the cut
            sw.slanted_cross_section(RECT, 0.98, Z0, Z1, 90.0, "top", 20.0, 0.0)
        # far from the end, a lean along x leaves the cut a rectangle
        (t,) = sw.slanted_cross_section(RECT, 0.0, Z0, Z1, 90.0, "top", 20.0, 0.0)
        assert np.allclose(t, [(-0.25, Z0), (0.25, Z0), (0.25, Z1), (-0.25, Z1)])

    def test_eme_cross_section_eps(self):
        mw = pytest.importorskip("meow")
        from beef._utils import extrude_polygons
        structs = extrude_polygons({(2, 0): [RECT], (1, 0): [[(-1, -1), (1, -1), (1, 1), (-1, 1)]]},
                                   lean_stack(SLANT_Y).extrusion_rules_at(1.55))
        x = np.linspace(-0.6, 0.6, 241)
        y = np.linspace(-0.3, 0.3, 121)
        cell = mw.Cell(structures=structs, mesh=mw.Mesh2D(x=x, y=y), z_min=-0.1, z_max=0.1)
        cs = mw.CrossSection.from_cell(cell=cell, env=mw.Environment(wl=1.55, T=25.0))
        core = np.real(np.asarray(cs.nx)) > 3.0
        xc, yc = np.asarray(cs.mesh.x_), np.asarray(cs.mesh.y_)
        for zrow in (-0.09, 0.0, 0.09):
            j = int(np.argmin(np.abs(yc - zrow)))
            lo, hi = walls(SLANT_Y, yc[j])
            assert abs(xc[core[:, j]].max() - hi) <= 2 * (x[1] - x[0])
            assert abs(xc[core[:, j]].min() - lo) <= 2 * (x[1] - x[0])
