"""Angled sidewalls (beef/geometry/sidewall.py, MaterialStack.sidewall_angle).

Defaults must reproduce today's layers, rules and cache keys exactly; slanted walls must
reach MEEP, Tidy3D and the meow cross-sections with one geometry, and every solver that
cannot draw them must raise NotImplementedError naming the setting.
"""
import math

import numpy as np
import pytest

from beef.geometry import sidewall as sw
from beef.materials.stack import SIN_300, SOI_160, SOI_220, MaterialStack, layered_stack_key

RECT = [(-1.0, -0.25), (1.0, -0.25), (1.0, 0.25), (-1.0, 0.25)]
H = 0.22
INSET_65 = H / math.tan(math.radians(65))           # 0.10259 um


def slanted(angle=65.0, ref="bottom", **kw):
    return MaterialStack(wg_height=H, sz=2.0, sidewall_angle=angle, reference_plane=ref, **kw)


# ---------------------------------------------------------------------------------------
# data model, defaults, cache keys
# ---------------------------------------------------------------------------------------
class TestDefaults:
    def test_default_is_vertical(self):
        s = MaterialStack()
        assert s.sidewall_angle == 90.0 and s.reference_plane == "bottom"
        assert not s.has_slanted_walls() and s.is_isotropic()

    @pytest.mark.parametrize("stack", [SOI_160, SOI_220, SIN_300])
    def test_vertical_cache_key_unchanged(self, stack):
        # exactly what beef/cache/config.py recorded for a MaterialStack before cache_key()
        assert stack.cache_key() == {"wg_height": stack.wg_height, "sz": stack.sz}

    def test_solver_config_unchanged_for_vertical(self):
        from beef.cache.config import _solver_config
        from beef.solvers.fdtd import FDTDSolver
        cfg = _solver_config(FDTDSolver(material_stack=SOI_220), "solve")
        assert cfg["material_stack"] == {"wg_height": 0.22, "sz": 2.0}

    def test_slanted_changes_solver_config(self):
        from beef.cache.config import _solver_config
        from beef.solvers.fdtd import FDTDSolver
        a = _solver_config(FDTDSolver(material_stack=MaterialStack(0.22, 2.0)), "solve")
        b = _solver_config(FDTDSolver(material_stack=slanted()), "solve")
        c = _solver_config(FDTDSolver(material_stack=slanted(ref="top")), "solve")
        assert b["material_stack"] == {"wg_height": 0.22, "sz": 2.0, "sidewall_angle": 65.0,
                                       "reference_plane": "bottom", "slanted_joins": "union-v1"}
        assert len({str(a), str(b), str(c)}) == 3

    def test_layered_stack_key(self):
        # plain stack: None, as Lumerical / Tidy3D _version_key held before cache_key() existed
        assert layered_stack_key(SOI_220) is None
        assert layered_stack_key(slanted()) is None          # keyed via solver_config instead

        class Sub(MaterialStack):
            def cache_key(self):
                return {"model": "sub"}
        assert layered_stack_key(Sub()) == {"model": "sub"}

    def test_tidy3d_version_key_unchanged(self):
        pytest.importorskip("tidy3d")
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        vertical = Tidy3DFDTDSolver(material_stack=SOI_220)._version_key()
        angled = Tidy3DFDTDSolver(material_stack=slanted())._version_key()
        assert vertical["material_stack"] is None
        assert angled == {**vertical, "sidewall_geometry": "union-before-extrusion-v1"}

    def test_vertical_extrusion_rules_unchanged(self):
        mw = pytest.importorskip("meow")
        rules = SOI_220.extrusion_rules_at(1.55)
        for r in rules[(2, 0)] + rules[(1, 0)]:
            assert type(r) is mw.GdsExtrusionRule
        assert [(r.h_min, r.h_max, r.mesh_order) for r in rules[(2, 0)]] == [
            (-1.0, -0.11, 2), (-0.11, 0.11, 1), (0.11, 1.0, 2)]

    @pytest.mark.parametrize("angle", [0.0, 180.0, -10.0, float("nan")])
    def test_bad_angle(self, angle):
        with pytest.raises(ValueError, match="sidewall_angle"):
            slanted(angle)

    def test_bad_reference_plane(self):
        with pytest.raises(ValueError, match="reference_plane"):
            slanted(ref="center")


class TestExtrusionProtocol:
    def test_four_tuple_is_vertical(self):
        e = sw.as_extrusion(((2, 0), -0.11, 0.11, 12.0))
        assert e == ((2, 0), -0.11, 0.11, 12.0, 90.0, "bottom", 0.0, 0.0) and e.vertical

    def test_six_tuple(self):
        e = sw.as_extrusion([[2, 0], -0.11, 0.11, 12.0, 65, "top"])
        assert e.layer == (2, 0) and e.sidewall_angle == 65.0 and e.reference_plane == "top"
        assert not e.vertical

    def test_bad_length(self):
        with pytest.raises(ValueError):
            sw.as_extrusion(((2, 0), 0, 1))


# ---------------------------------------------------------------------------------------
# the shared offset routine
# ---------------------------------------------------------------------------------------
class TestOffset:
    def test_zero_offset_is_identity(self):
        assert sw.offset_polygons([RECT], 0.0) == [list(RECT)]

    def test_rect_inset(self):
        (p,) = sw.offset_polygons([RECT], -0.1)
        p = np.asarray(p)
        assert np.allclose(p.min(0), [-0.9, -0.15], atol=1e-6)
        assert np.allclose(p.max(0), [0.9, 0.15], atol=1e-6)

    @pytest.mark.parametrize("ref,half_bottom,half_top", [
        ("bottom", 0.25, 0.25 - INSET_65),
        ("middle", 0.25 + INSET_65 / 2, 0.25 - INSET_65 / 2),
        ("top", 0.25 + INSET_65, 0.25)])
    def test_cross_section_trapezoid(self, ref, half_bottom, half_top):
        (t,) = sw.slanted_cross_section(RECT, 0.0, -H / 2, H / 2, 65.0, ref)
        assert np.allclose(t, [(-half_bottom, -H / 2), (half_bottom, -H / 2),
                               (half_top, H / 2), (-half_top, H / 2)], atol=1e-6)

    def test_reentrant_wall_widens(self):
        (t,) = sw.slanted_cross_section(RECT, 0.0, -H / 2, H / 2, 115.0, "bottom")
        assert np.isclose(t[2][0], 0.25 + INSET_65, atol=1e-6)

    def test_feature_closes_before_top(self):
        narrow = [(-1, -0.05), (1, -0.05), (1, 0.05), (-1, 0.05)]
        with pytest.raises(ValueError, match="closes"):
            sw.bottom_polygons([narrow], -H / 2, H / 2, 65.0, "bottom")

    def test_topology_change_raises(self):
        # a C shape whose 0.1 um slot closes going up a re-entrant (115 deg) wall: the cut
        # through both arms has 2 intervals at the bottom, 1 at the top
        c_shape = [(-1, -0.3), (1, -0.3), (1, -0.05), (-0.5, -0.05), (-0.5, 0.05), (1, 0.05),
                   (1, 0.3), (-1, 0.3)]
        with pytest.raises(NotImplementedError, match="topology"):
            sw.slanted_cross_section(c_shape, 0.0, -H / 2, H / 2, 115.0, "bottom")


# ---------------------------------------------------------------------------------------
# engines: MEEP, Tidy3D, meow agree with the shared outline
# ---------------------------------------------------------------------------------------
class TestMeep:
    def test_vertical_prisms_rebuilt_exactly(self):
        mp = pytest.importorskip("meep")
        p = mp.Prism([mp.Vector3(x, y, -H / 2) for x, y in RECT], height=H, material=mp.Medium(epsilon=12))
        (q,) = sw.meep_prisms([p], 0.5, 0.1)
        assert [(v.x, v.y, v.z) for v in q.vertices] == [(x - 0.5, y - 0.1, -H / 2) for x, y in RECT]
        assert q.height == H and q.sidewall_angle == 0

    @pytest.mark.parametrize("ref", ["bottom", "top"])
    def test_slanted_prism(self, ref):
        mp = pytest.importorskip("meep")
        p = mp.Prism([mp.Vector3(x, y, -H / 2) for x, y in RECT], height=H, material=mp.Medium(epsilon=12))
        (q,) = sw.meep_prisms([p], sidewall_angle=65.0, reference_plane=ref)
        assert math.isclose(q.sidewall_angle, math.radians(25))
        ys = [v.y for v in q.vertices]
        want = 0.25 if ref == "bottom" else 0.25 + INSET_65
        assert math.isclose(max(ys), want, abs_tol=1e-6) and all(v.z == -H / 2 for v in q.vertices)

    def test_meep_draws_the_shared_outline(self):
        """MEEP's eps at the top and bottom of a 65 deg strip matches outline_at."""
        mp = pytest.importorskip("meep")
        mp.verbosity(0)
        p = mp.Prism([mp.Vector3(x, y, -H / 2) for x, y in RECT], height=H, material=mp.Medium(epsilon=12))
        q = sw.meep_prisms([p], sidewall_angle=65.0)
        sim = mp.Simulation(cell_size=mp.Vector3(0.1, 0.8, 0.4), resolution=200, geometry=q,
                            eps_averaging=False)
        sim.init_sim()
        for z in (-0.1, 0.1):
            half = 0.25 - (z + H / 2) / math.tan(math.radians(65))
            inside = sim.get_epsilon_point(mp.Vector3(0, half - 0.012, z)).real
            outside = sim.get_epsilon_point(mp.Vector3(0, half + 0.012, z)).real
            assert inside == pytest.approx(12) and outside == pytest.approx(1)

    def test_2d_raises(self):
        mp = pytest.importorskip("meep")
        p = mp.Prism([mp.Vector3(x, y, 0) for x, y in RECT], height=mp.inf, material=mp.Medium(epsilon=12))
        with pytest.raises(NotImplementedError, match="three_d"):
            sw.meep_prisms([p], sidewall_angle=65.0)

    def test_fdtd_solver_places_slanted_prisms(self):
        pytest.importorskip("meep")
        from beef.geometry.uniform import UniformCrossSection
        from beef.solvers.fdtd import FDTDSolver
        g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=H)
        s = FDTDSolver(material_stack=slanted(), three_d=True)
        prisms = s._build_geometry(g, s._media(1.55)[0], None, 4.0, 3.0, 0.0)
        assert prisms and all(math.isclose(p.sidewall_angle, math.radians(25)) for p in prisms)
        s2 = FDTDSolver(material_stack=slanted(), three_d=False)
        with pytest.raises(NotImplementedError):
            s2._build_geometry(g, s2._media(1.55)[0], None, 4.0, 3.0, 0.0)
        s3 = FDTDSolver(material_stack=slanted(), three_d=True, geometry_mode="materialgrid")
        with pytest.raises(NotImplementedError, match="materialgrid"):
            s3._build_geometry(g, s3._media(1.55)[0], None, 4.0, 3.0, 0.0)


class TestTidy3D:
    @staticmethod
    def _slice(structures, z):
        from shapely import union_all

        return union_all([shape for st in structures for shape in st.geometry.intersections_plane(z=z)])

    @pytest.mark.parametrize("ref", ["bottom", "middle", "top"])
    def test_polyslab_matches_shared_outline(self, ref):
        """Tidy3D's slanted PolySlab cut at z equals outline_at (the convention check)."""
        pytest.importorskip("tidy3d")
        from beef.geometry.uniform import UniformCrossSection
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        s = Tidy3DFDTDSolver(material_stack=slanted(ref=ref), res=20)
        g = UniformCrossSection([(0.0, 0.5)], length=2.0, waveguide_height=H)
        structs = s._structures(g, np.array([1.55]), -1.0, 1.0, 1.0, 1.0, {})
        for z in (-0.1, 0.0, 0.1):
            ymin, ymax = self._slice(structs, z).bounds[1::2]
            half = 0.25 + sw.offset_at(z, -H / 2, H / 2, 65.0, ref)
            assert ymax == pytest.approx(half, abs=1e-6) and ymin == pytest.approx(-half, abs=1e-6)

    @pytest.mark.parametrize("ref", ["bottom", "middle", "top"])
    def test_touching_polygons_match_single_outline(self, ref):
        pytest.importorskip("tidy3d")
        from shapely import Point, box
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver

        s = Tidy3DFDTDSolver(material_stack=slanted(ref=ref))
        # Floating-point placement can move an intended shared edge by a fraction of a grid cell.
        halves = [box(-1, -0.25, 0, 0.25), box(1e-15, -0.25, 1, 0.25)]
        split = [list(p.exterior.coords) for p in halves]
        args = (None, np.array([1.55]), -1.0, 1.0, 0.0, 0.0, {})
        split_st = s._structures(*args, polys={(2, 0): split})
        whole_st = s._structures(*args, polys={(2, 0): [RECT]})
        for z in (-0.1, 0.0, 0.1):
            cut = self._slice(split_st, z)
            assert cut.covers(Point(0, 0))
            assert cut.symmetric_difference(self._slice(whole_st, z)).area < 1e-10

    def test_angled_ring_and_disjoint_guide(self):
        pytest.importorskip("tidy3d")
        from shapely import box
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver

        s = Tidy3DFDTDSolver(material_stack=slanted())
        guide = box(2, -0.25, 3, 0.25)
        outer, hole = box(-1, -1, 1, 1), box(-0.4, -0.4, 0.4, 0.4)
        pieces = [box(-1, -1, 1, -0.4), box(-1, 0.4, 1, 1),
                  box(-1, -0.4, -0.4, 0.4), box(0.4, -0.4, 1, 0.4), guide]
        polys = {(2, 0): [list(p.exterior.coords) for p in pieces]}
        registered = s._structures(None, np.array([1.55]), -1.0, 3.0, 0.0, 0.0, {}, polys=polys)
        for z in (-0.1, 0.0, 0.1):
            offset = sw.offset_at(z, -H / 2, H / 2, 65.0, "bottom")
            expected = outer.difference(hole).union(guide).buffer(offset, join_style="mitre")
            cut = self._slice(registered, z)
            assert len(cut.geoms) == 2
            assert cut.symmetric_difference(expected).area < 1e-8

    def test_full_mmi_taper_joins(self):
        pytest.importorskip("tidy3d")
        from shapely import Point
        from beef.geometry.mmi import MMI
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver

        g = MMI(2, 2, mm_length=28.0, mm_width=2.8, waveguide_width=0.45, taper_length=4.0,
                taper_width=1.3, waveguide_offset=1.5, waveguide_height=H, use_neighbor_aperture=True)
        s = Tidy3DFDTDSolver(res=20, sim_width=5.0, sim_height=1.5, material_stack=slanted(),
                             output_monitor_centers=[1.25, -1.25])
        sim = s.build_solve(g, [1.55])
        for z in (0.0, 0.1):
            cut = self._slice(sim.structures, z)
            assert all(cut.covers(Point(x, y)) for x in (-18, -14, 14, 18) for y in (-0.75, 0.75))

    def test_vertical_polyslab_unchanged(self):
        pytest.importorskip("tidy3d")
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver
        s = Tidy3DFDTDSolver(material_stack=SOI_220, res=20)
        pieces = [RECT, [(x + 2, y) for x, y in RECT]]
        structs = s._structures(None, np.array([1.55]), -1.0, 3.0, 0.0, 0.0, {}, polys={(2, 0): pieces})
        assert len(structs) == 2
        for st, piece in zip(structs, pieces):
            slab = st.geometry
            assert slab.type == "PolySlab" and slab.sidewall_angle == 0
            np.testing.assert_array_equal(slab.vertices, piece)
            assert not {"sidewall_angle", "reference_plane"} & set(slab.model_fields_set)

    def test_layered_extrusion_angle(self):
        pytest.importorskip("tidy3d")
        from beef.solvers.tidy3d_solver import Tidy3DFDTDSolver

        class Layered(MaterialStack):
            def fdtdx_layers(self, wl):
                return {"background": [], "extrusions": [((2, 0), -0.11, 0.11, 12.0, 70.0, "top")]}
        s = Tidy3DFDTDSolver(material_stack=Layered(0.22, 2.0))
        (e,) = s._layers_at(1.55)[1]
        assert e.sidewall_angle == 70.0 and e.reference_plane == "top"


class TestMeow:
    def test_slanted_rule_cross_section(self):
        pytest.importorskip("meow")
        rules = slanted().extrusion_rules_at(1.55)
        core = rules[(2, 0)][1]
        st = core(np.asarray(RECT))
        (g2,) = st.geometry._project(0.0)
        assert np.allclose(g2.poly, [(-0.25, -0.11), (0.25, -0.11), (0.25 - INSET_65, 0.11),
                                     (-0.25 + INSET_65, 0.11)], atol=1e-6)
        assert st.geometry._project(5.0) == []                   # outside the polygon

    def test_eme_cross_section_eps(self):
        """The meow cross-section's index map (what the MPB / tidy3d backends solve) has the
        trapezoid."""
        mw = pytest.importorskip("meow")
        from beef._utils import extrude_polygons
        structs = extrude_polygons({(2, 0): [RECT], (1, 0): [[(-1, -1), (1, -1), (1, 1), (-1, 1)]]},
                                   slanted().extrusion_rules_at(1.55))
        x = np.linspace(-0.5, 0.5, 201)
        y = np.linspace(-0.3, 0.3, 121)
        mesh = mw.Mesh2D(x=x, y=y)
        cell = mw.Cell(structures=structs, mesh=mesh, z_min=-0.1, z_max=0.1)
        cs = mw.CrossSection.from_cell(cell=cell, env=mw.Environment(wl=1.55, T=25.0))
        core = np.real(np.asarray(cs.nx)) > 3.0
        xc, yc = np.asarray(cs.mesh.x_), np.asarray(cs.mesh.y_)
        assert core.any()
        for zrow in (-0.09, 0.0, 0.09):
            j = int(np.argmin(np.abs(yc - zrow)))
            half = 0.25 - (yc[j] + H / 2) / math.tan(math.radians(65))
            # 2 cells: nx sits on meow's staggered (Ex) grid, half a cell off the centres
            assert abs(xc[core[:, j]].max() - half) <= 2 * (x[1] - x[0])
            assert abs(xc[core[:, j]].min() + half) <= 2 * (x[1] - x[0])


# ---------------------------------------------------------------------------------------
# z-sliced walls: FDTDX, Lumerical FDTD / EME, Lumerical FDE (meow)
# ---------------------------------------------------------------------------------------
class TestWallSlices:
    def test_one_slice_per_cell(self):
        sl = sw.wall_slices(-H / 2, H / 2, 65.0, "bottom", 0.02)
        assert len(sl) == 11
        assert sl[0][0] == pytest.approx(-H / 2) and sl[-1][1] == pytest.approx(H / 2)
        # mid-height offsets: linear from -0.5 to -10.5 slice thicknesses of inset
        t = H / 11
        assert [o for _, _, o in sl] == pytest.approx(
            [-(k + 0.5) * t / math.tan(math.radians(65)) for k in range(11)])

    def test_at_least_one_slice(self):
        assert len(sw.wall_slices(0.0, 0.001, 80.0, "bottom", 0.02)) == 1


class _FakeLumerical:
    def __init__(self):
        self.polys = []

    def addpoly(self, **kw):
        self.polys.append(kw)


class TestFDTDX:
    def test_plain_vertical_is_not_layered(self):
        from beef.solvers.fdtdx_solver import FDTDXSolver
        assert FDTDXSolver(material_stack=SOI_220)._layer_spec(None) is None

    def test_plain_slanted_becomes_sliced_layers(self):
        from beef.solvers.fdtdx_solver import FDTDXSolver
        s = FDTDXSolver(material_stack=slanted(), res=50)
        spec = s._layer_spec([1.55])
        assert spec["background"] == [] and len(spec["extrusions"]) == 11      # 0.22 um / 20 nm
        assert not s._smooth_plain()
        z = [e[1] for e in spec["extrusions"]] + [spec["extrusions"][-1][2]]
        assert z[0] == pytest.approx(-H / 2) and z[-1] == pytest.approx(H / 2)
        assert np.allclose(np.diff(z), H / 11)
        assert len(spec["exempt"]) == 10                     # inner slice faces
        polys = s._layer_polygons(spec, {(2, 0): [RECT]})
        top_key = spec["extrusions"][-1][0]
        half = 0.25 + spec["slices"][top_key][1] + s.TIE_GROW
        assert np.max(np.asarray(polys[top_key])[:, 1]) == pytest.approx(half, abs=1e-6)
        assert half == pytest.approx(0.25 - (10.5 * H / 11) / math.tan(math.radians(65)) + s.TIE_GROW)

    def test_layered_vertical_unchanged(self):
        from beef.solvers.fdtdx_solver import FDTDXSolver

        class Layered(MaterialStack):
            def fdtdx_layers(self, wl):
                return {"background": [(-np.inf, -0.5, 2.0)],
                        "extrusions": [((2, 0), -0.11, 0.11, 12.0)],
                        "coat_faces_exempt": [0.3]}
        spec = FDTDXSolver(material_stack=Layered(0.22, 2.0))._layer_spec([1.55])
        assert spec["background"] == [(-np.inf, -0.5, 2.0)]
        assert spec["extrusions"] == [((2, 0), -0.11, 0.11, 12.0)]
        assert spec["exempt"] == (0.3,) and spec["slices"] == {}

    def test_layered_slanted_extrusion(self):
        from beef.solvers.fdtdx_solver import FDTDXSolver

        class Layered(MaterialStack):
            def fdtdx_layers(self, wl):
                return {"background": [], "extrusions": [((2, 0), -0.11, 0.11, 12.0, 80.0, "top"),
                                                         ((3, 0), 0.11, 0.2, 2.0)]}
        spec = FDTDXSolver(material_stack=Layered(0.22, 2.0), res=50)._layer_spec([1.55])
        keys = [e[0] for e in spec["extrusions"]]
        assert keys[-1] == (3, 0) and all(k[2:] == ("sw", i) for i, k in enumerate(keys[:-1]))
        assert spec["slices"][keys[-2]][1] == pytest.approx(
            (0.5 * H / 11) / math.tan(math.radians(80)))              # grows below the top


class TestLumerical:
    def test_slanted_slices_drawn(self):
        from beef.solvers.lumerical_solver import LumericalFDTDSolver
        s = LumericalFDTDSolver(material_stack=slanted(), res=50)
        bg, ex = s._layers(np.array([1.55]))
        f = _FakeLumerical()
        s._draw_extrusions(f, ex, {(2, 0): [RECT]}, {s._mkey(ex[0].eps): "si"})
        assert len(f.polys) == 11
        assert sum(p["z_span"] for p in f.polys) == pytest.approx(H * 1e-6)
        widths = [np.ptp(p["vertices"][:, 1]) for p in f.polys]
        assert widths[0] < 0.5e-6 and np.all(np.diff(widths) < 0)

    def test_vertical_draw_unchanged(self):
        from beef.solvers.lumerical_solver import LumericalFDTDSolver
        s = LumericalFDTDSolver(material_stack=SOI_220, res=50)
        bg, ex = s._layers(np.array([1.55]))
        f = _FakeLumerical()
        s._draw_extrusions(f, ex, {(2, 0): [RECT]}, {s._mkey(ex[0].eps): "si"})
        (p,) = f.polys
        assert np.array_equal(p["vertices"], np.asarray(RECT) * 1e-6)
        assert p["z"] == 0.0 and p["z_span"] == pytest.approx(H * 1e-6)

    def test_dispersive_layers_keep_angle(self):
        from beef.solvers.lumerical_solver import LumericalFDTDSolver
        s = LumericalFDTDSolver(material_stack=slanted(), dispersive=True)
        _, (e,) = s._layers(np.array([1.5, 1.6]))
        assert isinstance(e.eps, tuple) and e.sidewall_angle == 65.0

    def test_lumerical_eme_builds(self):
        from beef.solvers.lumerical_eme import LumericalEMESolver
        LumericalEMESolver(material_stack=slanted())

    def test_fde_lumadd_slices(self):
        pytest.importorskip("meow")
        st = slanted().extrusion_rules_at(1.55)[(2, 0)][1](np.asarray(RECT))
        f = _FakeLumerical()
        st.geometry._lumadd(f, "si", 1)
        assert len(f.polys) == 22                              # 0.22 um / 10 nm
        assert sum(p["z_max"] - p["z_min"] for p in f.polys) == pytest.approx(H * 1e-6)


class TestMeowMeepPolygonFix:
    def test_polygon_fills_whole_cell_in_z(self):
        """meow's MPB backend drew a Polygon2D from z = 0 only (half its z-periodic cell)."""
        mp = pytest.importorskip("meep")
        mw = pytest.importorskip("meow")
        from meow.fde import meep as backend
        mp.verbosity(0)
        st = mw.Structure2D(material=mw.IndexMaterial(name="core_sw_test", n=3.5),
                            geometry=mw.Polygon2D(poly=np.array([(-0.25, -0.11), (0.25, -0.11),
                                                                  (0.15, 0.11), (-0.15, 0.11)])))
        env = mw.Environment(wl=1.55, T=25.0)
        orig = backend._meep_geometry
        with sw.meow_meep_polygon_fix():
            obj = backend._meep_geometry(st, env, mp)
        assert backend._meep_geometry is orig                     # restored
        sim = mp.Simulation(cell_size=mp.Vector3(1, 1, 1), resolution=20, geometry=[obj],
                            eps_averaging=False)
        sim.init_sim()
        for z in (-0.3, 0.0, 0.3):
            assert sim.get_epsilon_point(mp.Vector3(0, 0, z)).real == pytest.approx(3.5 ** 2)

    def test_rectangles_untouched(self):
        mp = pytest.importorskip("meep")
        mw = pytest.importorskip("meow")
        from meow.fde import meep as backend
        st = mw.Structure2D(material=mw.IndexMaterial(name="core_sw_test", n=3.5),
                            geometry=mw.Rectangle(x_min=-0.25, x_max=0.25, y_min=-0.11, y_max=0.11))
        env = mw.Environment(wl=1.55, T=25.0)
        a = backend._meep_geometry(st, env, mp)
        with sw.meow_meep_polygon_fix():
            b = backend._meep_geometry(st, env, mp)
        assert type(a) is type(b) and a.size == b.size and a.center == b.center
