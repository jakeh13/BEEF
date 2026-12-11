# Geometry

All geometries share the `DeviceGeometry` interface (`section_prisms`, `section_gds`,
`width_at`, `center_at`), which is what lets any of them slot into a hybrid cascade.

::: beef.geometry.base.DeviceGeometry

::: beef.geometry.mmi.MMI

::: beef.geometry.mmi.MMIPort

::: beef.geometry.coupler.DirectionalCoupler

::: beef.geometry.taper.Taper

::: beef.geometry.sbend.SBend

::: beef.geometry.uniform.UniformCrossSection

::: beef.geometry.compound.CompoundGeometry

::: beef.geometry.compound.WaveguideRun

::: beef.geometry.gds_import.GdsGeometry

::: beef.geometry.gds_import.load_gds_polygons

::: beef.geometry.bend.BendGeometry

::: beef.geometry.ring_coupler.RingResonatorCouplerSection

::: beef.geometry.ring_bend.RingResonatorBendSection

::: beef.geometry.arc_polygon
