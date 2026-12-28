# Changelog

All notable changes to BEEF are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- `tests/test_hybrid_power_phase.py` (slow): interface normalization end to end on a lossless
  220 nm strip split FDTD | EME | FDTD (res 20, `calibration_target="fdtd"`, cuts at 1.0 / 1.5 /
  2.0 µm). Output power sum |a|^2 = 0.990-0.994 (0.3-0.5 % per FDTD section); transmitted phase
  equals beta_cal * L_ref to 0.79 deg and moves 0.74 deg across cuts. L_ref = L_total +
  2 * monitor_margin: the chain's phase reference planes are the end sections' FDTD monitors,
  `monitor_margin` outside each port. On the averaged-MPB path both sides are unit-power
  normalized (Meep coefficients |alpha|^2 = power; EME modes 0.5*int(E x H).z = 1, equal to the
  power for the real gauge-fixed modes); Meep's `get_eigenmode` fields carry one common extra
  factor 1.43 on E and H (H/E agrees to 1.2 % TE0, 4.5 % TM0 at res 40), which the E-only
  normalized mode-identity overlap is insensitive to.
- `MirrorSpec(mode_signs="auto")`: the cross-path parity vector read off the mirror symmetry of
  the partner section's own interface eigenmodes (for an FDTD partner, the `get_eigenmode()`
  fields its coefficients are projected on; one mode solve per device, no time-stepping), instead
  of a vector measured from a two-arm FDTD run. Per mode, r_n = Re sum[E_y E_y*(y') - E_z E_z*(y')]
  / sum|E_t|^2 with y' the mirror of y (E_z reflected as a vector); p_n = sign(r_n), and the solve
  raises if any |r_n| < `parity_min_ratio` (default 0.9: asymmetric cross-section or a mixed
  near-degenerate pair). Result in `HybridSolver.last_mode_signs`. Public helpers
  `mirror_mode_parities()` and `interface_mode_parities()` (the latter for hand-assembled
  cascades). The explicit-vector path is unchanged. Validated at the example resolutions:
  directional coupler (5 modes) and SOI_160 FP coupler (2 modes) reproduce the measured vectors,
  min |r| 0.99999996; the 2x2 MMI (14 modes, min |r| 0.99999997) reproduces it on every mode the
  launch excites and differs only on mode 8, which no launch excites (|M|^2 ~ 5e-12), whose
  measured sign was noise (corrected in the example; effect on T < 1e-11). Cached two-arm FDTD
  pairs give mirror-reuse residuals of 5.7e-5 (2x2), 1.4e-5 (DC), 2.8e-5 (FP). The 2x2, DC and
  FP examples now use the automatic signs.
- `EMESolver(eps_averaging=True)` (new, default True, the same notion as FDTDSolver's):
  `mode_solver="meep"` (and `"auto"` resolved to it) now builds the cross-section as a
  `meep.mpb.ModeSolver` with MPB's subpixel averaging and `find_k` at fixed frequency
  (`beef/solvers/_mpb_modes.py`), returning meow Modes on the same grid (#39). 220 nm SOI TE0 β
  at res 40: 9.558 rad/µm vs 9.575 converged (9.399 through `get_eigenmode`).
  `eps_averaging=False` is the old `compute_modes_meep` path, bit-identical, with the old cache
  keys (pinned in `tests/test_mpb_averaging.py`); the averaged path has its own key. The golden
  tests are pinned to `eps_averaging=False`.
  The averaged solve is deterministic and gauge-fixed: MPB runs with `deterministic=True`, and
  `fix_mode_gauge` makes each mode's transverse E real with the sign of its dominant
  (1, x, y, xy) moment positive, so a re-solved cross-section returns the same basis (seed,
  rank count and solve history no longer matter) and a smooth taper keeps its mode signs. The
  first version seeded MPB from the clock, so every solve had its own per-mode signs; that broke
  multi-cell (tapered) bodies in hybrids (interface gauge alignment re-solves the end
  cross-section) and per-cell reference fields. Uniform bodies were unaffected (a diagonal body
  matrix carries no sign). Each band is also root-found with two guard bands in the
  eigensolver block: with the block ending at the band itself, a near-degenerate partner (twin
  weakly coupled guides, 9e-6 apart in n_eff) stayed mixed into it (6 %, start-vector
  dependent), which moved the EME-only 2x2 golden by up to 11 pp at 1.53 um. Cache tag
  `mode_eps_averaging: "mpb-gauge-guard"`; entries from the earlier versions ("mpb",
  "mpb-gauge") are never reused.
- Averaged-MPB modes, near-degenerate clusters (`realify_mixed_clusters`): MPB returned some
  near-degenerate pairs as complex combinations of the two real modes (twin input tapers of the
  waisted 2x2, dn ~ 1e-5, transverse realness 0.65-0.95) and opposite-parity pairs on
  mirror-symmetric sections as small real rotations (parity 0.9997). meow's interface overlaps
  (unconjugated E x H) are invariant to neither: the full-device EME of the waisted 2x2 gave
  T = 0.07 per port at res 20 (Tidy3D 0.44), its mirror-image bar responses differed by 98 deg,
  and at res 40 its bar/cross phase was -117 to -105 deg instead of -90. Each cluster of modes
  closer than 5e-3 in n_eff that holds a complex-mixed mode is replaced by the modes' real-gauge
  parts (strong mixes: a localized real basis of the cluster span), and on a mirror-symmetric
  mesh/span each mode by its dominant-parity part, Loewdin-orthonormalized in meow's inner
  product. Res-20 waisted 2x2: T 0.439/0.443, phase -89.50 deg, mirror pair equal to 3e-5
  (Tidy3D: 0.435/0.442, -89.40 deg). Also: a root-finder solve that jumps more than 20 % in k
  restarts MPB from random fields (warm-starting from far away stalled the eigensolver for
  > 20 min on an off-axis taper cell). Cache tag `mode_eps_averaging: "mpb-real-parity"`;
  "mpb-gauge-guard" entries are never reused.
- `calibration_target="mode_solver"` redesign: `reference_mode_solver` defaults to `"auto"`,
  resolved by the same function as the EME sections' `mode_solver="auto"` (MEEP → averaged
  MPB, raising with `eps_averaging=False`; Lumerical → FDE; Tidy3D/FDTDX → Tidy3D; no FDTD
  section → Tidy3D; mixed engines → raise). Explicit `"tidy3d"` keeps its cache keys (pinned),
  and `"auto"` resolving to Tidy3D hashes identically. Reference modes are ordered by
  transverse-field overlap with the neighbouring port modes (Hungarian, raises below η = 0.9 or
  when the assignment changes across the band); recorded as `BodyCalibration.reference_order`
  / `reference_match_overlap`. A tapered body now runs the multi-cell EME on reference modes
  resampled onto the EME mesh (`BodyCalibration.tapered`) instead of raising without
  `cell_neff_fn`. A uniform body still runs no mode solve at its own resolution (now tested).
  `reference_resolution` equal to the body resolution is allowed and logged.

- Per-stage timing (`beef.timing`): `FDTDSolver.solve`/`solve_section`/calibration runs,
  `EMESolver.compute_modes`/`solve_section`/`solve_section_length_sweep`, the hybrid
  calibration and cascade, and `solve_length_sweep` record wall time (`time.perf_counter`),
  process-lifetime peak RSS of the rank, rank count, host and (FDTD) Meep time steps and grid
  cells. Each new cache entry gets a `timing.json` next to `config.json`; cache hits leave it
  unchanged. `HybridSolver` exposes the records as `last_timings` (and `result.timings` on
  `solve()`). `scripts/collect_timings.py` tabulates a cache; `scripts/run_metadata.py` writes
  a per-job hardware/software record.
- `examples/mmi_2x2/python/mmi_2x2_fdtd.py`: optional `MMI_2X2_LENGTH`, `BEEF_SAVE_DIR` and
  `BEEF_OUTPUT_DIR` overrides for the length benchmark (defaults unchanged).
- `HybridSolver(calibration_target="none" | "fdtd" | "mode_solver")`: what a uniform body
  propagates on. `"fdtd"` is the existing `calibrate_body_neff=True` behaviour (the bool stays as
  its alias; results and goldens unchanged); `"mode_solver"` gives the body the n_eff of a
  converged reference mode solve (`reference_mode_solver`, default meow's local Tidy3D solver, at
  `reference_resolution`, default 160 px/µm) through the existing `neff_override` path. A tapered
  body under `"mode_solver"` needs `cell_neff_fn` and raises without it. The choice is in the
  section cache key; the body's n_eff is already in the EME cache fingerprint.
- Stub phase correction (`stub_correction`, on by default under `"mode_solver"`): each FDTD
  section's S-matrix is multiplied by `exp(i[(β_ref,i − β_FDTD,i) s_i + (β_ref,j − β_FDTD,j) s_j])`
  at the ports facing a calibrated body, `s` being the straight run of body cross-section inside
  that section (from `width_at`/`center_at`), applied after mirroring. β_FDTD is the neighbour's
  phase-fit calibration. A uniform straight chain then carries `exp(i β_ref L)` wherever it is cut.
  `last_calibrations[k]` holds a `BodyCalibration` (β_ref, β_FDTD, the correction rate and stub
  lengths, reference settings, the FDTD material correction).
- `FDTDSolver(material_correction={...})`: grid-error compensation applied when the geometry is
  built: `dn_core`/`dn_clad` (permittivity shift (n+dn)² − n² at band centre), `width_bias` (µm,
  every core outline grown by half on each edge), `deps_core` (diagonal core permittivity). Off by
  default; None and all-zero leave cache keys and results unchanged, anything else is in the key.
- `beef.calibration` (`platform.py`): per-platform fit of that correction. Reference β and its
  Jacobian `∂β/∂(dn_core, dn_clad, width_bias)` from meow's local Tidy3D solver
  (`reference_modes`, `reference_jacobian`, `PerturbedStack`, `width_biased`); device targets on
  β differences (`mode_targets`: MMI β₀ − β_m, coupler β_even − β_odd, strip β and group index);
  weighted least squares over several cross-sections (`fit_platform_correction`); a JSON
  `PlatformCorrection` record; leave-one-out validation (`held_out_report`); FDTD verification
  with a secant update (`refine_with_fdtd`); a linear grid-error model (`predict_fdtd_beta`).
- `beef.solvers.hybrid.straight_stub_length()` (the straight-run scan behind the stub correction,
  now public) and `beef.calibration.stub_phase()`.
- `examples/high_contrast_grating_fabry_perot/python/hcg_fabry_perot_hybrid.py`:
  `HCGFP_CAL_TARGET=mode_solver` puts the coupler body and the arms on the converged reference β
  (meow's local Tidy3D solver, `HCGFP_REF_RES`, default 200) and moves the straight FDTD runs of
  those cross-sections onto it with the per-mode stub correction: the body stub inside each
  coupler S-bend section, the coupler's outer de-embedding run, and the HCG mirror's access stub
  (twice in r). `"fdtd"` stays the default and its outputs are unchanged. `HCGFP_SAVE_DIR` /
  `HCGFP_OUTPUT_DIR` redirect the cache and output (defaults unchanged).
- `FDTDSolver.solve_section_multi_length(excite_bands=[...])`: excite only those (1-based) bands,
  so a many-mode phase-fit calibration can be split across jobs; in the cache key only when set.

### Deprecated

- `HybridSolver(calibrate_body_neff=...)` and the `calibrate_body_neff` property setter: use
  `calibration_target="fdtd"` (True) / `"none"` (False). Both emit a `DeprecationWarning`; the
  mapping, the conflict check against `calibration_target` and the (silent) getter are
  unchanged, and the cache fingerprint keeps its `calibrate_body_neff` field and values, so
  existing caches still hit. The alias will be removed in a future release. Examples, docs and
  docstrings now use `calibration_target`, and the docstrings carry the corrected account of the
  β gap: uncalibrated MPB reads 0.12-0.24 rad/µm low against a converged reference (no subpixel
  averaging, #39), while the FDTD grid at 40 px/µm reads +0.02-0.07 rad/µm high.

### Fixed

- Backward mode reads near cutoff: when the reversed-k eigensolve finds no mode, meep returns an
  amplitude of exactly 0, which the fixed backward read (6c40078) passed on as "no power" (seen on
  the 2x2 MMI calibration, mode 7 at the 4 longest of 11 wavelengths). Such reads are now NaN
  with a warning naming the band and wavelengths. `section_mode_beta_details` excludes NaN cells
  per mode (`BetaCalibration.excluded`), fills them with the seed plus the mode's interpolated
  FDTD excess, and falls back to the seed for a mode with fewer than 2 valid wavelengths
  (`BetaCalibration.seed_fallback_modes`). `HybridSolver` reports NaN section entries and
  cascades them as 0; the 2x2 MMI output is unchanged (that mode carries no power).
- Example outputs computed before the grid-aligned backward-read fix (6c40078, 2026-10-30) are
  biased wherever a backward read landed on a grid line and should be regenerated. Worst case
  found: the 1x2 MMI hybrid output sections, off by up to 0.115 in |T| and 1.3 rad in phase
  (sum |T|^2 0.957 -> 0.993 at band centre). The 2x2 MMI hybrid moved by <= 0.0033 in T.
- Cache keys: solver parameters below 1e-6 are fingerprinted to 12 significant figures instead of
  9 decimals, so `decay_tol=1e-11` and `1e-12` no longer share a cache entry (both rounded to
  0.0). Other floats round as before. Shipped cache entries written with `decay_tol < 5e-10`
  stored 0.0; `python -m beef.cache.migrate SAVE_DIR --decay-tol 1e-11` rewrites them under the
  new keys (originals kept). The 19 forward-read FDTD entries of `example_sim_cache/` are
  migrated. The 15 entries with a backward mode read were computed with the pre-fix
  (grid-aligned undercount) read and are migrated only with `--include-backward`.

- `LumericalFDTDSolver(port_z_window=(z_min, z_max))`: 3-D port planes, mode sources and native
  ports over that z range only (default: the full `sim_height`), so a stack with a Si handle in the
  region (a grating coupler over its BOX) keeps the handle's substrate modes out of the ports.
- Full permittivity tensors for rotated crystals (BEEF #30): `CrystalCore(kinds, rotation)` and
  `lithium_niobate_tensor(cut, propagation_angle_deg)` (e.g. x-cut LN propagating at φ from
  crystal y; `.rotated(axis, deg)` tilts the c axis) as `MaterialStack` / `RibStack` `core_kind`,
  giving a device-frame `FullEps` (ε = R diag(ε₁, ε₂, ε₃) Rᵀ). MEEP draws it with
  `epsilon_offdiag`, Lumerical FDTD as a diagonal material plus a `matrix transform` grid
  attribute, FDTDX as a 9-component material (mode solves through tidy3d-extras' tensorial
  solver), Tidy3D as `td.FullyAnisotropicMedium`. meow EME and Lumerical EME refuse (meow's mode
  backend has no off-diagonal permittivity), as do dispersion, FDTDX subpixel smoothing and mirror
  symmetries / parities the tensor breaks. An orientation that is diagonal in the device frame
  reduces to the three-kind (#29) stack exactly (media and cache keys); full tensors key on their
  principal kinds and rotation. `scripts/tensor_check.py` validates TE / TM n_eff vs φ (tidy3d
  tensorial eigensolve reference; MEEP, FDTDX, Lumerical phase slopes).
- Diagonally anisotropic cores in layered stacks and angled walls (BEEF #29 follow-up): a
  `RibStack` with `core_kind` as three kinds (e.g. the x-cut LNOI rib,
  `RibStack(core_kind=lithium_niobate_axes("x", "y"))`) gives its slab and ridges a
  `DiagEps` in the layer table, drawn by MEEP (`epsilon_diag`), Lumerical FDTD (diagonal (n,k)
  material, also z-slice walls), FDTDX (layer and angled-wall slice materials with an
  (eps_x, eps_y, eps_z) permittivity; FDTDX angled plain strips too) and meow EME (tidy3d modes).
  `Tidy3DFDTDSolver` takes anisotropic cores (plain or layered) as `td.AnisotropicMedium`
  (non-dispersive). Isotropic cache keys are unchanged; an anisotropic rib's key records the
  three kinds. `scripts/anisotropy_check.py --rib` compares TE / TM of the rib (vertical and 65
  deg walls) across solvers, selecting modes by polarization. FDTDX's layered cache key no longer
  raises on angled-wall slices.
- Slanted and blazed wall profiles (BEEF #28): `beef.WallProfile` (`slanted`, `blazed`,
  `from_wall_angles`, `symmetric`) adds a lean (shear along a device-frame direction) to the
  symmetric sidewall etch, passed as `MaterialStack(wall_profile=...)` / `RibStack(wall_profile=...)`
  or per layered-stack extrusion. The drawn polygon stays the outline at `reference_plane` (the
  constructors default to the top-face mask). MEEP (with `eps_averaging=False`: its averaging of
  stacked slices read n_eff up to 0.026 high), FDTDX and Lumerical (FDTD, EME, FDE) draw a lean as
  z slices, Tidy3D as one exact sheared `TriangleMesh` per outline, meow EME cross-sections as
  exact parallelograms / trapezoids; 2-D runs, `geometry_mode="materialgrid"`, mirror symmetries
  the lean breaks, Tidy3D outlines with holes and meow cuts through a moving corner raise. Without a lean, geometry and cache keys are unchanged;
  a lean adds `wall_lean`, `lean_direction` and `wall_profile` to the stack key (and
  `wall_lean_geometry` to the Lumerical / Tidy3D version keys). PACE (0.5 x 0.22 um Si strip,
  1.55 um): a 70 deg blazed strip raises n_eff by 0.0558-0.0581 in Lumerical and FDTDX FDTD at
  res 40 against meow's exact 0.0562; a 15 deg lean along x leaves Lumerical's and FDTDX's n_eff
  unchanged to all digits. `scripts/slanted_wall_check.py`
  compares the engines on a leaning strip.
- `beef.solvers.lumerical_jobs.run_concurrent`: independent Lumerical calls (sections, calibration
  lengths, bands) at most `max_concurrent` at a time, one session and engine each, with retries on
  license errors (BEEF #35). PACE: 8 small 3-D sections in 66 s at 8 x 3 threads against 128 s one
  by one, |dT| < 1e-7; each engine holds one solve seat, a user's sessions on a host share one GUI
  seat. `LumericalFDTDSolver` options `keep_fsp_subdirs`, `export_data` ("ports", "fields",
  "index") and `export_format` ("npz" / "mat") keep projects and monitor data, outside the cache key.
- Sources for Lumerical FDTD (BEEF #34): solver-neutral `GaussianBeam` (angled fibre beam:
  waist, tilt, polarization, height, injection axis), `DipoleSource` and `TFSFSource`, run by
  `LumericalFDTDSolver.solve_source` (mode-expansion coupling efficiency into the output guides,
  full-plane power monitors, source power, dipole Purcell factor; every source field in the cache
  key). `scripts/lumerical_gaussian_check.py`: free-space power within 0.03% of the source power,
  a 14-period full-etch grating coupler 0.126 into the guide (TE, 10 deg) with the power
  balance closed to 0.7%.
- `LumericalFDTDSolver` supports planar FDTD, MODE varFDTD, and local mesh override boxes.
- `Tidy3DFDTDSolver`: dispersive core, cladding, and layered materials via passive
  pole-residue fits, and planar x-y FDTD with z-invariant mode ports and fields.
- `Tidy3DFDTDSolver`: y-normal `PortSpec` ports (`axis="y"` with `y0` / `y1`, e.g. ring couplers and
  bends; a 5 um 90-deg bend gives |T|^2 0.995, as Lumerical), symmetry planes (`y_symmetry` /
  `z_symmetry`: "anti-symmetric" = PEC, "symmetric" = PMC; a strip with y anti-symmetric reproduces
  the full domain to 5 digits at half the cost) and `mode_subpixel` (opt-in subpixel averaging in
  the local mode solver of the mode methods; needs tidy3d-extras; tidy3d's `use_local_subpixel` is
  now set explicitly both ways, so results no longer depend on whether tidy3d-extras is installed).
- `scripts/subpixel_vs_meep.py --solver tidy3d` (`--smooth on|off`).
- `Tidy3DFDTDSolver`: `solve_section_multi_length` (several measure planes, one server run per
  excited mode), `section_mode_beta` / `section_mode_beta_details` (beta calibration from the
  merged run, FDTDX's routine as for Lumerical) and `solve_reflection` (one monitor, both
  directions). Hybrid FDTD/EME chains run with Tidy3D sections: 2x2 MMI hybrid, res 20-40, within
  3e-4 of Lumerical sections and 0.004 of MEEP at res 40 (0.075 FlexCredits per resolution).
  Straight strip |r|^2 <= 1e-8. `scripts/fdtdx_vs_meep.py --solver tidy3d` runs the hybrid chain.
- `Tidy3DFDTDSolver`: Flexcompute Tidy3D as a fourth FDTD backend (cloud, the user's own tidy3d
  account; BEEF never stores the API key). `solve` (full device) and `solve_section` (x-normal
  ports, `PortSpec` apertures, the result cache), uniform or auto grid, subpixel on/off,
  `section_mode_neff` / `section_mode_fields` from tidy3d's local mode solver. Every run is
  cost-estimated before it starts and refused above `max_credits_per_run`; estimated and billed
  FlexCredits are kept in `.tasks`. `check_tidy3d()` reports the setup and credit balance.
  `make_fdtd_solver("tidy3d")`, install extra `beef[tidy3d]`. Validated: straight strip |T|
  0.9997-1.0002 both ways, phase +beta L; 2x2 MMI res 20-50 vs MEEP (res 30: per-port T 0.006,
  split 0.0025, phase 0.3 deg; res 50: 0.002, 0.0016, 0.2 deg), 0.04-0.8 FlexCredits per run.
- `scripts/fdtdx_vs_meep.py --solver tidy3d` (`--max-credits`, `--source-num-freqs`).
- `EMESolver(mode_solver="lumerical")`: meow EME (S-matrices, cascades, length sweeps) with the
  cross-section modes from Lumerical MODE's FDE solver, as `"meep"` / `"tidy3d"` give them from MPB /
  tidy3d. One MODE session (license seat) per solver, opened on first use, released by `close()`
  or at exit; under MPI only rank 0 solves and broadcasts. `lumerical_options` (install, license,
  hide); neither reaches the cache. Validated (PACE, 2025 R1): strip n_eff within 0.003 of the
  tidy3d backend, overlaps 0.995; 2x2 MMI body S within 0.0014, length sweep within 0.0017.

### Fixed

- `LumericalFDTDSolver.solve_native_ports`: its cache config no longer includes per-user settings
  (license server, `keep_fsp`, threads); existing native-port cache entries miss once. Concurrent
  sessions restore the user's resource settings once, after the last one closes; a relative
  `keep_fsp` now resolves before the engine changes directory.
- Lumerical FDTD and EME join abutting angled-wall outlines before applying the sidewall offset.
  Cached results for angled walls are invalidated.
- `Tidy3DFDTDSolver` joins same-layer outlines before extruding angled sidewalls, avoiding trenches
  at taper, access guide, and body joins. Existing angled-wall cache entries are invalidated.
- `LumericalFDTDSolver` / `Tidy3DFDTDSolver` mode methods (`section_mode_neff` / `_fields`) next to a
  taper: the section was drawn ~1.5 um past its ends, into the taper, which raised "Cut/stub ...
  falls strictly inside a taper band", so a hybrid chain's mode-correspondence check at the EME
  body interfaces was skipped (with a warning; the S-matrices were unaffected). The mode methods
  now cut the section exactly at its ends and extrude the end cross-sections (`_cut_polygons`).
- meow 0.15's Lumerical mode backend cannot run: `CrossSection.from_cell` never sets `_cell`
  (pydantic v2 drops private keyword arguments) and `bend_radius is None` rejects every mesh
  (`Mesh2D` stores NaN). BEEF uses its own copy with both fixed (`beef/solvers/_meow_lumerical.py`)
  and sets `_cell` on the cross-sections it builds.
- `load_lumapi` registers the module as `lumapi`, so code doing `from lumapi import ...` (meow)
  finds it.

- `LumericalEMESolver`: an EME body next to tapers (e.g. a 2x2 MMI body in a hybrid chain)
  failed with "Cut/stub ... falls strictly inside a taper band": the geometry was drawn with
  the FDTD solver's helper, which extends ~1.5 um of real geometry past the section (FDTD pad
  + PML). The EME body is now cut exactly at its ends and the end cross-sections are extruded
  `END_EXTRUSION` (0.5 um) outward. 2x2 MMI hybrid at res 30 (Lumerical FDTD sections, PACE):
  the Lumerical EME body matches the meow body to 4e-4.
- `LumericalFDTDSolver` / `LumericalEMESolver`: a second scene in the same session (a section
  with more than one excited mode, an adjoint run) failed with "The material name, beef_n0,
  already exists": `deleteall()` keeps the material database, so existing `beef_n*`
  materials are now replaced.
- `LumericalFDTDSolver`: mode coefficients are power-normalized. Lumerical's expansion
  amplitudes `a` / `b` are relative to the source mode's normalization, so a measure plane
  whose modes differ from the source mode (e.g. a 2x2 MMI taper section: 0.45 um input mode,
  2.8 um body modes) came out x0.466 low on every mode. Each coefficient is now rescaled by
  sqrt(N / sourcepower) (`N`: the result's mode power for unit amplitude; the result's own `P`
  is the net monitor power and must not be used), keeping its phase; cache keys change
  accordingly. Straight guides and single-mode ports were unaffected.
- `LumericalFDTDSolver`: the source band is the requested band widened to at least 10% of the
  centre frequency (monitors still sample the requested wavelengths), so the pulse is as short
  as the run-time estimate assumes.

### Added

- `LumericalFDTDSolver(y_symmetry=..., z_symmetry=...)`: symmetric / anti-symmetric
  boundaries that halve the domain for mirror-symmetric devices (TE: y anti-symmetric,
  z symmetric). On a 6 um strip at res 30 the FDTD grid goes 272x152x92 -> 272x77x47 and
  the engine time 8.95 s -> 4.48 s, with T unchanged.
- Angled sidewalls (#21): `MaterialStack(sidewall_angle=..., reference_plane=...)` in every
  solver (MEEP and Tidy3D natively, meow EME as exact trapezoids, FDTDX and Lumerical as z
  slices). Touching same-layer MEEP prisms are joined before tilting (#45).
  `scripts/angled_strip_convergence.py` compares the engines' n_eff with resolution (#27).
- Lithium niobate (#43): congruent LiNbO3 Sellmeier kinds `"ln_e"` / `"ln_o"` (Zelmon) and the
  `TFLN_600` stack. `RibStack` (partially etched film under a separate cover) and the `LNOI_RIB`
  stack, drawn through the layered-stack protocol by every solver; MEEP draws stacks that set
  `meep_layers = True` (#51).
- Diagonally anisotropic cores (#29): `core_kind` as three kinds (device x, y, z),
  `lithium_niobate_axes(cut, propagation)`, in meow EME (tidy3d modes), MEEP, Lumerical FDTD,
  FDTDX (not with `subpixel_smoothing`) and Tidy3D (#53).
- `FDTDXSolver` angled walls: every wall-slice face is aligned to a z grid line, and
  `z_align_faces` defaults to None (on for angled walls). Lines between aligned faces are
  spread evenly, so each layer has equal cells (#44).
- `LumericalFDTDSolver`:
  - PML profile and layer count (`pml_profile`, `pml_layers`) and metal / periodic / Bloch y
    and z boundaries (`y_boundary`, `z_boundary`, `bloch_k`) (#34);
  - auto-mesh `mesh_min_step` / `mesh_grading`, `mesh_refinement` variants, `mesh_info()`, and
    Lumerical database materials with fit controls (`lumerical_materials`, `material_fit`)
    (#33);
  - `solve_native_ports`: the fundamental-mode S-matrix from Lumerical port objects, one
    engine run per input port (#34);
  - MPI engine runs (`mpi_processes`, `mpi_launcher`, `mpi_engine`) (#35);
  - `mode_polarization="te"` / `"tm"`: fundamental TE / TM ports (e.g. x-cut LiNbO3, whose
    highest-index mode is TM-like).

  Each new option enters the cache key only when set.
- `scripts/lumerical_release_check.sh` and `lumerical_release_summary.py` (Lumerical vs MEEP
  release check, #40/#41); `scripts/lumerical_ring_convergence.py` (high-Q ring run-time
  convergence, #32).

### Changed

- `EMESolver(mode_solver="auto")` in a `HybridSolver` follows the chain's FDTD engine:
  Lumerical chains now get Lumerical FDE modes (were Tidy3D); a chain mixing FDTD engines with
  an `"auto"` section now raises (was: MEEP if any MEEP section). MEEP and stand-alone
  behaviour unchanged apart from the averaged-MPB default above.
- `EMESolver(mode_solver=...)` defaults to `"auto"` (#39): meow's tidy3d mode solver for a
  stand-alone EME, MPB (`"meep"`) once a `HybridSolver` puts the solver next to MEEP FDTD
  sections. MPB as `compute_modes_meep` calls it reads TE0 n_eff about 0.04 low at res 40 on
  220 nm SOI, while tidy3d is within about 0.004 of Lumerical FDE.

## [0.3.0] — 2026-12-03

Ansys Lumerical as a third FDTD backend (alongside MEEP and FDTDX) and an EME backend,
validated on Lumerical 2025 R1 (Windows GPU and CPU engine; the Linux engine route on PACE).

### Added

- `LumericalFDTDSolver`: Ansys Lumerical FDTD through `lumapi`, on CPU or GPU
  (`backend="cpu" | "gpu"`). The same interface as `FDTDSolver` / `FDTDXSolver`:
  - `solve` (full device from one input port, ports from `output_monitor_centers`);
  - `solve_section` with the shared section layout and `PortSpec` apertures, including
    y-normal ports (`axis="y"`, `y0` / `y1`; a 5 um ring bend gives |T|^2 0.995-0.999 both
    ways, reciprocal to 3e-3);
  - `solve_section_multi_length` (one merged run) and `section_mode_beta` (equal to the
    measured phase slope), so `HybridSolver(calibrate_body_neff=True)` works;
  - `section_mode_neff` / `section_mode_fields` (Lumerical's mode solver through the FDTD
    mode source; no MODE license) and `solve_reflection`;
  - frozen or dispersive materials (sampled over the band, fitted by Lumerical), plain and
    layered stacks, uniform or auto mesh, conformal or staircase edges, the result cache;
  - `run_mode`: the API, or the FDTD engine as a subprocess (the default on Linux and for
    CPU on Windows, where API-started runs do not run).
- `LumericalEMESolver`: Lumerical MODE EME sections with `EMESolver`'s `solve_section`
  contract (one run per wavelength, uniform or CVCS cells, `neff_override`), and
  `section_mode_neff` / `section_mode_fields` from MODE's FDE solver for `HybridSolver`'s
  mode-correspondence check (matching the FDTD modes to 4e-4 in n_eff).
- Each user's own Lumerical license: nothing license-related is stored, and cache configs
  keep the license and install paths out, so cached results can be shared.
- `make_fdtd_solver(kind, ...)`: builds the MEEP, FDTDX or Lumerical FDTD solver from the
  settings they share, so scripts and hybrid models switch solver by name.
- Example `examples/solver_comparison/python/mmi_1x2_hybrid_solvers.py`: the 1x2 MMI hybrid
  with any FDTD solver, plus an overlay of the results.
- Docs: `docs/lumerical.md` (install, license, settings, 2025 R1 notes, validation).

### Notes on Lumerical 2025 R1 (handled in the solvers)

- "express mode" is obsolete: the CPU / GPU device is set on the resource manager and the
  user's previous setting is restored afterwards.
- A script-added mode source overrides the global source band unless told not to; the
  mode source has "selected mode number" (singular), expansion monitors the plural.
- An unsaved MODE project opens a save dialog on run, even hidden; the EME "user s matrix"
  kept only mode 1 (the internal S-matrix is read instead).
- `QT_QPA_PLATFORM=offscreen` breaks lumapi on Windows; it is set only on headless Linux.
- "maximum mesh step" shrinks the cell for spans that are not whole cells, and monitors
  half-way between mesh lines snap either way: regions are sized and padded in whole
  cells, and `section_mode_beta` uses whole-cell lengths.
- Single-mode measure windows use the launch-window rule (a window as narrow as the
  waveguide squeezed the port mode).

## [0.2.1] — 2026-12-03

### Added

- The full-device FDTD example of the 4×4 MMI 90° hybrid
  (`examples/mmi_4x4_90hybrid/python/mmi_4x4_90hybrid_fdtd.py` and notebook) is
  back, defaulting to the 40 µm multimode section the paper uses for the
  full-device FDTD vs hybrid check (Fig. 5h–j).
- CI: a strict documentation build, and the fast `FDTDXSolver` tests on CPU.

### Fixed

- The `[fdtdx]` extra pins `tidy3d<2.13`: fdtdx 0.6.3's mode solver fails with
  tidy3d 2.13 ("A mode-solver material array must be 2D isotropic data ...").

## [0.2.0] — 2026-12-03

### Added

- `FDTDXSolver`: an FDTDX (JAX) alternative to the MEEP `FDTDSolver` that runs on
  CPU, GPU or TPU. It implements the methods `HybridSolver` uses (`solve_section`,
  `solve_section_multi_length`, `section_mode_beta`, `section_mode_neff`,
  `section_mode_fields`, `solve_reflection`), the result cache, dispersive
  (single-Lorentzian) materials, subpixel smoothing and layered material stacks
  (`fdtdx_layers`). Install with `pip install ".[fdtdx]"`; see the FDTDX page of
  the documentation.
- `FDTDXSolver`: `PortSpec` excite / measure apertures, and `measure_ports` for
  several output windows in one simulation.
- `FDTDXSolver(z_align_faces=True)`: layer-aligned z grid, so every layer face is
  a grid line at any resolution.
- `FDTDSolver.build_section` / `SectionBuild` and
  `HybridSolver.section_length_sweep`, the hooks differentiable (topology
  optimization) sections build on.
- `FDTDSolver(eig_parity=...)`: mode parity for sources, coefficients and mode
  solves.
- `GdsGeometry(x_padding=...)`: bare cladding past the drawn polygons.
- Documentation site (MkDocs Material, API reference from the docstrings).

### Fixed

- FDTD: backward mode amplitudes on grid-aligned monitor planes were
  undercounted; they are now read as forward amplitudes along -axis.
- Cache: `save_run` is atomic (result first, config last); an unreadable
  `config.json` is a cache miss.
- Cache: the lookup hit is decided collectively across meep ranks, which fixes a
  save / lookup deadlock in multi-rank runs.

## [0.1.0] — 2026-11-03

Initial public release, accompanying the BEEF paper in Computer Physics
Communications.

### Added

- `HybridSolver`: a generic N-section FDTD/EME cascade (any solver type, any
  order, any count ≥ 2) with reciprocity-based excitation, mirror-symmetry
  reuse (`MirrorSpec`, `mirror_pairs`) and FDTD-calibrated body propagation
  constants (`calibrate_body_neff`).
- `FDTDSolver` (meep, 2-D or 3-D) and `EMESolver` (meow), including section
  solves, length sweeps and reflection solves.
- Geometry: `MMI` (N×M, per-port `MMIPort` tapers), `DirectionalCoupler`,
  `UniformCrossSection`, ring-resonator sections and GDS import, all sharing
  the `section_prisms`/`section_gds`/`width_at`/`center_at` interface.
- Materials: `MaterialStack` with dispersive Si/SiO2, and the `SOI_160`/`SOI_220`
  stacks.
- `SMatrix` results with transmission, insertion loss, imbalance, CMRR and
  phase metrics, plus Redheffer-star S-matrix composition in `beef.network`.
- `beef.mode_identity`: field-overlap mode correspondence across FDTD/EME joins.
- A content-addressed simulation cache, shipped as `example_sim_cache/` so the
  examples reproduce without re-running FDTD.
- Examples with scripts and matching notebooks: 1×2, 1×4, 2×2 and tapered 2×2
  MMIs, a 4×4 MMI 90° optical hybrid, a directional coupler, a high-contrast
  grating mirror and Fabry–Perot cavity, and a ring resonator.
