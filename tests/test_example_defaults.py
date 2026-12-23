"""Calibration defaults of the paper's directional-coupler and HCG Fabry-Perot examples
(reviewer comment 2): calibration_target "mode_solver" + stub correction by default, the
FDTD-calibrated and uncalibrated methods as comparison variants in their own folders.

The examples run FDTD at import, so only their configuration statements are executed
here (picked out of the module AST); the stub composition they use is checked on a
synthetic coupler."""
import ast
import os

import numpy as np
import pytest

from beef.calibration import stub_phase

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DC = os.path.join(ROOT, "examples", "directional_coupler", "python",
                  "directional_coupler_soi160_hybrid.py")
FP = os.path.join(ROOT, "examples", "high_contrast_grating_fabry_perot", "python",
                  "hcg_fabry_perot_hybrid.py")
CONFIG_NAMES = {"CAL_TARGET", "_CAL_DEFAULT", "REF_RES", "CALIBRATE_BODY", "CALIBRATE_ARM",
                "_mc_env", "MATERIAL_CORRECTION"}


def _is_config(node, src):
    text = ast.get_source_segment(src, node) or ""
    if isinstance(node, ast.Assign):
        return any(isinstance(t, ast.Name) and t.id in CONFIG_NAMES for t in node.targets)
    if isinstance(node, ast.AugAssign):
        return isinstance(node.target, ast.Name) and node.target.id == "output_dir"
    if isinstance(node, ast.If):
        # top-level ifs that only validate the target or suffix the output folder
        return ("CAL_TARGET" in text or "CALIBRATE_" in text
                or "MATERIAL_CORRECTION" in text) and all(
            isinstance(b, (ast.Raise, ast.AugAssign)) for b in node.body) and not node.orelse
    return False


def resolve(path, env):
    """(CAL_TARGET, output folder suffix) the example would use under `env`."""
    src = open(path).read()
    nodes = [n for n in ast.parse(src).body if _is_config(n, src)]
    assert any(isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "CAL_TARGET"
                                                 for t in n.targets) for n in nodes)
    ns = {"os": os, "output_dir": "BASE"}
    old = dict(os.environ)
    try:
        for k in list(os.environ):
            if k.startswith(("DC160_", "HCGFP_")):
                del os.environ[k]
        os.environ.update(env)
        for n in nodes:
            exec(compile(ast.Module([n], []), path, "exec"), ns)
    finally:
        os.environ.clear()
        os.environ.update(old)
    return ns["CAL_TARGET"], ns["output_dir"][len("BASE"):]


class TestDirectionalCouplerDefaults:
    def test_default_is_mode_solver_in_the_unsuffixed_folder(self):
        assert resolve(DC, {}) == ("mode_solver", "")

    @pytest.mark.parametrize("target, suffix", [("fdtd", "_fdtd_cal"), ("none", "_uncalibrated")])
    def test_comparison_variants_get_their_own_folder(self, target, suffix):
        assert resolve(DC, {"DC160_CAL_TARGET": target}) == (target, suffix)

    def test_bad_target_raises(self):
        with pytest.raises(SystemExit):
            resolve(DC, {"DC160_CAL_TARGET": "meep"})


class TestFabryPerotDefaults:
    def test_default_is_mode_solver_in_the_unsuffixed_folder(self):
        assert resolve(FP, {}) == ("mode_solver", "")

    def test_fdtd_calibrated_variant(self):
        assert resolve(FP, {"HCGFP_CAL_TARGET": "fdtd"}) == ("fdtd", "_fdtd_cal")

    @pytest.mark.parametrize("env, suffix", [
        ({"HCGFP_CALIBRATE_ARM": "0"}, "_uncalibrated_arm"),
        ({"HCGFP_CALIBRATE_ARM": "0", "HCGFP_CALIBRATE_BODY": "0"},
         "_uncalibrated_arm_uncalibrated_body"),
    ])
    def test_uncalibrated_variants_keep_their_folders(self, env, suffix):
        # the folders the manuscript's Fig. 5/6 scripts read for the uncalibrated curves
        assert resolve(FP, env) == ("fdtd", suffix)

    def test_material_correction_env_gets_its_own_folder(self):
        assert resolve(FP, {"HCGFP_MATERIAL_CORRECTION": "dn_core=-0.001:dn_clad=-0.003"}) \
            == ("mode_solver", "_retune")

    def test_mode_solver_without_calibrations_raises(self):
        with pytest.raises(ValueError, match="mode_solver needs"):
            resolve(FP, {"HCGFP_CAL_TARGET": "mode_solver", "HCGFP_CALIBRATE_ARM": "0"})


@pytest.mark.parametrize("s", [0.1, 0.25, 0.75])
def test_dc_stub_composition_is_cut_invariant(s):
    """The examples' composition: input S-bend section ending in s um of body cross-section
    (FDTD beta), body of L - 2s on the reference beta, output = input^T. After the stub
    correction the coupler equals the all-reference coupler for every cut s."""
    rng = np.random.default_rng(0)
    n_wl, L = 4, 3.0
    b_ref = np.array([[8.84, 8.74]] * n_wl) + rng.normal(0, 1e-3, (n_wl, 2))
    b_fdtd = b_ref + np.array([0.0086, 0.0085])              # absolute grid error
    bend = (rng.normal(size=(n_wl, 2, 1)) + 1j * rng.normal(size=(n_wl, 2, 1))) * 0.5

    def coupler(beta_stub, beta_body, s, correct):
        M_in = bend * np.exp(1j * beta_stub * s)[:, :, None]
        if correct:
            M_in = M_in * stub_phase(beta_body, beta_stub, s)[:, :, None]
        body = np.exp(1j * beta_body * (L - 2 * s))
        return np.einsum("wm,wm->w", M_in[:, :, 0] * body, M_in[:, :, 0])

    exact = coupler(b_ref, b_ref, 0.0, False)
    assert np.allclose(coupler(b_fdtd, b_ref, s, True), exact, atol=1e-12)
    assert not np.allclose(coupler(b_fdtd, b_ref, s, False), exact, atol=1e-4)
