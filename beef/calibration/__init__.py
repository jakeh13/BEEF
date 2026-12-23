# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Georgia Tech Research Corporation
"""Per-platform calibration of the FDTD grid error against a reference mode solver."""
from .platform import (
    PARAMETERS,
    PlatformCorrection,
    CrossSectionData,
    Target,
    PerturbedStack,
    width_biased,
    offset_polygon,
    reference_modes,
    reference_jacobian,
    mode_targets,
    fit_platform_correction,
    fit_constrained_correction,
    differential_targets,
    differential_tolerance,
    is_plausible,
    PLAUSIBLE_SCALE,
    held_out_report,
    predict_fdtd_beta,
    refine_with_fdtd,
    group_index,
    stub_phase,
)

__all__ = [
    "PARAMETERS", "PlatformCorrection", "CrossSectionData", "Target", "PerturbedStack",
    "width_biased", "offset_polygon", "reference_modes", "reference_jacobian", "mode_targets",
    "fit_platform_correction", "fit_constrained_correction", "differential_targets",
    "differential_tolerance", "is_plausible", "PLAUSIBLE_SCALE", "held_out_report", "predict_fdtd_beta", "refine_with_fdtd",
    "group_index", "stub_phase",
]
