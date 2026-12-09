"""Thin-film lithium niobate entries (Zelmon 1997) and the TFLN_600 preset."""
import numpy as np
import pytest

from beef import TFLN_600, MaterialStack
from beef.materials.stack import sellmeier_index


@pytest.mark.parametrize("kind, n_1550", [("ln_e", 2.1376), ("ln_o", 2.2111)])
def test_lithium_niobate_index(kind, n_1550):
    assert float(sellmeier_index(kind, 1.55)) == pytest.approx(n_1550, abs=2e-4)
    n = sellmeier_index(kind, np.linspace(1.3, 1.7, 5))
    assert np.all(np.diff(n) < 0)                      # normal dispersion in the telecom bands


def test_tfln_600_preset():
    assert TFLN_600.wg_height == pytest.approx(0.60) and TFLN_600.core_kind == "ln_e"
    assert TFLN_600.si_index(1.55) == pytest.approx(2.1376, abs=2e-4)   # "core" index accessor
    angled = MaterialStack(wg_height=0.6, sz=3.0, core_kind="ln_e", sidewall_angle=65.0,
                           reference_plane="top", dispersive=False)
    assert angled.has_slanted_walls()
