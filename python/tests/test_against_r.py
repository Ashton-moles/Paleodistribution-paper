"""Cross-language validation: the Python port must reproduce the R reference values to ~1e-10 relative error,
and satisfy basic physical sanity checks."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import metabolic_index as mi  # noqa: E402

GOLDEN = pd.read_csv(Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "golden_phi.csv")


def _close(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-9, atol=0)


def test_theta_matches_r():
    _close(mi.theta(GOLDEN.S, GOLDEN.t, GOLDEN.p_bar), GOLDEN.theta_C)


def test_pO2_uatm_matches_r():
    _close(mi.pO2_uatm(GOLDEN.O2_mol_kg, GOLDEN.t, GOLDEN.S, GOLDEN.p_bar), GOLDEN.pO2_uatm)


def test_pO2_matm_matches_r():
    _close(mi.pO2_matm(GOLDEN.O2_mol_kg, GOLDEN.t, GOLDEN.S, GOLDEN.p_bar), GOLDEN.pO2_matm)


def test_phi_matches_r():
    pO2 = mi.pO2_matm(GOLDEN.O2_mol_kg, GOLDEN.t, GOLDEN.S, GOLDEN.p_bar)
    _close(mi.metabolic_index(GOLDEN.Ao, pO2, GOLDEN.Eo, GOLDEN.t, GOLDEN.t_ref), GOLDEN.phi)


def test_air_saturated_surface_water_is_near_200_matm():
    o2 = mi.o2_saturation(35, 15) / 1e6
    assert 190 < float(mi.pO2_matm(o2, 15, 35, 0.0)) < 215


def test_phi_falls_with_warming_and_deoxygenation():
    base = mi.metabolic_index(40, 200, 0.6, 15, 15)
    assert mi.metabolic_index(40, 200, 0.6, 25, 15) < base
    np.testing.assert_allclose(mi.metabolic_index(40, 100, 0.6, 15, 15), base / 2)
