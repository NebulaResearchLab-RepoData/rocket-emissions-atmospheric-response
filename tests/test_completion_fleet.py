"""Verify that the modern experiments change the intended controls."""

import numpy as np
import pandas as pd
import pytest

from cas590_atmosphere import fleet_inventory as fleet


def test_fleet_contrasts_hold_count_and_propellant_separately():
    """Matched count and matched propellant leave different degrees of freedom."""
    catalog = pd.DataFrame({
        "dominant_fuel": ["kerosene", "methane", "hydrogen"],
        "solid_participation": [False, False, True],
        "starship_test_flight": [False, True, False],
        "modeled_propellant_use_kg": [100.0, 500.0, 200.0],
    }, index=pd.Index(["k", "m", "s"], name="launch_tag"))
    weights = fleet.build_weights(catalog)
    np.testing.assert_array_equal(weights.loc["double_cadence"], 2 * weights.loc["baseline"])
    assert weights.loc["more_methane_heavy_lift", "m"] == 4
    assert weights.loc["more_solid_assisted", "s"] == 2
    assert weights.loc["mixed_matched_count"].sum() == pytest.approx(weights.loc["baseline"].sum())
    assert weights.loc["mixed_matched_count", "k"] == pytest.approx(0.9)
    assert weights.loc["mixed_matched_count", "m"] == pytest.approx(1.1)
    weighted_propellant = weights @ catalog["modeled_propellant_use_kg"]
    assert weighted_propellant["mixed_matched_propellant"] == pytest.approx(weighted_propellant["baseline"])
    assert weighted_propellant["mixed_matched_count"] > weighted_propellant["baseline"]
    # Lexicon: equal count does not imply equal fuel use when the substituted profiles differ in size.


def test_per_fuel_intensity_matches_reported_denominator():
    """Mass from reporting launches must not be divided by fuel from nonreporting launches."""
    launches = pd.DataFrame({"vehicle": ["v", "v"], "modeled_propellant_use_kg": [50, 1000]}, index=["a", "b"])
    masses = pd.DataFrame({"BC": [5.0, np.nan], "elemental_Cl": [np.nan, np.nan]}, index=launches.index)
    result = fleet.grouped_comparison(launches, masses, "vehicle").set_index("species")
    assert result.loc["BC", "reported_g_per_kg_modeled_propellant"] == 100
    assert result.loc["BC", "coverage_fraction"] == 0.5
    assert pd.isna(result.loc["elemental_Cl", "reported_mass_kg"])
    # Lexicon: the unknown launch has no BC number to pair with its fuel.
