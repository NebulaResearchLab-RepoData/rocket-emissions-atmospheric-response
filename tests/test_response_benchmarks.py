"""Verify that the benchmark keeps model evidence separate from fleet inventories."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from cas590_atmosphere import response_benchmarks as rb
from cas590_atmosphere.scenarios import LaunchScenarioSpec


def test_published_changes_are_signed_and_preserve_controls_and_intervals():
    table = rb.published_ozone_benchmarks().set_index("benchmark_id")
    assert set(table["doi"]) == {"10.1029/2021JD036373", "10.1038/s41612-025-01098-6", "10.5194/acp-26-3621-2026"}
    assert table.index.is_unique
    maloney = table.loc["maloney_10gg_annual"]
    assert maloney["response_du"] == -3.50
    assert "Fixed SST" in maloney["metric_period"]
    assert "Interactive ocean" in table.loc["maloney_10gg_south pole", "metric_period"]
    assert np.isnan(maloney["ci95_lower_pct"])
    ambitious = table.loc["revell_ambitious_annual"]
    assert ambitious["forcing_clx_gg_yr"] == pytest.approx(10.13)
    assert ambitious["ci95_lower_pct"] < ambitious["response_pct"] < ambitious["ci95_upper_pct"] < 0
    assert table.loc["revell_ambitious_son", "ci95_upper_pct"] > 0
    li = table.loc["li_rocket52_annual"]
    assert li["response_du"] == -0.59
    assert li["response_pct"] == -0.23
    assert "Rocket1" in li["control"]
    # Lexicon: index selects the exact controlled experiment and metric.


def test_chlorine_interpolation_remains_inside_one_experiment_family():
    result = rb.li_reference_sensitivity().set_index("season")
    assert set(result["status"]) == {"reference_only"}
    assert result.loc["annual", "conditional_response_pct"] == pytest.approx(-0.04 - 0.19 * 11 / 42)
    assert result.loc["SON", "conditional_response_pct"] == pytest.approx(-0.20 - 0.94 * 11 / 42)
    assert (result["bracket_low_multiplier"].eq(10) & result["bracket_high_multiplier"].eq(52)).all()
    assert result["published_basis_clx_gg_yr"].eq(10.5).all()
    assert result["additional_relative_to_rocket1_clx_gg_yr"].eq(10.0).all()
    assert rb.li_reference_sensitivity(120).set_index("season").loc["annual", "conditional_response_pct"] == -0.53
    for outside in [9.99, 121, np.nan]:
        with pytest.raises(ValueError, match="inside"):
            rb.li_reference_sensitivity(outside)
    # Lexicon: bracket bounds enclose a target made by scaling the same Brown inventory.


@pytest.fixture
def inventory():
    """Build two launch mixes including one unknown BC mass and one reported zero."""
    data = pd.DataFrame([
        ("baseline", species, 0.0 if species == "Al2O3" else 100.0, 1.0, 223.0, 2e8)
        for species in rb.MODERN_SPECIES
    ] + [
        ("methane", species, None if species == "BC" else 200.0, 0.0 if species == "BC" else 0.8, 223.0, 5e8)
        for species in rb.MODERN_SPECIES
    ], columns=["scenario", "species", "mass_kg", "coverage_fraction", "launch_equivalents", "propellant_kg"])
    # Lexicon: zero is observed/reported here; None retains an unknown mass in the table.
    return data


def test_no_fleet_ozone_is_inferred_from_mass_or_reported_zero(inventory):
    results = rb.assess_scenario_applicability(inventory)
    assert len(results) == 2 * len(rb.MODERN_SPECIES) * len(rb.DOIS)
    assert results["status"].eq("not_estimable").all()
    assert results[["ozone_change_pct", "ozone_change_du"]].isna().all().all()
    methane_bc = results.query("study == @rb.MALONEY and scenario == 'methane' and species == 'BC'").iloc[0]
    assert np.isnan(methane_bc["mass_kg"]) and methane_bc["coverage_fraction"] == 0
    assert methane_bc["baseline_reported_mass_kg"] == 100
    assert "No modern mass" in methane_bc["why_not_estimable"]
    al = results.query("study == @rb.REVELL and scenario == 'baseline' and species == 'Al2O3'").iloc[0]
    assert al["mass_kg"] == 0 and al["forcing_relevance"] == "different_species_definition"
    assert "submicron" in al["published_forcing_basis"]
    # Lexicon: status stays not_estimable even with complete reporting of a numeric mass.


def test_malformed_contract_cannot_be_passed_off_as_completed_inventory(inventory):
    with pytest.raises(ValueError, match="distinct"):
        rb.assess_scenario_applicability(pd.concat([inventory, inventory]))
    with pytest.raises(ValueError, match="five"):
        rb.assess_scenario_applicability(inventory.iloc[:-1])
    with pytest.raises(ValueError, match="between"):
        rb.assess_scenario_applicability(inventory.assign(coverage_fraction=1.1))
    # Lexicon: incomplete coverage is valid; missing scenario/species rows are an incomplete contract.


def test_s4_is_a_mass_comparison_and_legacy_propellant_balances():
    spec = LaunchScenarioSpec("S4_fixture", "10 Gg Equivalent", "", {"Kerosene": 2.0}, 2000.0)
    run = xr.Dataset(
        {"propellant_burned_tons": ("lev", [10000.0, 12000.0]),
         "bc_tons": ("lev", [262.0, 6036.0])},
        coords={"lev": [0, 1], "z_mid_km": ("lev", [14.9, 15.0]),
                "z_lower_km": ("lev", [0.0, 14.95]), "z_upper_km": ("lev", [14.95, 80.581])},
    )
    totals = rb.reconcile_legacy_propellant({"S4_fixture": run}, {"Kerosene": 15000.0}, [spec])
    r = totals.iloc[0]
    assert r["whole_flight_propellant_tons_yr"] == 32000.0
    assert r["in_domain_propellant_tons_yr"] + r["unallocated_propellant_tons_yr"] == 32000.0
    s4 = rb.legacy_s4_mass_comparison(totals).iloc[0]
    assert s4["fixed_ge_15km_bc_gg_yr"] == pytest.approx(6.036)
    assert s4["fraction_of_published_bc_mass"] == pytest.approx(0.6036)
    assert s4["applicability"] == "mass_only"
    # Lexicon: the 15 km centre passes the fixed cut; the 14.9 km centre does not.


def test_pressure_overlap_clips_edge_layers_and_handles_axis_direction():
    centers = xr.DataArray([0.5, 50.0], dims="lev")
    interfaces = np.asarray([0.05, 1.0, 150.0])
    overlap = rb.pressure_overlap_weights(centers, interfaces, 0.1, 100.0)
    np.testing.assert_allclose(overlap, [0.9, 99.0])
    reverse = rb.pressure_overlap_weights(centers[::-1], interfaces[::-1], 0.1, 100.0)
    np.testing.assert_allclose(reverse, [99.0, 0.9])
    assert float(overlap.sum()) == pytest.approx(99.9)
    with pytest.raises(ValueError, match="contained"):
        rb.pressure_overlap_weights(centers, interfaces, 0.1, 200.0)
    # Lexicon: clipped layer thicknesses must sum to the requested pressure range.


def archive_case(level_values):
    """Set up end-labelled monthly records with known pressure interfaces."""
    edges = pd.date_range("2034-01-01", "2035-01-01", freq="MS").to_numpy()
    field = np.broadcast_to(np.broadcast_to(level_values, (12, 2))[:, :, None], (12, 2, 2)).copy()
    ds = xr.Dataset(
        {"T": (("time", "lev", "lat"), field, {"units": "K"}),
         "hyai": ("ilev", [0.00005, 0.001, 0.150]), "hybi": ("ilev", [0.0, 0.0, 0.0]),
         "P0": ((), 100000.0, {"units": "Pa"}),
         "time_bnds": (("time", "nbnd"), np.stack([edges[:-1], edges[1:]], axis=-1))},
        coords={"time": edges[1:], "lev": ("lev", [0.5, 50.0], {"units": "hPa"}),
                "ilev": [0.05, 1.0, 150.0], "lat": [-90.0, 90.0]},
        attrs={"case": "BWma2000"},
    )
    # Lexicon: edges[1:] labels months at their end; time_bnds retains their actual span.
    return ds


def test_archive_scaling_distinguishes_anomaly_and_proportional_contrast():
    control = archive_case([100.0, 200.0])
    reference = archive_case([102.0, 208.0])
    larger = archive_case([108.0, 226.0])
    result = rb.corrected_maloney_scaling({0: control, 10: reference, 30: larger}, ("T",),
                                         start_year=2034, end_year=2034).set_index("bc_injection_gg_yr")
    weighted_reference = (0.9 * 2.0 + 99.0 * 8.0) / 99.9
    assert result.loc[10, "anomaly_from_control"] == pytest.approx(weighted_reference)
    assert result.loc[10, "equal_center_level_anomaly"] == 5.0
    assert result.loc[30, "anomaly_from_control"] == pytest.approx(3 * weighted_reference + 2.0)
    assert result.loc[30, "proportional_from_10gg"] == pytest.approx(3 * weighted_reference)
    assert result.loc[30, "departure_from_proportional"] == pytest.approx(2.0)
    assert result.loc[30, "rms_departure_from_proportional"] == pytest.approx(2.0)
    assert result.loc[30, "inference_status"] == "descriptive_only"
    # Lexicon: expected anomaly scales by 3; the separately measured departure is 2 K.


def test_archive_days_include_december_and_undefined_ratio_is_not_linear():
    control = archive_case([100.0, 200.0])
    reference = archive_case([100.0, 200.0])
    larger = archive_case([[100.0, 200.0]] * 11 + [[112.0, 212.0]])
    result = rb.corrected_maloney_scaling({0: control, 10: reference, 30: larger}, ("T",),
                                         start_year=2034, end_year=2034).set_index("bc_injection_gg_yr")
    assert result.loc[30, "anomaly_from_control"] == pytest.approx(12 * 31 / 365)
    assert result["actual_to_proportional_ratio"].isna().all()
    assert result["ratio_status"].eq("undefined_near_zero_reference").all()
    with pytest.raises(ValueError, match="all 12"):
        rb.corrected_maloney_scaling({0: control, 10: reference}, ("T",), start_year=2034, end_year=2035)
    # Lexicon: December is weighted by 31 of 365 days even though labelled 1 January of the next year.


def test_pressure_method_rejects_surface_pressure_dependent_interface():
    ds = archive_case([100.0, 200.0])
    ds["hyai"].values[-1] -= 0.05
    ds["hybi"].values[-1] += 0.05
    with pytest.raises(ValueError, match="surface-pressure"):
        rb.maloney_pressure_weights(ds)
    # Lexicon: identical nominal pressure still does not make B-dependent boundaries fixed in the model.
