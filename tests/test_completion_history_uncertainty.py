import numpy as np
import pandas as pd
import pytest

from cas590_atmosphere import ozone, response_benchmarks, synthesis, uncertainty


def test_area_weights_and_missing_coverage():
    """The high-latitude cell contributes less area and cannot be silently dropped."""
    data = pd.DataFrame({
        "month": ["2000-10", "2000-10", "2001-10", "2001-10"],
        "lat_south_deg": [-80, -70, -80, -70], "lat_north_deg": [-70, -60, -70, -60],
        "total_ozone_du": [100.0, 300.0, np.nan, 300.0],
    })
    result = ozone.zonal_region_monthly(data, -75, -60)
    weights = np.diff(np.sin(np.deg2rad([-75, -70, -60])))
    assert result.loc[0, "ozone_du"] == pytest.approx(np.average([100.0, 300.0], weights=weights))
    assert result.loc[1, "area_coverage"] == pytest.approx(weights[1] / weights.sum())
    assert np.isnan(result.loc[1, "ozone_du"])
    # Lexicon: the 75°S edge only overlaps part of the poleward input cell.


def test_calendar_anomalies_and_short_trends():
    """Climatology uses the same month and does not invent a slope from two years."""
    data = pd.DataFrame({
        "month": ["1991-04", "1991-10", "1992-04", "1992-10", "2024-10"],
        "ozone_du": [300.0, 200.0, 320.0, np.nan, 230.0],
    })
    result = ozone.month_anomalies(data, min_years=2)
    np.testing.assert_allclose(result["anomaly_du"], [-10, np.nan, 10, np.nan, np.nan], equal_nan=True)
    assert np.isnan(ozone.trend_per_decade(pd.Series([1991, 1992]), pd.Series([300.0, 320.0]))["slope_per_decade"])
    # Lexicon: one valid October cannot establish its two-year baseline.


def test_block_bootstrap_is_reproducible_and_requires_consecutive_years():
    """Replaying the seed gives identical quantiles; a missing year cannot be bridged."""
    years = np.arange(2002, 2025)
    slope = uncertainty.block_slope_interval(years, 100 + 2 * years)
    assert slope == pytest.approx((20, 20, 20))
    values = np.cos(years)
    assert uncertainty.block_slope_interval(years, values) == uncertainty.block_slope_interval(years, values)
    with pytest.raises(ValueError, match="consecutive"):
        uncertainty.block_slope_interval(np.delete(years, 5), np.delete(values, 5))
    # Lexicon: an exactly linear series has no trend residuals to resample.


def test_inventory_replay_retains_unreported_species_and_ceiling():
    """A species reported only out of range is distinguishable from one never reported."""
    data = pd.DataFrame({
        "launch_tag": ["a", "a", "b"], "altitude_lower_km": [14.0, 80.0, 16.0],
        "altitude_upper_km": [16.0, 82.0, 18.0], "final_C_kg": [5.0, 10.0, np.nan],
        "reported_elemental_cl_kg": [np.nan, 4.0, np.nan],
        "final_H2O_kg": [1.0, 1.0, 2.0], "final_NO_kg": [1.0, 1.0, 2.0],
        "final_AL2O3_kg": [np.nan, np.nan, np.nan],
    })
    per_launch = uncertainty.profile_matrix(data, pd.Index(["a", "b"]), 15, top_km=80)
    assert per_launch.loc["a", "BC"] == 5
    assert per_launch.loc["a", "elemental_Cl"] == 0
    assert pd.isna(per_launch.loc["b", "BC"])
    weights = pd.DataFrame({"a": [1, 0], "b": [1, 2]}, index=["baseline", "b_only"])
    result = uncertainty.altitude_sensitivity(weights, data)
    bc = result.loc[result["species"].eq("BC") & result["height_cutoff_km"].eq(15) & result["boundary_rule"].eq("center")]
    assert bc.loc[bc["scenario"].eq("baseline"), "reported_mass_kg"].tolist() == [5, 15]
    assert bc.loc[bc["scenario"].eq("b_only"), "reported_mass_kg"].isna().all()
    fractional = uncertainty.profile_matrix(data, pd.Index(["a", "b"]), 15, top_km=80, vertical_rule="fraction")
    assert fractional.loc["a", "BC"] == 2.5
    # Lexicon: a blank carbon value for launch b stays blank under both height treatments.


def test_parameter_checks_keep_matched_controls_and_missingness():
    """Illustrative trials hold the declared control fixed and share baseline model factors."""
    catalog = pd.DataFrame({
        "launch_tag": ["a", "b"], "vehicle": ["heavy", "light"], "modeled_propellant_use_kg": [200, 100],
    })
    mass = pd.DataFrame({"BC": [20.0, np.nan], "H2O": [200.0, 100.0]}, index=["a", "b"])
    weights = pd.DataFrame({"a": [1, 1, 0, 0], "b": [1, 1, 2, 3]},
                           index=["baseline", "redistributed", "matched_count", "matched_fuel"])
    result = uncertainty.emission_parameter_sensitivity(weights, mass, catalog, draws=20).set_index(["scenario", "species"])
    assert result.loc[("redistributed", "BC"), "ratio_p025"] == pytest.approx(1)
    assert result.loc[("matched_count", "H2O"), "activity_constraint"] == "matched launch equivalents held"
    assert result.loc[("matched_fuel", "H2O"), "activity_constraint"] == "matched modeled propellant held"
    assert pd.isna(result.loc[("matched_fuel", "BC"), "mass_p50_kg"])
    # Lexicon: timing/spatial scenarios with the same weights show the same year-total sensitivity.


def test_validation_and_synthesis_check_saved_notebook_contracts(tmp_path, monkeypatch):
    """Verify a miniature run cannot quietly accept altered totals or transferred ozone estimates."""
    inputs = tmp_path / "data/interim/final_inputs"
    outputs = tmp_path / "outputs/tables"
    inputs.mkdir(parents=True)
    outputs.mkdir(parents=True)
    monkeypatch.setattr(uncertainty.visualization, "plot_uncertainty_checks", lambda *args: None)
    launches = pd.DataFrame({
        "launch_tag": ["a", "b"], "vehicle": ["heavy", "light"], "modeled_propellant_use_kg": [200, 100],
        "starship_test_flight": [True, False],
    })
    launches.to_csv(inputs / "igel_2024_launches.csv", index=False)
    profile = launches[["launch_tag"]].assign(altitude_lower_km=16, altitude_upper_km=17)
    for column in uncertainty.MASS_COLUMNS.values():
        profile[column] = [1.0, 3.0]
    profile.to_csv(inputs / "igel_2024_final_by_altitude.csv", index=False)
    pd.DataFrame({
        "species": ["TOTAL_ALL_SPECIES"] * 2, "difference_kg": [0.0, 0.0], "grid_report_kg": [5, 6],
    }).to_csv(inputs / "igel_2024_grid_mass_checks.csv", index=False)
    pd.DataFrame({
        "scenario": ["baseline", "baseline", "growth", "growth"], "launch_tag": ["a", "b", "a", "b"],
        "weight": [1, 1, 2, 2],
    }).to_csv(outputs / "10_scenario_fleet_weights.csv", index=False)
    summary = pd.DataFrame([
        (scenario, species, 4.0 * factor, 1.0, 2.0 * factor, 300.0 * factor)
        for scenario, factor in [("baseline", 1), ("growth", 2)] for species in uncertainty.MASS_COLUMNS
    ], columns=["scenario", "species", "mass_kg", "coverage_fraction", "launch_equivalents", "propellant_kg"])
    summary.to_csv(outputs / "10_scenario_summary.csv", index=False)
    annual = pd.DataFrame([
        (region, year, 300 + 0.5 * (year - 2002), 500 - (year - 2002))
        for region in ozone.REGIONS for year in range(1992, 2025)
    ], columns=["region", "year", "ozone_du", "eesc_ppt"])
    annual.to_csv(outputs / "08_october_ozone_eesc.csv", index=False)
    response_benchmarks.published_ozone_benchmarks().to_csv(outputs / "11_published_benchmarks.csv", index=False)
    pd.DataFrame({"variable": ["O3"], "anomaly_from_control": [-0.01]}).to_csv(
        outputs / "11_maloney_pressure_scaling.csv", index=False,
    )
    screen = response_benchmarks.assess_scenario_applicability(summary)
    screen.to_csv(outputs / "11_scenario_applicability.csv", index=False)
    pd.DataFrame({"vehicle": ["heavy", "light"], "species": ["H2O", "H2O"]}).to_csv(
        outputs / "09_vehicle_comparison.csv", index=False,
    )

    tables = uncertainty.run_validation(tmp_path)
    assert tables["12_scenario_mass_replay"]["agrees_with_nb10"].all()
    facts, findings = synthesis.collect_findings(tmp_path)
    assert facts["slope"] == pytest.approx(5)
    assert findings["scenarios"].query("scenario == 'growth'")["mass_ratio_to_baseline"].eq(2).all()

    screen.assign(ozone_change_du=-1.0).to_csv(outputs / "11_scenario_applicability.csv", index=False)
    with pytest.raises(ValueError, match="without any transferred"):
        synthesis.collect_findings(tmp_path)
    summary.assign(mass_kg=10).to_csv(outputs / "10_scenario_summary.csv", index=False)
    with pytest.raises(ValueError, match="profile replay"):
        uncertainty.run_validation(tmp_path)
    # Lexicon: the invented two-launch data exercise the actual CSV schema, not the scientific result.
