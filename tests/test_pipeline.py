"""
Automated Verification Suite for CAS 590 Atmospheric Research (`tests/test_pipeline.py`).

Tests:
1. Package & module imports and Cloud Drive dataset path resolution.
2. Barker et al. (2024) NetCDF dataset loading (446 launches, 79 vehicles, 3,622 reentries).
3. Propellant heterogeneity guardrail: verifies Kerosene, Solid, Hypergolic, Hydrogen,
   and Methane have distinct primary emission profiles (launch count != equal emissions).
4. In-memory streaming of 3D gridded daily NetCDF4 emissions from `.tar.gz` without
   extracting files to local disk.
5. Brown et al. (2024) supplementary stratospheric emissions (`Table S2` & `Table S3`).
6. Scientific comparison guardrails (`verify_experiment_compatibility`, `compute_zonal_anomaly`,
   and `evaluate_scaling_linearity`).
7. Stage II response suite: multi-variable anomalies (T, O3, BC), Stage I→Maloney bridge,
   and validation summary labels.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import xarray as xr

import cas590_atmosphere as cas


def test_cloud_datasets_directory_exists():
    # Lexicon: get_datasets_dir() resolves the Cloud Drive data/ root used by loaders.
    datasets_dir = cas.io.get_datasets_dir()
    assert datasets_dir.exists(), f"Expected Cloud Drive data dir at {datasets_dir}"
    assert (datasets_dir / "raw" / "barker_2024").exists()
    assert (datasets_dir / "raw" / "brown_2024").exists()
    assert (datasets_dir / "processed" / "barker_2024_gridded").exists()


def test_launch_scenarios_and_afterburning():
    # Lexicon: calculate_bc_ei(z, pei) scales primary BC by altitude afterburning (0.04→1.0).
    # Verify Barker et al. (2024) BC afterburning curve: 4% at/below 15 km, 100% above ~42 km
    z = np.array([0.0, 15.0, 45.0])
    ei_bc = cas.scenarios.calculate_bc_ei(z, 22.0)
    assert np.isclose(ei_bc[0], 22.0 * 0.04)
    assert np.isclose(ei_bc[1], 22.0 * 0.04)
    assert np.isclose(ei_bc[2], 22.0)

    ds_map, summary_df = cas.scenarios.evaluate_scenario_suite(levels=47)
    assert len(summary_df) == 5
    s0 = summary_df.loc[summary_df["Scenario_ID"] == "S0_Baseline_2022"].iloc[0]
    s1 = summary_df.loc[summary_df["Scenario_ID"] == "S1_Megaconstellation_3x_Kerosene"].iloc[0]
    s2 = summary_df.loc[summary_df["Scenario_ID"] == "S2_HeavyLift_Methane_Transition"].iloc[0]

    # S1 (3x Kerosene) must increase stratospheric BC significantly relative to S0
    assert s1["Stratospheric_BC_z15km_tons"] > 2.0 * s0["Stratospheric_BC_z15km_tons"]
    # S2 (Methalox transition) reduces BC relative to S1 while keeping stratospheric H2O comparable
    assert s2["Stratospheric_BC_z15km_tons"] < 0.4 * s1["Stratospheric_BC_z15km_tons"]
    assert s2["Stratospheric_H2O_z15km_tons"] > 1.8 * s0["Stratospheric_H2O_z15km_tons"]


def test_barker_netcdf_databases_and_propellant_heterogeneity():
    launch_ds = cas.io.load_barker_launch_activity()
    rockets_ds = cas.io.load_barker_rocket_attributes()
    reentry_ds = cas.io.load_barker_reentry_activity()
    pei_df = cas.io.load_barker_emission_indices()

    assert launch_ds.sizes["launches"] == 446
    assert rockets_ds.sizes["rockets"] == 79
    assert reentry_ds.sizes["reentries"] == 3622

    # Guardrail check: propellant emission indices for BC must differ across fuel types
    bc_by_fuel = pei_df.set_index("Fuel Type")["BC"].to_dict()
    assert bc_by_fuel["Kerosene"] == 22.0
    assert bc_by_fuel["Hydrogen"] == 0.0
    assert bc_by_fuel["Methane"] == 5.0
    assert bc_by_fuel["Solid"] == 16.0

    events_df, annual_df = cas.emissions.summarize_launch_activity_and_emissions(
        launch_ds, rockets_ds, pei_df
    )
    assert len(events_df) == 446
    assert set(annual_df["Year"].unique()) == {2020, 2021, 2022}
    assert annual_df["Primary_BC_tons"].sum() > 0


def test_in_memory_tar_stream_and_vertical_grid():
    grid47 = cas.io.load_geoschem_vertical_grid(47)
    assert len(grid47) == 47
    assert grid47["z_mid_km"].is_monotonic_increasing

    member_name, ds_3d = cas.io.stream_barker_gridded_member(
        archive_name="byproduct_emis_4x5_47L.tar.gz",
        member_substring="20220727",
    )
    assert "20220727" in member_name
    assert ds_3d.sizes == {"time": 24, "lev": 47, "lat": 25, "lon": 65}
    assert ds_3d["launch_bc"].attrs.get("units") == "kg/m2/s"

    vert_df = cas.emissions.summarize_gridded_daily_vertical_profile(ds_3d, grid47)
    assert len(vert_df) == 47
    assert (vert_df["launch_bc_kg"] >= 0).all()


def test_brown_supplementary_tables():
    s2, s3 = cas.io.load_brown_supplementary_tables()
    assert len(s2) == 66
    assert "Stratospheric Black Carbon (tons)" in s2.columns
    assert len(s3) == 66


def test_comparison_guardrails_and_non_linear_scaling():
    # Construct synthetic matched WACCM-like datasets to test guardrails deterministically
    times = xr.date_range("2034-01-01", periods=24, freq="MS", calendar="noleap", use_cftime=True)
    lev = np.array([0.1, 1.0, 10.0, 50.0, 100.0])
    lat = np.linspace(-90.0, 90.0, 19)

    rng = np.random.default_rng(42)
    base_t = 220.0 + rng.normal(0.0, 0.2, size=(24, 5, 19))

    ds_ctrl = xr.Dataset(
        {"T": (("time", "lev", "lat"), base_t, {"units": "K"})},
        coords={"time": times, "lev": lev, "lat": lat},
        attrs={"case": "BWma2000_control"},
    )
    ds_10 = xr.Dataset(
        {"T": (("time", "lev", "lat"), base_t + 0.5, {"units": "K"})},
        coords={"time": times, "lev": lev, "lat": lat},
        attrs={"case": "BWma2000_10Gg"},
    )
    # Sub-linear 100 Gg case (+3.5 K instead of +5.0 K linear)
    ds_100 = xr.Dataset(
        {"T": (("time", "lev", "lat"), base_t + 3.5, {"units": "K"})},
        coords={"time": times, "lev": lev, "lat": lat},
        attrs={"case": "BWma2000_100Gg"},
    )

    anom_10 = cas.comparisons.compute_zonal_anomaly(ds_10, ds_ctrl, variable="T", start_year=2034, end_year=2035)
    anom_100 = cas.comparisons.compute_zonal_anomaly(ds_100, ds_ctrl, variable="T", start_year=2034, end_year=2035)

    assert np.allclose(anom_10["delta_T"].values, 0.5)
    assert np.allclose(anom_100["delta_T"].values, 3.5)

    scaling_df = cas.comparisons.evaluate_scaling_linearity(
        {10.0: anom_10, 100.0: anom_100}, variable="T", reference_mass_gg=10.0
    )
    row_100 = scaling_df.loc[scaling_df["BC_Injection_Gg_yr"] == 100.0].iloc[0]
    assert np.isclose(row_100["Strat_Mean_Delta_T"], 3.5)
    assert np.isclose(row_100["Linear_Benchmark_Strat_Mean_T"], 5.0)
    assert np.isclose(row_100["Mean_Scaling_Ratio_Actual_to_Linear"], 0.7)

    # Guardrail must reject mixing BWma2000 and FWma2000climo experiment families
    ds_fw = ds_10.copy()
    ds_fw.attrs["case"] = "FWma2000climo_10Gg"
    with pytest.raises(ValueError, match="Incompatible WACCM6 experiment families"):
        cas.comparisons.verify_experiment_compatibility(ds_fw, ds_ctrl, variable="T")


def test_stage2_response_suite_and_maloney_bridge():
    # Lexicon: synthetic Datasets mimic Maloney BW cases so Stage II APIs are tested offline.
    # Tiny synthetic WACCM-like control / 10 / 100 Gg cases for T, O3, and BC
    times = xr.date_range("2034-01-01", periods=24, freq="MS", calendar="noleap", use_cftime=True)
    lev = np.array([0.1, 1.0, 10.0, 50.0, 100.0])
    lat = np.linspace(-90.0, 90.0, 19)
    rng = np.random.default_rng(7)
    base = 220.0 + rng.normal(0.0, 0.1, size=(24, 5, 19))
    base_o3 = 1e-6 + rng.normal(0.0, 1e-8, size=(24, 5, 19))
    base_bc = 1e-12 + rng.normal(0.0, 1e-14, size=(24, 5, 19))

    def _ds(case, dT, dO3, dBC):
        return xr.Dataset(
            {
                "T": (("time", "lev", "lat"), base + dT, {"units": "K"}),
                "O3": (("time", "lev", "lat"), base_o3 + dO3, {"units": "mol/mol"}),
                "bc_a4": (("time", "lev", "lat"), base_bc + dBC, {"units": "kg/kg"}),
            },
            coords={"time": times, "lev": lev, "lat": lat},
            attrs={"case": case},
        )

    datasets = {
        0.0: _ds("BWma2000_control", 0.0, 0.0, 0.0),
        10.0: _ds("BWma2000_10Gg", 0.5, -0.1e-6, 2e-12),
        # Sub-linear temperature response at 100 Gg (+3.5 K vs +5.0 K linear)
        100.0: _ds("BWma2000_100Gg", 3.5, -0.7e-6, 15e-12),
    }

    anomalies, scaling = cas.comparisons.evaluate_atmospheric_response_suite(
        datasets,
        variables=["T", "O3", "bc_a4"],
    )
    assert set(anomalies) == {"T", "O3", "bc_a4"}
    assert set(anomalies["T"]) == {10.0, 100.0}
    assert np.allclose(anomalies["T"][10.0]["delta_T"].values, 0.5)

    t100 = scaling["T"].loc[scaling["T"]["BC_Injection_Gg_yr"] == 100.0].iloc[0]
    assert np.isclose(t100["Mean_Scaling_Ratio_Actual_to_Linear"], 0.7)

    # Stage I bridge: S4 stratospheric BC should be a substantial fraction of 10 Gg
    bridge = cas.comparisons.bridge_stage1_to_maloney()
    assert bridge.iloc[0]["Maloney_Target_tons_yr"] == 10000.0
    assert bridge.iloc[0]["Strat_BC_Fraction_of_Maloney_Target"] > 0.4

    validation = cas.comparisons.summarize_response_validation(scaling, bridge_df=bridge)
    assert "scaling_linearity" in set(validation["Check"])
    assert "stage1_maloney_bridge" in set(validation["Check"])
    assert "sub-linear" in set(validation["Interpretation"])
