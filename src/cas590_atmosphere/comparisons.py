"""
Compare climate-model runs and test whether responses scale linearly.

This module covers the middle of the Launch Atmospheric Processes Model:
Emissions forcing -> published atmospheric response -> aerosol / temperature /
ozone changes -> validation checks.

Experiment question:
If rocket black carbon rises from 10 -> 30 -> 100 Gg/yr, do stratospheric
warming and ozone changes rise by the same factors (3x and 10x), or is the
response non-linear?
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd
import xarray as xr

from .preprocessing import cosine_latitude_weights, pressure_to_approx_altitude_km

# Published Maloney et al. (2022) BC injection rates we treat as response cases
MALONEY_BC_MASS_GG = (10.0, 30.0, 100.0)

# Map those injection rates onto the case keys used by io.open_maloney_dataset
MALONEY_BW_CASE_KEYS = {
    0.0: "control_BW_2033_2049",
    10.0: "10Gg_BW_2033_2049",
    30.0: "30Gg_BW_2033_2049",
    100.0: "100Gg_BW_2033_2049",
}

# Default post-spin-up window used for anomalies (model years, not calendar years)
DEFAULT_START_YEAR = 2034
DEFAULT_END_YEAR = 2049


def verify_experiment_compatibility(
    ds_scenario: xr.Dataset,
    ds_control: xr.Dataset,
    variable: str = "T",
) -> None:
    """
    Safety checks before subtracting scenario minus control.

    We only compare matched model families, grids, and units.
    Mixing incompatible runs would create a false scientific result.
    """
    if variable not in ds_scenario or variable not in ds_control:
        raise KeyError(f"Variable {variable!r} must be present in both scenario and control datasets.")

    scen_case = str(ds_scenario.attrs.get("case", ds_scenario.attrs.get("cas590_case_key", "")))
    ctrl_case = str(ds_control.attrs.get("case", ds_control.attrs.get("cas590_case_key", "")))

    for prefix in ("BWma2000", "FWma2000"):
        if (prefix in scen_case) != (prefix in ctrl_case):
            raise ValueError(
                f"Incompatible WACCM6 experiment families: scenario={scen_case!r} vs "
                f"control={ctrl_case!r}. Do not mix transient coupled (BWma2000) and "
                f"fixed-SST time-slice (FWma2000) runs."
            )

    if not np.allclose(ds_scenario["lev"].values, ds_control["lev"].values):
        raise ValueError("Vertical 'lev' coordinates do not match between scenario and control.")
    if not np.allclose(ds_scenario["lat"].values, ds_control["lat"].values):
        raise ValueError("Meridional 'lat' coordinates do not match between scenario and control.")

    u_scen = ds_scenario[variable].attrs.get("units", "")
    u_ctrl = ds_control[variable].attrs.get("units", "")
    if u_scen != u_ctrl:
        raise ValueError(f"Unit mismatch for {variable!r}: scenario={u_scen!r} vs control={u_ctrl!r}.")


def compute_zonal_anomaly(
    ds_scenario: xr.Dataset,
    ds_control: xr.Dataset,
    variable: str = "T",
    start_year: Optional[int] = 2034,
    end_year: Optional[int] = 2049,
) -> xr.Dataset:
    """
    Compute the average difference: scenario minus control.

    Example: Delta_T = temperature with rocket BC - temperature without rocket BC.
    Years here are model years under year-2000 conditions, not real calendar years.
    """
    verify_experiment_compatibility(ds_scenario, ds_control, variable=variable)

    scen_da = ds_scenario[variable]
    ctrl_da = ds_control[variable]

    # Use the same late-run window after the model has spun up
    if start_year is not None and end_year is not None:
        scen_years = scen_da["time"].dt.year
        ctrl_years = ctrl_da["time"].dt.year
        scen_da = scen_da.sel(time=(scen_years >= start_year) & (scen_years <= end_year))
        ctrl_da = ctrl_da.sel(time=(ctrl_years >= start_year) & (ctrl_years <= end_year))

    if scen_da.sizes["time"] == 0 or ctrl_da.sizes["time"] == 0:
        raise ValueError(f"No time steps found in window [{start_year}, {end_year}].")
    if scen_da.sizes["time"] != ctrl_da.sizes["time"]:
        raise ValueError(
            f"Time window length mismatch: scenario has {scen_da.sizes['time']} steps, "
            f"control has {ctrl_da.sizes['time']} steps."
        )

    # Annual means keep seasonal cycles from inflating the uncertainty estimate
    scen_annual = scen_da.groupby("time.year").mean("time")
    ctrl_annual = ctrl_da.groupby("time.year").mean("time")
    n_years = scen_annual.sizes["year"]

    scen_mean = scen_annual.mean("year")
    ctrl_mean = ctrl_annual.mean("year")
    delta = scen_mean - ctrl_mean

    # Simple Welch-style standard error across model years
    scen_var = scen_annual.var("year", ddof=1)
    ctrl_var = ctrl_annual.var("year", ddof=1)
    se_diff = np.sqrt((scen_var + ctrl_var) / n_years)
    t_stat = delta / np.where(se_diff > 0, se_diff, np.nan)

    z_approx_km = pressure_to_approx_altitude_km(ds_control["lev"])

    out = xr.Dataset(
        {
            f"delta_{variable}": delta.assign_attrs(
                units=ds_control[variable].attrs.get("units", ""),
                long_name=f"Scenario minus Control {variable} anomaly ({start_year}-{end_year})",
            ),
            f"{variable}_scenario_mean": scen_mean,
            f"{variable}_control_mean": ctrl_mean,
            f"se_{variable}": se_diff.assign_attrs(
                units=ds_control[variable].attrs.get("units", ""),
                long_name="Interannual standard error of difference",
            ),
            f"t_stat_{variable}": t_stat.assign_attrs(
                long_name="Welch two-sample t-statistic across model integration years",
            ),
        },
        coords={
            "lev": ds_control["lev"],
            "lat": ds_control["lat"],
            "z_approx_km": ("lev", z_approx_km.values, z_approx_km.attrs),
        },
        attrs={
            "variable": variable,
            "averaging_window_model_years": f"{start_year}-{end_year}",
            "n_model_years": int(n_years),
            "calendar_note": (
                "Model integration years under perpetual year-2000 boundary conditions "
                "(cftime.DatetimeNoLeap); not historical calendar years."
            ),
        },
    )
    # Lexicon: delta = scenario_mean - control_mean; se_diff = Welch-style std error of that difference.
    #          t_stat = delta / se_diff; groupby("time.year").mean removes seasonal month-to-month noise.
    #          Years are model years (year-2000 forcing), not real calendar history.
    return out


def evaluate_scaling_linearity(
    anomalies_by_mass_gg: dict[float, xr.Dataset],
    variable: str = "T",
    reference_mass_gg: float = 10.0,
    strat_p_min_hpa: float = 0.1,
    strat_p_max_hpa: float = 100.0,
) -> pd.DataFrame:
    """
    Test the linear-scaling hypothesis in the stratosphere.

    If response were linear, 30 Gg/yr should be ~3x the 10 Gg/yr response,
    and 100 Gg/yr should be ~10x. We measure how far the actual model departs.
    """
    if reference_mass_gg not in anomalies_by_mass_gg:
        raise KeyError(f"Reference mass {reference_mass_gg} Gg/yr not in anomalies_by_mass_gg.")

    delta_key = f"delta_{variable}"
    ref_delta = anomalies_by_mass_gg[reference_mass_gg][delta_key]

    rows = []
    for mass_gg, ds_anom in sorted(anomalies_by_mass_gg.items()):
        delta = ds_anom[delta_key]
        scale_factor = mass_gg / reference_mass_gg
        # What a perfectly linear atmosphere would look like
        linear_benchmark = ref_delta * scale_factor
        departure = delta - linear_benchmark

        # Focus on stratospheric pressure levels
        strat_mask = (delta["lev"] >= strat_p_min_hpa) & (delta["lev"] <= strat_p_max_hpa)
        delta_strat = delta.sel(lev=strat_mask)
        linear_strat = linear_benchmark.sel(lev=strat_mask)
        dep_strat = departure.sel(lev=strat_mask)

        weights = cosine_latitude_weights(delta_strat["lat"])
        global_strat_mean = float(delta_strat.weighted(weights).mean(dim=("lat", "lev")))
        linear_strat_mean = float(linear_strat.weighted(weights).mean(dim=("lat", "lev")))
        peak_max = float(delta_strat.max())
        peak_min = float(delta_strat.min())
        rms_departure = float(np.sqrt((dep_strat ** 2).weighted(weights).mean(dim=("lat", "lev"))))

        rows.append(
            {
                "BC_Injection_Gg_yr": float(mass_gg),
                "Scale_Factor_vs_Ref": float(scale_factor),
                f"Strat_Mean_Delta_{variable}": global_strat_mean,
                f"Linear_Benchmark_Strat_Mean_{variable}": linear_strat_mean,
                "Mean_Scaling_Ratio_Actual_to_Linear": (
                    global_strat_mean / linear_strat_mean if abs(linear_strat_mean) > 1e-12 else 1.0
                ),
                f"Peak_Max_Delta_{variable}": peak_max,
                f"Peak_Min_Delta_{variable}": peak_min,
                f"RMS_Departure_from_Linear_{variable}": rms_departure,
            }
        )

    # Lexicon: scale_factor = mass_gg / reference_mass_gg (e.g. 100/10 = 10).
    #          linear_benchmark = ref_delta * scale_factor; ratio < 1 means sub-linear response.
    #          weighted(cos lat).mean averages over latitude and stratospheric lev with area weights.
    return pd.DataFrame(rows)


def resolve_bc_variable_name(ds: xr.Dataset) -> str:
    """
    Pick a black-carbon field name from a Maloney-style dataset.

    Prefer an already-combined `BC` field; otherwise use accumulation-mode
    `bc_a4`, which carries most of the stratospheric rocket-soot burden.
    """
    for candidate in ("BC", "bc_a4", "bc_a1"):
        if candidate in ds:
            return candidate
    raise KeyError(
        "No black-carbon variable found. Expected one of: BC, bc_a4, bc_a1."
    )


def compute_multi_variable_anomalies(
    ds_scenario: xr.Dataset,
    ds_control: xr.Dataset,
    variables: Optional[list[str]] = None,
    start_year: Optional[int] = DEFAULT_START_YEAR,
    end_year: Optional[int] = DEFAULT_END_YEAR,
) -> dict[str, xr.Dataset]:
    """
    Compute scenario-minus-control anomalies for several atmosphere fields.

    Typical Stage II set: temperature (T), ozone (O3), and black carbon (bc_a4).
    Returns one anomaly dataset per variable name.
    """
    if variables is None:
        # Auto-pick BC mode name from whichever field is present
        bc_name = resolve_bc_variable_name(ds_scenario)
        variables = ["T", "O3", bc_name]

    out: dict[str, xr.Dataset] = {}
    for var in variables:
        if var not in ds_scenario or var not in ds_control:
            raise KeyError(f"Variable {var!r} missing from scenario or control.")
        out[var] = compute_zonal_anomaly(
            ds_scenario,
            ds_control,
            variable=var,
            start_year=start_year,
            end_year=end_year,
        )
    # Lexicon: out[var] = anomaly Dataset for that field (delta_T, delta_O3, delta_bc_a4, ...).
    return out


def evaluate_atmospheric_response_suite(
    datasets_by_mass_gg: dict[float, xr.Dataset],
    control_mass_gg: float = 0.0,
    variables: Optional[list[str]] = None,
    start_year: Optional[int] = DEFAULT_START_YEAR,
    end_year: Optional[int] = DEFAULT_END_YEAR,
    reference_mass_gg: float = 10.0,
) -> tuple[dict[str, dict[float, xr.Dataset]], dict[str, pd.DataFrame]]:
    """
    Run the Stage II response loop for all available BC injection masses.

    Input: control + scenario WACCM datasets keyed by Gg/yr BC.
    Output:
    1) anomalies[variable][mass_gg] = zonal anomaly dataset
    2) scaling[variable] = linearity table for that variable
    """
    if control_mass_gg not in datasets_by_mass_gg:
        raise KeyError(f"Control mass {control_mass_gg} Gg/yr not in datasets_by_mass_gg.")

    ds_control = datasets_by_mass_gg[control_mass_gg]
    scenario_masses = sorted(m for m in datasets_by_mass_gg if m != control_mass_gg)
    if not scenario_masses:
        raise ValueError("Need at least one non-control BC injection case.")

    if variables is None:
        variables = ["T", "O3", resolve_bc_variable_name(ds_control)]

    anomalies_by_variable: dict[str, dict[float, xr.Dataset]] = {v: {} for v in variables}
    for mass_gg in scenario_masses:
        multi = compute_multi_variable_anomalies(
            datasets_by_mass_gg[mass_gg],
            ds_control,
            variables=variables,
            start_year=start_year,
            end_year=end_year,
        )
        for var, ds_anom in multi.items():
            anomalies_by_variable[var][mass_gg] = ds_anom

    # Same linear benchmark test, repeated for temperature, ozone, and BC
    scaling_by_variable = {
        var: evaluate_scaling_linearity(
            anomalies_by_variable[var],
            variable=var,
            reference_mass_gg=reference_mass_gg,
        )
        for var in variables
    }
    # Lexicon: datasets_by_mass_gg keys are Gg/yr BC; 0.0 is control.
    #          anomalies_by_variable[var][mass] = zonal anomaly; scaling_by_variable[var] = linearity table.
    return anomalies_by_variable, scaling_by_variable


def bridge_stage1_to_maloney(
    scenario_summary_df: Optional[pd.DataFrame] = None,
    maloney_target_gg: float = 10.0,
    scenario_id: str = "S4_Maloney_10Gg_BC_Benchmark",
) -> pd.DataFrame:
    """
    Compare Stage I fleet BC (from Barker-based scenarios) to Maloney's target.

    In plain terms: does our S4 "what if" fleet inject about the same stratospheric
    black carbon that Maloney et al. (2022) put into WACCM6 at 10 Gg/yr?
    """
    if scenario_summary_df is None:
        # Run the default S0-S4 suite if the caller did not pass a ready table
        from .scenarios import evaluate_scenario_suite

        _, scenario_summary_df = evaluate_scenario_suite()

    if scenario_id not in set(scenario_summary_df["Scenario_ID"]):
        raise KeyError(f"Scenario {scenario_id!r} not found in scenario_summary_df.")

    row = scenario_summary_df.loc[scenario_summary_df["Scenario_ID"] == scenario_id].iloc[0]
    # Stage I reports metric tons/yr; Maloney cases are labeled in Gg/yr (1 Gg = 1000 t)
    stage1_strat_bc_tons = float(row["Stratospheric_BC_z15km_tons"])
    stage1_total_bc_tons = float(row["Total_BC_Afterburned_tons"])
    target_tons = float(maloney_target_gg) * 1000.0

    # Lexicon: 1 Gg/yr = 1000 metric tons/yr; Strat_BC_Fraction_of_Maloney_Target ≈ 1 means size match.
    return pd.DataFrame(
        [
            {
                "Scenario_ID": scenario_id,
                "Maloney_Target_Gg_yr": float(maloney_target_gg),
                "Maloney_Target_tons_yr": target_tons,
                "Stage1_Stratospheric_BC_tons_yr": stage1_strat_bc_tons,
                "Stage1_Total_BC_Afterburned_tons_yr": stage1_total_bc_tons,
                "Strat_BC_Fraction_of_Maloney_Target": stage1_strat_bc_tons / target_tons,
                "Total_BC_Fraction_of_Maloney_Target": stage1_total_bc_tons / target_tons,
                "Bridge_Note": (
                    "Values near 1.0 mean Stage I forcing is close to the published "
                    "Maloney 10 Gg/yr WACCM6 injection benchmark."
                ),
            }
        ]
    )


def summarize_response_validation(
    scaling_by_variable: dict[str, pd.DataFrame],
    bridge_df: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    """
    Build a short validation table for notebooks and the research log.

    One row per variable and BC mass, plus an optional Stage I bridge row.
    """
    rows = []
    for var, scaling_df in scaling_by_variable.items():
        ratio_col = "Mean_Scaling_Ratio_Actual_to_Linear"
        mean_col = f"Strat_Mean_Delta_{var}"
        for _, r in scaling_df.iterrows():
            ratio = float(r[ratio_col])
            # Simple label: within 10% of linear vs clearly sub/super-linear
            if abs(ratio - 1.0) <= 0.10:
                regime = "near-linear"
            elif ratio < 1.0:
                regime = "sub-linear"
            else:
                regime = "super-linear"
            rows.append(
                {
                    "Check": "scaling_linearity",
                    "Variable": var,
                    "BC_Injection_Gg_yr": float(r["BC_Injection_Gg_yr"]),
                    "Metric_Value": ratio,
                    "Metric_Name": "actual_to_linear_ratio",
                    "Strat_Mean_Delta": float(r[mean_col]),
                    "Interpretation": regime,
                }
            )

    if bridge_df is not None and len(bridge_df) > 0:
        b = bridge_df.iloc[0]
        rows.append(
            {
                "Check": "stage1_maloney_bridge",
                "Variable": "BC",
                "BC_Injection_Gg_yr": float(b["Maloney_Target_Gg_yr"]),
                "Metric_Value": float(b["Strat_BC_Fraction_of_Maloney_Target"]),
                "Metric_Name": "stage1_strat_bc_over_maloney_target",
                "Strat_Mean_Delta": float(b["Stage1_Stratospheric_BC_tons_yr"]),
                "Interpretation": "forcing_bridge",
            }
        )

    # Lexicon: Interpretation in {near-linear, sub-linear, super-linear, forcing_bridge}.
    #          Metric_Value is the actual/linear ratio or Stage I BC / Maloney target fraction.
    return pd.DataFrame(rows)
