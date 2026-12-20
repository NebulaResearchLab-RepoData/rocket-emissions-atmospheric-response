"""
Turn launch records into fuel-specific emission totals.

Core experiment idea: one launch is not equal to another.
Kerosene, solid, hypergolic, hydrogen, and methane rockets emit different
pollutants. This module keeps that distinction explicit.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import xarray as xr


# Rocket stages and pollutant names tracked in Barker et al. (2024)
STAGE_PREFIXES = ("Booster", "Stage1", "Stage2", "Stage3", "Stage4")
PRIMARY_SPECIES = ("H2O", "H2", "CO", "CO2", "BC", "NOx", "Al2O3", "Cly")


def build_vehicle_emission_profile(
    rockets_ds: xr.Dataset,
    pei_df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Estimate pollutants emitted by each of the 79 rocket types.

    Method: for every stage, multiply propellant mass by the fuel's emission
    indices (grams of pollutant per kg of fuel burned).
    """
    df_rockets = rockets_ds.to_dataframe().reset_index(drop=True)
    pei_lookup = pei_df.set_index("Fuel Type")[list(PRIMARY_SPECIES)].to_dict(orient="index")

    records = []
    for _, row in df_rockets.iterrows():
        rocket_name = str(row["Rocket_Name"]).strip()
        booster_raw = str(row["Booster_No"]).strip()
        n_boosters = int(booster_raw) if booster_raw.isdigit() else 0

        total_prop_kg = 0.0
        fuel_mass_by_type = {fuel: 0.0 for fuel in pei_lookup}
        species_tons = {sp: 0.0 for sp in PRIMARY_SPECIES}

        for stage in STAGE_PREFIXES:
            prop_mass = float(row.get(f"{stage}_PropMass", 0.0) or 0.0)
            fuel_type = str(row.get(f"{stage}_Fuel_Type", "")).strip()
            if stage == "Booster":
                # Booster propellant is per booster; multiply by booster count
                mult = max(n_boosters, 1) if prop_mass > 0 else 0
                stage_prop_kg = prop_mass * mult
            else:
                stage_prop_kg = prop_mass

            if stage_prop_kg > 0 and fuel_type in pei_lookup:
                total_prop_kg += stage_prop_kg
                fuel_mass_by_type[fuel_type] += stage_prop_kg
                for sp in PRIMARY_SPECIES:
                    # Convert g pollutant -> metric tons
                    species_tons[sp] += (stage_prop_kg * pei_lookup[fuel_type][sp]) / 1e6

        # Dominant fuel = the fuel that burns the most propellant mass
        dominant_fuel = (
            max(fuel_mass_by_type.items(), key=lambda kv: kv[1])[0]
            if total_prop_kg > 0
            else "Unknown"
        )

        rec = {
            "Rocket_Name": rocket_name,
            "Dominant_Fuel_Type": dominant_fuel,
            "Total_Propellant_tons": total_prop_kg / 1e3,
        }
        for fuel, fmass in fuel_mass_by_type.items():
            rec[f"Prop_{fuel}_tons"] = fmass / 1e3
        for sp, smass in species_tons.items():
            rec[f"Primary_{sp}_tons"] = smass
        records.append(rec)

    # Lexicon: pei_lookup[fuel][species] = g pollutant per kg propellant.
    #          stage_prop_kg * pei / 1e6 converts g -> metric tons for that stage.
    #          Dominant_Fuel_Type = fuel with the largest burned propellant mass.
    return pd.DataFrame(records)


def summarize_launch_activity_and_emissions(
    launch_ds: xr.Dataset,
    rockets_ds: xr.Dataset,
    pei_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Link each of the 446 launches to its rocket emission profile.

    Returns:
    1) one row per launch event, and
    2) yearly totals grouped by dominant fuel type.
    """
    vehicle_df = build_vehicle_emission_profile(rockets_ds, pei_df)
    launches_df = launch_ds.to_dataframe().reset_index(drop=True)
    launches_df["Rocket_Name"] = launches_df["Rocket_Name"].astype(str).str.strip()
    launches_df["Year"] = launches_df["Date"].astype(str).str.slice(0, 4).astype(int)
    launches_df["Month"] = launches_df["Date"].astype(str).str.slice(4, 6).astype(int)

    events_df = launches_df.merge(vehicle_df, on="Rocket_Name", how="left")

    # Yearly totals answer: which fuels drove BC vs alumina growth from 2020-2022?
    annual_summary_df = (
        events_df.groupby(["Year", "Dominant_Fuel_Type"], as_index=False)
        .agg(
            Launch_Count=("COSPAR_ID", "count"),
            Megaconstellation_Launches=("Megaconstellation_Flag", "sum"),
            Total_Propellant_tons=("Total_Propellant_tons", "sum"),
            Primary_BC_tons=("Primary_BC_tons", "sum"),
            Primary_H2O_tons=("Primary_H2O_tons", "sum"),
            Primary_CO2_tons=("Primary_CO2_tons", "sum"),
            Primary_CO_tons=("Primary_CO_tons", "sum"),
            Primary_Al2O3_tons=("Primary_Al2O3_tons", "sum"),
            Primary_Cly_tons=("Primary_Cly_tons", "sum"),
            Primary_NOx_tons=("Primary_NOx_tons", "sum"),
        )
    )
    # Lexicon: merge(..., how="left") keeps every launch and attaches vehicle emissions.
    #          groupby Year × Dominant_Fuel_Type then sum/count builds the yearly fuel table.
    #          events_df = one row per launch; annual_summary_df = yearly stacked totals.
    return events_df, annual_summary_df


def summarize_gridded_daily_vertical_profile(
    ds_gridded: xr.Dataset,
    grid_df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Convert one day of 3D emission flux maps into mass by altitude.

    Input fluxes are kg/m2/s. We multiply by area and time to get kg per layer.
    """
    from .preprocessing import attach_geoschem_altitude, compute_grid_cell_area_m2

    ds_alt = attach_geoschem_altitude(ds_gridded, grid_df)
    area_m2 = compute_grid_cell_area_m2(ds_alt["lat"], ds_alt["lon"])
    dt_seconds = 3600.0  # each time step is one hour

    rows = {"lev": ds_alt["lev"].values, "z_mid_km": ds_alt["z_mid_km"].values}
    for var in ds_alt.data_vars:
        if ds_alt[var].dims == ("time", "lev", "lat", "lon"):
            # Sum over the day and the whole globe for each altitude layer
            layer_mass_kg = (ds_alt[var] * area_m2 * dt_seconds).sum(dim=("time", "lat", "lon")).values
            rows[f"{var}_kg"] = layer_mass_kg

    # Lexicon: flux (kg/m2/s) × area_m2 × dt_seconds = kg in each grid cell-time.
    #          .sum(dim=("time","lat","lon")) collapses to one mass per lev (altitude layer).
    return pd.DataFrame(rows)
