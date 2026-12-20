"""
Build "what if" launch futures and estimate emissions by altitude.

This is Stage I of the Launch Atmospheric Processes Model:
Launch scenarios -> Emissions by species and altitude.

We adapt the Barker et al. (2024) inventory methods so readers can test how
fleet growth (kerosene megaconstellations, methane transition, solid rockets)
changes black carbon, water vapor, alumina, and chlorine in the upper atmosphere.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import xarray as xr

from . import io

# Molecular weights used when converting H2->H2O and CO->CO2 in the plume
MW_H2 = 2.016
MW_H2O = 18.016
MW_CO = 28.01
MW_CO2 = 44.01


def get_ross_sheaffer_profile() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Return the Ross & Sheaffer (2014) curve for where rockets burn propellant.

    In plain terms: it tells us what fraction of fuel is burned at each altitude
    from the ground up to about 105 km.
    """
    ross_alt_edge_km = np.arange(0.0, 110.0, 5.0)
    # Raw percentages from Ross & Sheaffer Fig. 1 (high-altitude to low-altitude order)
    ross_raw = np.asarray(
        [
            21.0, 2.0, 2.1, 2.3, 2.4, 2.6, 2.7, 2.9, 3.5, 4.0,
            3.2, 2.3, 2.5, 2.7, 3.0, 3.3, 3.9, 4.4, 5.0, 6.9, 17.3,
        ],
        dtype=np.float64,
    )
    # Flip to low-to-high altitude and normalize to 100%
    ross_prop_pct = ross_raw[::-1] / np.sum(ross_raw) * 100.0
    ross_cum_pct = np.concatenate([[0.0], np.cumsum(ross_prop_pct)])
    # Lexicon: ross_alt_edge_km = altitude edges (km); ross_prop_pct = % burned in each 5 km bin.
    #          ross_cum_pct = running total from 0–100% used for altitude interpolation.
    return ross_alt_edge_km, ross_prop_pct, ross_cum_pct


def interpolate_propellant_fraction_on_grid(
    z_lower_km: np.ndarray,
    z_upper_km: np.ndarray,
    z_burn_start_km: float = 0.0,
    z_burn_end_km: float = 80.581,
) -> np.ndarray:
    """
    Share one stage's burned fuel across model altitude layers.

    Example: a solid booster that burns from 0-55 km puts most emissions in
    those layers, and zero above its cutoff altitude.
    """
    ross_edge, _, ross_cum = get_ross_sheaffer_profile()

    c_start = float(np.interp(z_burn_start_km, ross_edge, ross_cum))
    c_end = float(np.interp(z_burn_end_km, ross_edge, ross_cum))
    total_burn_span = c_end - c_start
    if total_burn_span <= 0:
        return np.zeros_like(z_lower_km, dtype=np.float64)

    # Only count the part of each layer that overlaps the burn window
    eff_low = np.clip(z_lower_km, z_burn_start_km, z_burn_end_km)
    eff_high = np.clip(z_upper_km, z_burn_start_km, z_burn_end_km)

    c_low = np.interp(eff_low, ross_edge, ross_cum)
    c_high = np.interp(eff_high, ross_edge, ross_cum)

    layer_fraction = np.maximum(0.0, c_high - c_low) / total_burn_span
    # Lexicon: np.interp maps altitude onto cumulative burn %; layer_fraction sums to ~1 over the burn window.
    return layer_fraction


def calculate_bc_ei(altitude_km: np.ndarray, bc_pei: float) -> np.ndarray:
    """
    Estimate black carbon emitted per kg of fuel at each altitude.

    Near the ground, hot-plume afterburning burns away most soot.
    Higher up, afterburning weakens, so more black carbon survives.
    """
    z = np.asarray(altitude_km, dtype=np.float64)
    # Lexicon: bc_pei = primary EI (g/kg); scale is 0.04 near ground and rises toward 1.0 aloft.
    scale = np.maximum(0.04, np.minimum(1.0, 0.04 * np.exp(0.12 * (z - 15.0))))
    return float(bc_pei) * scale


def calculate_thermal_nox_ei(altitude_km: np.ndarray) -> np.ndarray:
    """Estimate extra NOx made by hot-plume heating of air (declines with altitude)."""
    z = np.asarray(altitude_km, dtype=np.float64)
    # Lexicon: returns EI_NOx,thermal(z) = 33 * exp(-0.26 z) in g/kg.
    return 33.0 * np.exp(-0.26 * z)


def calculate_co_co2_ei(
    altitude_km: np.ndarray,
    co_pei: float,
    co2_pei: float,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Split carbon between CO and CO2 after plume afterburning.

    Lower altitudes oxidize more CO into CO2; higher altitudes leave more CO.
    """
    z = np.asarray(altitude_km, dtype=np.float64)
    ei_co = np.minimum(
        float(co_pei),
        0.0025 * np.exp(0.067 * z) * (float(co2_pei) + float(co_pei)),
    )
    ei_co2 = float(co2_pei) + (MW_CO2 / MW_CO) * (float(co_pei) - ei_co)
    return ei_co, ei_co2


def calculate_h2o_ei(h2o_pei: float, h2_pei: float) -> float:
    """Estimate total water vapor, including water formed when exhaust H2 oxidizes."""
    return float(h2o_pei) + (MW_H2O / MW_H2) * float(h2_pei)


def calculate_chlorine_ei(
    altitude_km: np.ndarray,
    cly_pei: float,
    cl_df: Optional[pd.DataFrame] = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Split solid-rocket chlorine into Cl, HCl, and Cl2 by altitude.

    These chlorine forms matter for stratospheric ozone chemistry.
    """
    z = np.asarray(altitude_km, dtype=np.float64)
    if float(cly_pei) <= 0.0:
        zeros = np.zeros_like(z)
        return zeros, zeros, zeros

    if cl_df is None:
        cl_df = io.load_barker_chlorine_partitioning()

    alt_ref = cl_df["Alt"].to_numpy(dtype=np.float64)
    f_hcl = np.interp(z, alt_ref, cl_df["HCl"].to_numpy(dtype=np.float64))
    f_cl = np.interp(z, alt_ref, cl_df["Cl"].to_numpy(dtype=np.float64))
    f_cl2 = np.interp(z, alt_ref, cl_df["Cl2"].to_numpy(dtype=np.float64))

    return float(cly_pei) * f_cl, float(cly_pei) * f_hcl, float(cly_pei) * f_cl2


@dataclass
class LaunchScenarioSpec:
    """
    A simple description of one launch future we want to test.

    Example questions this supports:
    - What if megaconstellation kerosene launches triple?
    - What if heavy-lift fleets switch toward methane?
    - What if solid-rocket activity rises sharply?
    """

    scenario_id: str
    name: str
    description: str
    fuel_multipliers: dict[str, float]
    additional_methane_propellant_tons: float = 0.0
    reentry_ablatable_multiplier: float = 1.0


# Five benchmark futures used in Notebook 05
DEFAULT_SCENARIOS: list[LaunchScenarioSpec] = [
    LaunchScenarioSpec(
        scenario_id="S0_Baseline_2022",
        name="2022 Historical Baseline (Barker et al., 2024)",
        description=(
            "Observed 2022 global launch fleet (186 launches: 112 Kerosene, "
            "40 Hypergolic, 32 Solid, 1 Hydrogen, 1 Methane; 4,929 t reentry mass)."
        ),
        fuel_multipliers={
            "Kerosene": 1.0,
            "Solid": 1.0,
            "Hypergolic": 1.0,
            "Hydrogen": 1.0,
            "Methane": 1.0,
        },
        additional_methane_propellant_tons=0.0,
        reentry_ablatable_multiplier=1.0,
    ),
    LaunchScenarioSpec(
        scenario_id="S1_Megaconstellation_3x_Kerosene",
        name="3x Kerosene Megaconstellation Expansion",
        description=(
            "Triples RP-1/Kerosene launch activity (Falcon 9 / Soyuz-class megaconstellation "
            "deployment) and triples reentry ablation, holding legacy Hypergolic/Solid constant."
        ),
        fuel_multipliers={
            "Kerosene": 3.0,
            "Solid": 1.0,
            "Hypergolic": 1.0,
            "Hydrogen": 1.0,
            "Methane": 1.0,
        },
        additional_methane_propellant_tons=0.0,
        reentry_ablatable_multiplier=3.0,
    ),
    LaunchScenarioSpec(
        scenario_id="S2_HeavyLift_Methane_Transition",
        name="Next-Gen Heavy-Lift Methalox Transition",
        description=(
            "Replaces Kerosene expansion (0.5x 2022 RP-1) with 120,000 metric tons/yr of "
            "CH4/LOX (Methane) propellant (equivalent to ~1.5x total 2022 global propellant mass), "
            "testing BC mitigation (PEI_BC = 5 vs 22 g/kg) against elevated H2O injection."
        ),
        fuel_multipliers={
            "Kerosene": 0.5,
            "Solid": 1.0,
            "Hypergolic": 0.8,
            "Hydrogen": 1.5,
            "Methane": 1.0,
        },
        additional_methane_propellant_tons=120_000.0,
        reentry_ablatable_multiplier=2.5,
    ),
    LaunchScenarioSpec(
        scenario_id="S3_Solid_SRB_Surge",
        name="Solid Rocket Motor & Defense/Tourism Surge (3x Solid)",
        description=(
            "Triples Solid rocket motor propellant burn along with 1.5x Kerosene, "
            "isolating stratospheric Al2O3 alumina and reactive chlorine (Cl, HCl, Cl2) injection."
        ),
        fuel_multipliers={
            "Kerosene": 1.5,
            "Solid": 3.0,
            "Hypergolic": 1.0,
            "Hydrogen": 1.0,
            "Methane": 2.0,
        },
        additional_methane_propellant_tons=0.0,
        reentry_ablatable_multiplier=1.5,
    ),
    LaunchScenarioSpec(
        scenario_id="S4_Maloney_10Gg_BC_Benchmark",
        name="Maloney et al. (2022) 10 Gg/yr BC Equivalent Fleet",
        description=(
            "High-growth hydrocarbon fleet scaled so altitude-resolved afterburning Black Carbon "
            "emissions reach the ~10 Gg/yr (10,000 metric tons/yr) benchmark simulated in "
            "Maloney et al. (2022) CESM2/WACCM6."
        ),
        fuel_multipliers={
            "Kerosene": 15.8,
            "Solid": 3.0,
            "Hypergolic": 2.0,
            "Hydrogen": 2.0,
            "Methane": 5.0,
        },
        additional_methane_propellant_tons=50_000.0,
        reentry_ablatable_multiplier=8.0,
    ),
]


def compute_2022_baseline_propellant_by_fuel(
    datasets_dir: Optional[io.Path] = None,
) -> dict[str, float]:
    """Calculate 2022 fuel burned (metric tons) by propellant type from the Barker inventory."""
    launch_ds = io.load_barker_launch_activity(datasets_dir)
    rockets_ds = io.load_barker_rocket_attributes(datasets_dir)
    pei_df = io.load_barker_emission_indices(datasets_dir)

    from .emissions import build_vehicle_emission_profile

    veh_df = build_vehicle_emission_profile(rockets_ds, pei_df)
    l_df = launch_ds.to_dataframe().reset_index(drop=True)
    l_df["Rocket_Name"] = l_df["Rocket_Name"].astype(str).str.strip()
    l_df["Year"] = l_df["Date"].astype(str).str.slice(0, 4).astype(int)
    l_2022 = l_df[l_df["Year"] == 2022].merge(veh_df, on="Rocket_Name", how="left")

    fuels = ["Kerosene", "Solid", "Hypergolic", "Hydrogen", "Methane"]
    # Lexicon: Prop_{fuel}_tons columns come from build_vehicle_emission_profile; sum over 2022 launches.
    return {f: float(l_2022[f"Prop_{f}_tons"].sum()) for f in fuels}


def simulate_scenario_vertical_emissions(
    scenario: LaunchScenarioSpec,
    levels: int = 47,
    datasets_dir: Optional[io.Path] = None,
) -> xr.Dataset:
    """
    Estimate yearly emissions by altitude for one launch scenario.

    Steps:
    1) Start from 2022 fuel use by propellant type.
    2) Scale fuels up/down for the chosen future.
    3) Spread that fuel across altitude using the Ross & Sheaffer burn curve.
    4) Apply altitude-dependent afterburning chemistry.
    """
    grid_df = io.load_geoschem_vertical_grid(levels=levels, datasets_dir=datasets_dir)
    pei_df = io.load_barker_emission_indices(datasets_dir=datasets_dir).set_index("Fuel Type")
    cl_df = io.load_barker_chlorine_partitioning(datasets_dir=datasets_dir)
    base_prop_2022 = compute_2022_baseline_propellant_by_fuel(datasets_dir=datasets_dir)

    z_low = grid_df["z_lower_km"].to_numpy(dtype=np.float64)
    z_mid = grid_df["z_mid_km"].to_numpy(dtype=np.float64)
    z_high = grid_df["z_upper_km"].to_numpy(dtype=np.float64)
    nlev = len(z_mid)

    # Where each fuel typically burns during ascent
    burn_windows_km = {
        "Solid": (0.0, 55.0),
        "Kerosene": (0.0, 80.581),
        "Hypergolic": (0.0, 80.581),
        "Hydrogen": (0.0, 80.581),
        "Methane": (0.0, 80.581),
    }

    # Accumulators for each pollutant by altitude layer
    prop_layer_tons = np.zeros(nlev)
    bc_tons = np.zeros(nlev)
    bc_uncorr_tons = np.zeros(nlev)
    h2o_tons = np.zeros(nlev)
    co_tons = np.zeros(nlev)
    co2_tons = np.zeros(nlev)
    nox_thermal_tons = np.zeros(nlev)
    nox_fuel_tons = np.zeros(nlev)
    al2o3_launch_tons = np.zeros(nlev)
    cl_tons = np.zeros(nlev)
    hcl_tons = np.zeros(nlev)
    cl2_tons = np.zeros(nlev)

    for fuel, base_tons in base_prop_2022.items():
        mult = scenario.fuel_multipliers.get(fuel, 1.0)
        fuel_tons = base_tons * mult
        if fuel == "Methane":
            fuel_tons += scenario.additional_methane_propellant_tons
        if fuel_tons <= 0:
            continue

        z_start, z_end = burn_windows_km[fuel]
        # About 79% of ascent propellant is burned below the ~80.6 km model top
        ross_edge, _, ross_cum = get_ross_sheaffer_profile()
        in_model_share = (
            float(np.interp(min(z_end, 80.581), ross_edge, ross_cum)) / 100.0
            if z_end >= 80.0
            else 1.0
        )
        layer_frac = interpolate_propellant_fraction_on_grid(z_low, z_high, z_start, z_end)
        layer_fuel_tons = fuel_tons * in_model_share * layer_frac
        prop_layer_tons += layer_fuel_tons

        row_pei = pei_df.loc[fuel]
        # Convert g/kg emission indices into metric tons of pollutant
        ei_bc = calculate_bc_ei(z_mid, float(row_pei["BC"]))
        ei_nox_th = calculate_thermal_nox_ei(z_mid)
        ei_co, ei_co2 = calculate_co_co2_ei(z_mid, float(row_pei["CO"]), float(row_pei["CO2"]))
        ei_h2o = calculate_h2o_ei(float(row_pei["H2O"]), float(row_pei["H2"]))
        ei_cl, ei_hcl, ei_cl2 = calculate_chlorine_ei(z_mid, float(row_pei["Cly"]), cl_df=cl_df)

        bc_tons += layer_fuel_tons * ei_bc * 1e-3
        bc_uncorr_tons += layer_fuel_tons * float(row_pei["BC"]) * 1e-3
        h2o_tons += layer_fuel_tons * ei_h2o * 1e-3
        co_tons += layer_fuel_tons * ei_co * 1e-3
        co2_tons += layer_fuel_tons * ei_co2 * 1e-3
        nox_thermal_tons += layer_fuel_tons * ei_nox_th * 1e-3
        nox_fuel_tons += layer_fuel_tons * float(row_pei["NOx"]) * 1e-3
        al2o3_launch_tons += layer_fuel_tons * float(row_pei["Al2O3"]) * 1e-3
        cl_tons += layer_fuel_tons * ei_cl * 1e-3
        hcl_tons += layer_fuel_tons * ei_hcl * 1e-3
        cl2_tons += layer_fuel_tons * ei_cl2 * 1e-3

    # Re-entering hardware ablates mostly in the upper mesosphere (~60-80 km)
    reentry_mask = z_mid >= 60.0
    n_reentry_layers = max(int(np.sum(reentry_mask)), 1)
    reentry_al_tons = np.zeros(nlev)
    reentry_nox_tons = np.zeros(nlev)
    reentry_al_tons[reentry_mask] = (1480.0 * scenario.reentry_ablatable_multiplier) / n_reentry_layers
    reentry_nox_tons[reentry_mask] = (860.0 * scenario.reentry_ablatable_multiplier) / n_reentry_layers

    ds = xr.Dataset(
        {
            "propellant_burned_tons": ("lev", prop_layer_tons, {"units": "metric_tons/yr"}),
            "bc_tons": ("lev", bc_tons, {"units": "metric_tons/yr", "long_name": "Afterburning-corrected Black Carbon"}),
            "bc_primary_uncorrected_tons": ("lev", bc_uncorr_tons, {"units": "metric_tons/yr", "long_name": "Primary Black Carbon without afterburning"}),
            "h2o_tons": ("lev", h2o_tons, {"units": "metric_tons/yr", "long_name": "Water vapor (including oxidized H2)"}),
            "co_tons": ("lev", co_tons, {"units": "metric_tons/yr"}),
            "co2_tons": ("lev", co2_tons, {"units": "metric_tons/yr"}),
            "nox_thermal_tons": ("lev", nox_thermal_tons, {"units": "metric_tons/yr"}),
            "nox_fuel_tons": ("lev", nox_fuel_tons, {"units": "metric_tons/yr"}),
            "reentry_nox_tons": ("lev", reentry_nox_tons, {"units": "metric_tons/yr"}),
            "al2o3_launch_tons": ("lev", al2o3_launch_tons, {"units": "metric_tons/yr"}),
            "al2o3_reentry_tons": ("lev", reentry_al_tons, {"units": "metric_tons/yr"}),
            "cl_tons": ("lev", cl_tons, {"units": "metric_tons/yr"}),
            "hcl_tons": ("lev", hcl_tons, {"units": "metric_tons/yr"}),
            "cl2_tons": ("lev", cl2_tons, {"units": "metric_tons/yr"}),
        },
        coords={
            "lev": grid_df["lev"].to_numpy(),
            "z_lower_km": ("lev", z_low, {"units": "km"}),
            "z_mid_km": ("lev", z_mid, {"units": "km"}),
            "z_upper_km": ("lev", z_high, {"units": "km"}),
            "dz_km": ("lev", grid_df["dz_km"].to_numpy(), {"units": "km"}),
        },
        attrs={
            "scenario_id": scenario.scenario_id,
            "scenario_name": scenario.name,
            "scenario_description": scenario.description,
            "methodology_reference": "Barker et al. (2024) Earth's Future; National Academies (2021); Ross & Sheaffer (2014)",
        },
    )
    # Lexicon: fuel_multipliers scale 2022 tons; layer_fuel_tons * ei * 1e-3 = pollutant tons/yr/layer.
    #          bc_tons uses afterburning EI_BC(z); bc_primary_uncorrected_tons uses raw PEI_BC.
    #          reentry_* arrays place ablated alumina/NOx only where z_mid_km >= 60.
    return ds


def evaluate_scenario_suite(
    scenarios: Optional[list[LaunchScenarioSpec]] = None,
    levels: int = 47,
    datasets_dir: Optional[io.Path] = None,
) -> tuple[dict[str, xr.Dataset], pd.DataFrame]:
    """
    Run all default scenarios and summarize key totals.

    Focuses especially on the stratosphere/mesosphere (altitude >= 15 km),
    where rocket emissions can persist longer than near the surface.
    """
    if scenarios is None:
        scenarios = DEFAULT_SCENARIOS

    datasets_by_id: dict[str, xr.Dataset] = {}
    rows = []

    for sc in scenarios:
        ds = simulate_scenario_vertical_emissions(sc, levels=levels, datasets_dir=datasets_dir)
        datasets_by_id[sc.scenario_id] = ds

        strat_mask = ds["z_mid_km"] >= 15.0
        ds_strat = ds.sel(lev=strat_mask)

        rows.append(
            {
                "Scenario_ID": sc.scenario_id,
                "Scenario_Name": sc.name,
                "Total_Propellant_tons": float(ds["propellant_burned_tons"].sum()),
                "Total_BC_Afterburned_tons": float(ds["bc_tons"].sum()),
                "Stratospheric_BC_z15km_tons": float(ds_strat["bc_tons"].sum()),
                "Primary_BC_Uncorrected_tons": float(ds["bc_primary_uncorrected_tons"].sum()),
                "Stratospheric_H2O_z15km_tons": float(ds_strat["h2o_tons"].sum()),
                "Stratospheric_Al2O3_Launch_tons": float(ds_strat["al2o3_launch_tons"].sum()),
                "Mesospheric_Al2O3_Reentry_tons": float(ds["al2o3_reentry_tons"].sum()),
                "Stratospheric_Cly_tons": float(
                    (ds_strat["cl_tons"] + ds_strat["hcl_tons"] + ds_strat["cl2_tons"]).sum()
                ),
                "Strat_Meso_NOx_Total_tons": float(
                    (ds_strat["nox_thermal_tons"] + ds_strat["nox_fuel_tons"] + ds_strat["reentry_nox_tons"]).sum()
                ),
            }
        )

    # Lexicon: datasets_by_id[scenario_id] = vertical Dataset; strat_mask keeps z_mid_km >= 15 km.
    #          summary DataFrame holds yearly totals used by the Maloney bridge and Notebook 05.
    return datasets_by_id, pd.DataFrame(rows)
