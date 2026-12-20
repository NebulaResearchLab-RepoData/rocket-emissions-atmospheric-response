"""Use IGEL final profiles for reported 2024 ascent emissions and controlled fleet experiments."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import io, preprocessing, uncertainty

ENGINE_FUEL = {
    **dict.fromkeys(("BE-4", "Raptor_2_SL", "Raptor_2_Vac"), "methane"),
    **dict.fromkeys(("GEM_63", "GEM_63_XL", "P120C", "SRB-A3"), "solid"),
    **dict.fromkeys(("LE-5B-2", "LE-7A", "LE-9", "RL-10B-2", "RL-10C-1-1", "RS-68A",
                     "Vinci", "Vulcain_2.1_R62", "YF-75", "YF-75D", "YF-77"), "hydrogen"),
    **dict.fromkeys(("YF-20C", "YF-24E", "YF-40B"), "hypergolic"),
    **dict.fromkeys(("Merlin_1D_SL", "Merlin_1D_Vac", "RD-0110", "RD-0124", "RD-107A", "RD-108A",
                     "RD-191", "Rutherford_SL", "Rutherford_Vac", "YF-100F", "YF-115"), "kerosene"),
}
PRIMARY_SPECIES = {"C": "BC", "H2O": "H2O", "NO": "NO", "AL2O3": "Al2O3"}
FIRST, TOP = 15, 80


def load_fleet(root: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Join the prepared launch and engine catalogs without inferring engine fuel from exhaust."""
    data = root / "data/interim/final_inputs"
    launches = pd.read_csv(data / "igel_2024_launches.csv").set_index("launch_tag", verify_integrity=True).sort_index()
    engines = pd.read_csv(data / "igel_2024_engine_propellant.csv")
    profile = pd.read_csv(data / "igel_2024_final_by_altitude.csv")
    if set(engines["launch_tag"]) != set(launches.index) or set(profile["launch_tag"]) != set(launches.index):
        raise ValueError("Launch tags disagree between catalog, engines and final profiles")
    engines["fuel_family"] = engines["engine"].map(ENGINE_FUEL)
    if engines["fuel_family"].isna().any():
        raise ValueError(f"No reviewed fuel label for {engines.loc[engines['fuel_family'].isna(), 'engine'].unique()}")
    parts = engines.pivot_table(index="launch_tag", columns="fuel_family", values="propellant_kg", aggfunc="sum",
                                fill_value=0).reindex(launches.index)
    if not np.allclose(parts.sum(axis=1), launches["modeled_propellant_use_kg"], atol=1e-5, rtol=1e-9):
        raise ValueError("Engine propellant does not reconcile to the launch inventory")
    launches["dominant_fuel"] = parts.idxmax(axis=1)
    launches["solid_participation"] = parts["solid"].gt(0)
    launches["fuel_configuration"] = parts.gt(0).apply(lambda row: "+".join(row.index[row]), axis=1)
    # Lexicon: dominant fuel uses the largest modeled propellant subtotal; mixed vehicles retain all fuel labels.
    return launches, engines, profile


def grouped_comparison(launches: pd.DataFrame, levels: pd.DataFrame, group: str) -> pd.DataFrame:
    """Compare reported-only emissions with denominators from the same reporting launches."""
    results = []
    for label, rows in launches.groupby(group):
        propellant = rows["modeled_propellant_use_kg"]
        for species in levels.columns:
            mass = levels.loc[rows.index, species]
            observed = mass.notna()
            known_prop = propellant.loc[observed].sum()
            total = mass.sum(min_count=1)
            results.append((label, species, len(rows), int(observed.sum()), observed.mean(), total,
                            mass.mean(), 1000 * total / known_prop if known_prop > 0 else np.nan))
    # Lexicon: g/kg is reported mass (g) divided by modeled propellant (kg) for launches reporting that species.
    return pd.DataFrame(results, columns=[
        group, "species", "launches", "reporting_launches", "coverage_fraction", "reported_mass_kg",
        "kg_per_reporting_launch", "reported_g_per_kg_modeled_propellant",
    ])


def engine_reference(engines: pd.DataFrame, source: Path) -> pd.DataFrame:
    """Translate published engine-index mass fractions into primary emission indices."""
    rows = []
    for engine, part in engines.groupby("engine"):
        indices = pd.read_csv(source / "IGEL_2024/input_data/engine_data" / f"{engine}_primary_exhaust_indices.csv")
        # Keep the original engine-index species as well as a readable key for a few key species.
        for name, fraction in indices[["Species", "Absolute_Mass_Fraction"]].itertuples(index=False, name=None):
            ei = 1000 * fraction
            chlorine_fraction = preprocessing.igel_chlorine_mass_fraction(name)
            rows.append((engine, part["fuel_family"].iloc[0], part["launch_tag"].nunique(),
                         part["propellant_kg"].sum(), name, PRIMARY_SPECIES.get(name, name), ei,
                         ei * chlorine_fraction if chlorine_fraction > 0 else np.nan))
    # Lexicon: these are pre-plume indices, not apportioned final-emission masses or measurements.
    return pd.DataFrame(rows, columns=[
        "engine", "fuel_family", "launches", "modeled_propellant_kg", "source_species", "species", "primary_ei_g_per_kg",
        "elemental_cl_component_g_per_kg",
    ])


def build_weights(launches: pd.DataFrame) -> pd.DataFrame:
    """Build paired changes in count and fuel mix around the same 2024 inventory."""
    base = pd.Series(1.0, index=launches.index)
    methane = launches["starship_test_flight"]
    kerosene = launches["dominant_fuel"].eq("kerosene") & ~launches["solid_participation"]
    solid = launches["solid_participation"]
    if not methane.any() or not kerosene.any() or not solid.any():
        raise ValueError("The reviewed fleet composition is missing a target stratum")
    shift = 0.1 * kerosene.sum()
    shifted = base.copy()
    shifted.loc[kerosene] *= 0.9
    shifted.loc[methane] += shift / methane.sum()
    prop = launches["modeled_propellant_use_kg"]
    prop_matched = shifted * (base @ prop) / (shifted @ prop)
    out = pd.DataFrame({
        "baseline": base, "double_cadence": base * 2,
        "more_methane_heavy_lift": base + 3 * methane, "more_solid_assisted": base + solid,
        "mixed_matched_count": shifted, "mixed_matched_propellant": prop_matched,
        "redistribute_months": base, "redistribute_latitudes": base,
    }).T
    out.index.name = "scenario"
    # Lexicon: fractional launch equivalents are weights drawn from 2024 profiles, not flight schedules.
    return out


def _binned_profiles(profile: pd.DataFrame) -> pd.DataFrame:
    """Compress ascent mass into altitude bands and retain values for both above-80 km treatments."""
    z = (profile["altitude_lower_km"] + profile["altitude_upper_km"]) / 2
    labels = ["0–<10", "10–<15", "15–<20", "20–<30", "30–<50", "50–80", ">80"]
    layer = pd.cut(z, [-np.inf, 9.999999, 14.999999, 19.999999, 29.999999, 49.999999, 80, np.inf], labels=labels)
    mass = profile[list(uncertainty.MASS_COLUMNS.values())].rename(columns={v: k for k, v in uncertainty.MASS_COLUMNS.items()})
    result = mass.groupby([profile["launch_tag"], layer.rename("height_band_km")], observed=True).sum(min_count=1)
    # Lexicon: bins refer to modeled geometric altitude, not a local tropopause.
    return result.reset_index()


def scenario_fields(launches: pd.DataFrame, profile: pd.DataFrame, weights: pd.DataFrame) -> pd.DataFrame:
    """Build coarse monthly latitude-band source masses, using launch-site latitude as a stated proxy."""
    sites = pd.read_csv(io.get_completion_source_dir() / "IGEL_2024/input_data/Launch_List.csv",
                        usecols=["Launch_Tag", "Launch_Latitude"]).set_index("Launch_Tag", verify_integrity=True)
    sites = sites.reindex(launches.index)["Launch_Latitude"]
    if not sites.between(-90, 90).all():
        raise ValueError("Invalid launch-site latitude")
    month = pd.to_datetime(launches["launch_date"]).dt.month
    latitude = pd.cut(sites, [-90, -30, 0, 30, 60, 90], include_lowest=True,
                      labels=["90–30°S", "30–0°S", "0–30°N", "30–60°N", "60–90°N"])
    layers = _binned_profiles(profile).merge(pd.DataFrame({"month": month, "latitude_band": latitude}),
                                              left_on="launch_tag", right_index=True, validate="many_to_one")
    species = list(uncertainty.MASS_COLUMNS)
    rows = []
    for scenario, weight in weights.iterrows():
        weighted = layers.loc[layers["launch_tag"].map(weight).gt(0)].copy()
        weighted[species] = weighted[species].mul(weighted["launch_tag"].map(weight), axis=0)
        if scenario == "redistribute_months":
            weighted = weighted.drop(columns="month").merge(pd.DataFrame({"month": range(1, 13)}), how="cross")
            weighted[species] /= 12
        if scenario == "redistribute_latitudes":
            bands = pd.DataFrame({"latitude_band": ["30–0°S", "0–30°N", "30–60°N"]})
            weighted = weighted.drop(columns="latitude_band").merge(bands, how="cross")
            weighted[species] /= len(bands)
        for treatment in ("discard_above_80km", "retain_above_80km_in_top_band"):
            domain = weighted.copy()
            if treatment == "discard_above_80km":
                domain = domain.loc[domain["height_band_km"].ne(">80")]
            else:
                domain["height_band_km"] = domain["height_band_km"].astype("string").replace({">80": "50–80"})
            field = domain.groupby(["month", "latitude_band", "height_band_km"], observed=True)[species].sum(min_count=1)
            rows.append(field.reset_index().assign(scenario=scenario, above_80km_treatment=treatment))
    # Lexicon: masses are kg per coarse month/band cell; no trajectory, transport, or vertical evolution is inferred.
    return pd.concat(rows, ignore_index=True)


def _write(root: Path, tables: dict[str, pd.DataFrame]) -> Path:
    """Write lightweight results to the project’s existing output directories."""
    for folder in ("tables", "figures"):
        (root / "outputs" / folder).mkdir(parents=True, exist_ok=True)
    for label, table in tables.items():
        table.to_csv(root / "outputs" / "tables" / f"{label}.csv", index=False)
    return root / "outputs" / "figures"


def run_modern(root: Path) -> dict[str, pd.DataFrame]:
    """Report vehicle and fuel results per launch and per kilogram of modeled propellant."""
    launches, engines, profile = load_fleet(root)
    per_launch = uncertainty.profile_matrix(profile, launches.index, FIRST, TOP)
    whole_profile = uncertainty.profile_matrix(profile, launches.index, 0, None)
    launch_summary = launches.join(whole_profile.add_prefix("profile_")).join(per_launch.add_prefix("km15_80_"))
    profile_bands = _binned_profiles(profile).merge(
        launches[["dominant_fuel", "starship_test_flight", "vehicle"]], left_on="launch_tag", right_index=True,
    )
    vehicle = grouped_comparison(launches, per_launch, "vehicle")
    fuel = grouped_comparison(launches, per_launch, "fuel_configuration")
    tables = {"09_launch_comparison": launch_summary.reset_index(), "09_vehicle_comparison": vehicle,
              "09_fuel_comparison": fuel, "09_primary_engine_indices": engine_reference(engines, io.get_completion_source_dir()),
              "09_altitude_profiles": profile_bands}
    out = _write(root, tables)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True, layout="constrained")
    reference = profile_bands.loc[
        profile_bands["starship_test_flight"] | profile_bands["vehicle"].isin(["Falcon 9", "H3-22S", "Vulcan Centaur"])
    ]
    for ax, species in zip(axes, ("H2O", "NO"), strict=True):
        mean = reference.groupby(["height_band_km", "vehicle"], observed=True)[species].mean().unstack()
        for label in mean:
            ax.plot(mean[label], mean.index.astype(str), "o-", label=label)
        ax.set(xlabel=f"Mean {species} per modeled launch (kg)", title=f"Reported {species}")
        ax.grid(axis="x", alpha=0.25)
    axes[0].set_ylabel("Modeled height bands (km)")
    axes[-1].legend(frameon=False, loc="best", fontsize=8)
    fig.savefig(out / "09_starship_comparative_profiles.png", dpi=210)
    plt.close(fig)
    # Lexicon: mass fractions are primary engine references; altitude bands and launch statistics use final profiles.
    return tables


def run_scenarios(root: Path) -> dict[str, pd.DataFrame]:
    """Compute scenario totals and conservative coarse monthly emission fields."""
    launches, _, profile = load_fleet(root)
    weights = build_weights(launches)
    per_launch = uncertainty.profile_matrix(profile, launches.index, FIRST, TOP)
    field = scenario_fields(launches, profile, weights)
    species = list(uncertainty.MASS_COLUMNS)
    totals = []
    for scenario, weight in weights.iterrows():
        count = weight.sum()
        propellant = weight @ launches["modeled_propellant_use_kg"]
        for name in species:
            reported = per_launch[name].notna() & weight.gt(0)
            total = (per_launch.loc[reported, name] * weight.loc[reported]).sum(min_count=1)
            totals.append((scenario, name, total, weight.loc[reported].sum() / count, count, propellant))
    summary = pd.DataFrame(totals, columns=[
        "scenario", "species", "mass_kg", "coverage_fraction", "launch_equivalents", "propellant_kg",
    ])
    whole = uncertainty.profile_matrix(profile, launches.index, 0, None)
    capped = uncertainty.profile_matrix(profile, launches.index, 0, TOP)
    for method, matrix in (("retain_above_80km_in_top_band", whole), ("discard_above_80km", capped)):
        grouped = field.loc[field["above_80km_treatment"].eq(method)].groupby("scenario")[species].sum(min_count=1)
        expected = uncertainty._weighted_reported(weights, matrix).reindex_like(grouped)
        if not np.allclose(grouped, expected, rtol=1e-8, atol=1e-5, equal_nan=True):
            raise ValueError(f"Scenario field mass does not match launch profiles for {method}")
    tables = {
        "10_scenario_summary": summary,
        "10_scenario_fleet_weights": weights.T.rename_axis(index="launch_tag").reset_index().melt("launch_tag", value_name="weight"),
        "10_month_latitude_altitude_fields": field,
    }
    out = _write(root, tables)
    plot = summary.pivot(index="scenario", columns="species", values="mass_kg")
    relative = plot / plot.loc["baseline"]
    fig, ax = plt.subplots(figsize=(11, 5), layout="constrained")
    relative.plot.bar(ax=ax, width=0.8, rot=25)
    ax.axhline(1, color="0.35", ls="--", lw=1)
    ax.set(title="Reported ascent mass in controlled 2024 fleet experiments (15–80 km)",
           xlabel="", ylabel="Reported mass relative to 2024 baseline")
    ax.legend(frameon=False, ncol=5)
    fig.savefig(out / "10_fleet_experiments.png", dpi=210)
    plt.close(fig)
    # Lexicon: scenario totals use fixed 15–80 km bins; fields retain separate representations for >80 km.
    return tables
