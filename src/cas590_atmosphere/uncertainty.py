"""Check which conclusions survive alternative ways to summarize observations and emissions."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import io, visualization

MASS_COLUMNS = {
    "BC": "final_C_kg", "elemental_Cl": "reported_elemental_cl_kg",
    "H2O": "final_H2O_kg", "NO": "final_NO_kg", "Al2O3": "final_AL2O3_kg",
}


def block_slope_interval(
    year: np.ndarray, values: np.ndarray, *, block: int = 4, draws: int = 4000, seed: int = 590,
) -> tuple[float, float, float]:
    """Resample groups of consecutive annual residuals to retain short-term variability."""
    year, values = np.asarray(year, dtype=float), np.asarray(values, dtype=float)
    if (year.shape != values.shape or year.ndim != 1 or len(year) < 2 * block or block < 1 or draws < 1
            or not np.isfinite(values).all() or not (np.diff(year) == 1).all()):
        raise ValueError("Block resampling requires a complete consecutive annual series and at least two blocks")
    x = year - year.mean()
    slope = (x @ values) / (x @ x)
    fit = values.mean() + slope * x
    residuals = values - fit
    rng = np.random.default_rng(seed)
    starts = rng.integers(0, len(year), size=(draws, (len(year) + block - 1) // block))
    idx = ((starts[..., None] + np.arange(block)) % len(year)).reshape(draws, -1)[:, :len(year)]
    slopes = (fit + residuals[idx]) @ x * (10.0 / (x @ x))
    low, high = np.quantile(slopes, [0.025, 0.975])
    # Lexicon: the interval is conditional on the linear trend model and chosen block length.
    return float(slope * 10), float(low), float(high)


def historical_sensitivity(october: pd.DataFrame) -> pd.DataFrame:
    """Compare October trend estimates across latitude bands and time windows."""
    rows = []
    primary = october.loc[october["region"].eq("antarctic_60_80S")]
    series = {f"{region}_ozone": (data, "ozone_du", "DU/decade") for region, data in october.groupby("region")}
    series["antarctic_eesc"] = (primary, "eesc_ppt", "ppt/decade")
    for metric, (data, column, units) in series.items():
        for start, end in [(2002, 2024), (1992, 2024), (2005, 2024)]:
            part = data.loc[data["year"].between(start, end)].sort_values("year")
            for block in (3, 5):
                slope, low, high = block_slope_interval(part["year"], part[column], block=block)
                rows.append((metric, start, end, len(part), block, units, slope, low, high))
    # Lexicon: window and block_years expose assumptions rather than choosing a favorable fit.
    return pd.DataFrame(rows, columns=[
        "metric", "start_year", "end_year", "n_years", "block_years",
        "unit", "slope_per_decade", "p025", "p975",
    ])


def profile_matrix(
    profile: pd.DataFrame, launch_tags: pd.Index, cutoff_km: float, top_km: float | None = 80,
    *, vertical_rule: str = "center",
) -> pd.DataFrame:
    """Sum reported cell masses over a fixed geometric height window for each launch."""
    lo, hi = profile["altitude_lower_km"], profile["altitude_upper_km"]
    if not (np.isfinite(lo) & np.isfinite(hi) & hi.gt(lo)).all():
        raise ValueError("IGEL profile data require finite, increasing cell edges")
    mid = (lo + hi) / 2
    if vertical_rule == "center":
        keep = mid >= cutoff_km
        if top_km is not None:
            keep &= mid <= top_km
        fraction = keep.astype(float)
    elif vertical_rule == "fraction":
        top = hi if top_km is None else hi.clip(upper=top_km)
        fraction = (top - lo.clip(lower=cutoff_km)).clip(lower=0) / (hi - lo)
    else:
        raise ValueError(f"Unknown vertical accounting rule: {vertical_rule}")
    reported = profile[list(MASS_COLUMNS.values())].rename(columns={v: k for k, v in MASS_COLUMNS.items()})
    if not ((np.isfinite(reported) & reported.ge(0)) | reported.isna()).all().all():
        raise ValueError("Emission masses must be finite and nonnegative or unreported")
    # Keep an explicit zero only if this launch reports the species elsewhere in its profile.
    mass = reported.mul(fraction, axis=0).groupby(profile["launch_tag"]).sum(min_count=1)
    # Lexicon: mass is kg per modeled launch; NaN means the inventory did not report this species.
    return mass.reindex(launch_tags)


def fleet_weights_matrix(weights: pd.DataFrame, launch_tags: pd.Index) -> pd.DataFrame:
    """Check that the saved scenario weights refer to the same launch catalog."""
    if weights[["scenario", "launch_tag", "weight"]].isna().any().any():
        raise ValueError("Scenario and launch labels and weights must be present in recorded rows")
    weight = weights.pivot(index="scenario", columns="launch_tag", values="weight").fillna(0.0)
    if (set(weight.columns) - set(launch_tags) or "baseline" not in weight.index
            or not np.isfinite(weight.to_numpy()).all() or weight.lt(0).any().any()):
        raise ValueError("Scenario weights do not match the launch catalog")
    weight = weight.reindex(columns=launch_tags, fill_value=0.0)
    if not np.allclose(weight.loc["baseline"], 1.0) or not weight.sum(axis=1).gt(0).all():
        raise ValueError("Baseline must include the complete inventory, and each scenario must be nonempty")
    # Lexicon: each weight is a launch equivalent, not a count of predicted launches.
    return weight


def _weighted_reported(weights: pd.DataFrame, table: pd.DataFrame) -> pd.DataFrame:
    """Sum reported masses without mistaking an entirely unreported species for zero."""
    sums = weights @ table.fillna(0)
    return sums.where((weights @ table.notna().astype(float)) > 0)


def altitude_sensitivity(weights: pd.DataFrame, profile: pd.DataFrame) -> pd.DataFrame:
    """Replay the same scenarios with different height cutoffs and upper-domain choices."""
    rows = []
    for cutoff in (10, 15, 20):
        for top in (80, None):
            for rule in ("center", "fraction"):
                per_launch = profile_matrix(profile, weights.columns, cutoff, top, vertical_rule=rule)
                reported = _weighted_reported(weights, per_launch)
                for scenario, species_mass in reported.iterrows():
                    for species, mass in species_mass.items():
                        base = reported.loc["baseline", species]
                        rows.append((scenario, species, cutoff, top, rule, mass, mass / base if base > 0 else np.nan))
    # Lexicon: cutoff/top define height, not the physical stratosphere; missing top means no truncation.
    return pd.DataFrame(rows, columns=[
        "scenario", "species", "height_cutoff_km", "upper_cutoff_km", "boundary_rule", "reported_mass_kg", "ratio_to_baseline",
    ])


def emission_parameter_sensitivity(
    weights: pd.DataFrame, per_launch: pd.DataFrame, launches: pd.DataFrame, *, draws: int = 3000, seed: int = 591,
) -> pd.DataFrame:
    """Run a reproducible stress test of declared, illustrative emission and activity ranges."""
    launches = launches.set_index("launch_tag").loc[weights.columns]
    per_launch = per_launch.reindex(weights.columns)
    propellant = launches["modeled_propellant_use_kg"].to_numpy()
    vehicle, categories = pd.factorize(launches["vehicle"], sort=True)
    rng = np.random.default_rng(seed)
    species_scale = rng.uniform(0.75, 1.25, size=(draws, per_launch.shape[1]))
    vehicle_emission = rng.uniform(0.9, 1.1, size=(draws, len(categories)))[:, vehicle]
    vehicle_activity = rng.uniform(0.8, 1.2, size=(draws, len(categories)))[:, vehicle]
    initial = weights.loc["baseline"].to_numpy()
    base = (vehicle_emission * initial) @ per_launch.fillna(0).to_numpy() * species_scale
    rows = []
    for scenario, row in weights.iterrows():
        w = row.to_numpy()
        if np.array_equal(w, initial):
            sampled = base
            normalization = "same inventory weights"
        else:
            chosen = w * vehicle_activity
            if np.isclose(w @ propellant, initial @ propellant):
                chosen *= ((w @ propellant) / (chosen @ propellant))[:, None]
                normalization = "matched modeled propellant held"
            elif np.isclose(w.sum(), initial.sum()):
                chosen *= (w.sum() / chosen.sum(axis=1))[:, None]
                normalization = "matched launch equivalents held"
            else:
                normalization = "vary vehicle activity about scenario weights"
            sampled = (vehicle_emission * chosen) @ per_launch.fillna(0).to_numpy() * species_scale
        for i, species in enumerate(per_launch):
            if not (per_launch[species].notna().to_numpy() & (w > 0)).any():
                quantiles, ratios = [np.nan] * 3, [np.nan] * 3
            else:
                quantiles = np.quantile(sampled[:, i], [0.025, 0.5, 0.975])
                ratios = np.quantile(sampled[:, i] / base[:, i], [0.025, 0.5, 0.975]) if (base[:, i] > 0).all() else [np.nan] * 3
            rows.append((scenario, species, normalization, draws, *quantiles, *ratios))
    # Lexicon: these quantiles come from declared perturbations, not measured error probabilities.
    return pd.DataFrame(rows, columns=[
        "scenario", "species", "activity_constraint", "draws", "mass_p025_kg", "mass_p50_kg", "mass_p975_kg",
        "ratio_p025", "ratio_p50", "ratio_p975",
    ])


def run_validation(root: Path | None = None) -> dict[str, pd.DataFrame]:
    """Save observational, numerical, parameter, and structural checks."""
    root = io.get_project_root() if root is None else root
    base = root / "data/interim/final_inputs"
    outputs = root / "outputs/tables"
    launches = pd.read_csv(base / "igel_2024_launches.csv").sort_values("launch_tag")
    profile = pd.read_csv(base / "igel_2024_final_by_altitude.csv")
    weights = fleet_weights_matrix(pd.read_csv(outputs / "10_scenario_fleet_weights.csv"), pd.Index(launches["launch_tag"]))
    comparison = pd.read_csv(outputs / "10_scenario_summary.csv")
    per_launch = profile_matrix(profile, weights.columns, 15)
    replay = _weighted_reported(weights, per_launch)
    if set(comparison["scenario"]) != set(replay.index) or set(comparison["species"]) != set(replay.columns):
        raise ValueError("Scenario and species labels must match between the profile replay and Notebook 10")
    nominal = comparison.pivot(index="scenario", columns="species", values="mass_kg").reindex_like(replay)
    if not ((np.isfinite(replay) & replay.ge(0)) | replay.isna()).all().all():
        raise ValueError("Replayed inventory totals must be nonnegative and finite or missing")
    agreement = pd.DataFrame(
        np.isclose(nominal, replay, atol=1e-5, rtol=1e-8, equal_nan=True), index=replay.index, columns=replay.columns,
    )
    replay_checks = (
        (replay - nominal).rename_axis(columns="species").stack(future_stack=True).rename("kg_difference")
        .to_frame().join(agreement.rename_axis(columns="species").stack(future_stack=True).rename("agrees_with_nb10"))
        .reset_index()
    )
    if not agreement.all().all():
        raise ValueError("Notebook 10 scenario totals do not reconcile with the independent profile replay")
    coverage = (weights @ per_launch.notna().astype(float)).div(weights.sum(axis=1), axis=0)
    nominal_coverage = comparison.pivot(index="scenario", columns="species", values="coverage_fraction").reindex_like(coverage)
    coverage_replay = (coverage - nominal_coverage).rename_axis(columns="species").stack(future_stack=True)
    if not np.isclose(coverage_replay, 0.0, atol=1e-8, rtol=0.0).all():
        raise ValueError("Notebook 10 reporting coverage does not match the independent profile replay")
    replay_checks = replay_checks.merge(
        coverage_replay.rename("coverage_fraction_difference").reset_index(), on=["scenario", "species"], validate="one_to_one",
    )

    recorded = comparison.groupby("scenario")[["propellant_kg", "launch_equivalents"]].agg(["first", "nunique"])
    if not recorded.xs("nunique", axis=1, level=1).eq(1).all().all():
        raise ValueError("Notebook 10 propellant and launch totals must be present and identical across species")
    consumed = launches.set_index("launch_tag")["modeled_propellant_use_kg"]
    checks = pd.DataFrame({"launch_equivalents": weights.sum(axis=1), "propellant_kg": weights @ consumed})
    for label in checks.columns.tolist():
        checks[f"saved_{label}"] = recorded[(label, "first")]
        checks[f"{label}_agrees"] = np.isclose(checks[label], checks[f"saved_{label}"], rtol=1e-8, atol=1e-5)
        if not checks[f"{label}_agrees"].all():
            raise ValueError(f"Notebook 10 {label} does not match the scenario weights")

    grid = pd.read_csv(base / "igel_2024_grid_mass_checks.csv")
    grid_totals = grid.loc[grid["species"].eq("TOTAL_ALL_SPECIES")].copy()
    grid_totals["relative_discrepancy"] = grid_totals["difference_kg"] / grid_totals["grid_report_kg"]
    if len(grid_totals) != 2 or not (grid_totals["relative_discrepancy"].abs() < 1e-8).all():
        raise ValueError("The two IGEL treatments must independently reconcile to the published grid reports")
    october = pd.read_csv(outputs / "08_october_ozone_eesc.csv")
    benchmark = pd.read_csv(outputs / "11_published_benchmarks.csv")
    benchmark_spread = benchmark[[
        "study", "case", "latitude_domain", "season", "response_du", "response_pct",
        "reported_variability_du", "ci95_lower_pct", "ci95_upper_pct", "variability_note",
    ]].copy()
    benchmark_spread["transfer_to_igel"] = False
    ledger = pd.DataFrame([
        ("parameter", "Inventory: ±25% shared species mass, ±10% vehicle mass and ±20% vehicle activity; uniform stress-test draws.",
         "Illustrative ranges; does not resolve unreported species."),
        ("numerical", "Replayed nominal scenario weights on launch-profile masses; compared IGEL profile sums with grid reports.",
         "Tests bookkeeping; not physical model validation or a direct NetCDF rate integration."),
        ("observational", "October ozone slopes resampled in 3- and 5-year blocks and compared across bands/windows.",
         "Intervals are conditional on trend form; observing-system and retrieval errors are not quantified here."),
        ("structural", "Replayed 10/15/20 km cutoffs with/without an 80 km ceiling using bin center and fractional overlap.",
         "Ascent-only; altitude is not a tropopause mask. No compatible coefficient for scenario-specific ozone responses."),
        ("published_response", "Retained published case-specific spread or interval without putting different metrics on one error scale.",
         "Applies to the original experiment only; cannot propagate to modern fleet ozone without a matched forcing experiment."),
    ], columns=["kind", "test", "limit"])
    tables = {
        "12_october_trend_sensitivity": historical_sensitivity(october),
        "12_scenario_parameter_sensitivity": emission_parameter_sensitivity(weights, per_launch, launches),
        "12_altitude_sensitivity": altitude_sensitivity(weights, profile),
        "12_scenario_mass_replay": replay_checks,
        "12_scenario_activity_replay": checks.reset_index(),
        "12_igel_numerical_reconciliation": grid_totals, "12_uncertainty_ledger": ledger,
        "12_published_response_uncertainty": benchmark_spread,
    }
    for name, table in tables.items():
        table.to_csv(outputs / f"{name}.csv", index=False)
    visualization.plot_uncertainty_checks(tables, root / "outputs/figures")
    # Lexicon: each table isolates a type of uncertainty; none is a forecast error bar.
    return tables
