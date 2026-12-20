"""Compare published ozone experiments without turning fleet emissions into ozone predictions."""

from __future__ import annotations

import numpy as np
import pandas as pd
import xarray as xr

from .comparisons import DEFAULT_END_YEAR, DEFAULT_START_YEAR, verify_experiment_compatibility

MALONEY = "Maloney et al. (2022)"
REVELL = "Revell et al. (2025)"
LI = "Li et al. (2026)"
DOIS = {
    MALONEY: "10.1029/2021JD036373",
    REVELL: "10.1038/s41612-025-01098-6",
    LI: "10.5194/acp-26-3621-2026",
}
MODERN_SPECIES = ("BC", "elemental_Cl", "H2O", "NO", "Al2O3")
FIXED_DOMAIN = "IGEL profile bins centered at 15–80 km; fixed height, not tropopause-relative"
PACKED_FORCINGS = (
    "forcing_bc_gg_yr", "forcing_clx_gg_yr", "forcing_h2o_gg_yr",
    "forcing_nox_gg_yr", "forcing_al2o3_gg_yr",
)


def published_ozone_benchmarks() -> pd.DataFrame:
    """Return signed ozone changes and the experiments that produced them."""
    maloney = dict(
        study=MALONEY, doi=DOIS[MALONEY], model="CESM2/WACCM6 + MAM4",
        model_domain="Surface to ~140 km (70 levels)",
        control="No rocket BC; default surface and aircraft BC, year-2000 background",
        injection_pattern="Continuous rocket BC; one grid cell near 30° N, 80° W; typical first-stage cold plume",
        injection_domain="Published 5–70 km profile; negligible below 15 km",
        treatment="BC-only",
        latitude_domain="Global (90° S–90° N)", season="annual",
        metric="total_column_ozone", source_locator="Table 1; Sections 2 and 3.5",
        metric_period="Fixed SST, after spin-up; repeating year-2000 boundary conditions",
        variability_note="Published year-to-year variability of the anomalies, not a confidence interval",
    )
    rows = [
        dict(maloney, benchmark_id=f"maloney_{mass}gg_annual", case=f"{mass} Gg/yr",
             forcing_bc_gg_yr=mass, response_du=du, reported_variability_du=spread)
        for mass, du, spread in [(10, -3.50, 1.3), (30, -9.05, 1.0), (100, -20.0, 1.2)]
    ]
    rows.extend([
        dict(maloney, benchmark_id=f"maloney_10gg_{region.lower()}",
             case="10 Gg/yr", forcing_bc_gg_yr=10.0, response_du=du,
             latitude_domain=region, season=month, source_locator="Figure 6a; Section 3.4",
             metric_period="Interactive ocean; post-spin-up monthly climatology",
             variability_note="Approximate polar value described in text; unreported interval")
        for region, month, du in [("North Pole", "June", -16.0), ("South Pole", "October", -6.0)]
    ])
    revell = dict(
        study=REVELL, doi=DOIS[REVELL], model="SOCOLv4 coupled chemistry–climate",
        model_domain="Surface to ~80 km (47 levels)",
        control="REF: no rocket launches, matched 2030 time slice",
        injection_pattern="Modified Brown 2019 fleet, 17 sites, monthly mean on the pressure grid",
        injection_domain="Launch forcing provided at 0–80 km (assumed decay above 50 km); masses as Table 1 labels them",
        treatment="ALL: Clx, H2O, NOx, BC and submicron Al2O3; no re-entry forcing",
        latitude_domain="Near-global (60° S–60° N)", season="annual",
        metric="total_column_ozone", source_locator="Results (Fig. 7–8); Table 1; Methods",
        metric_period="25 model years after 10 years of spin-up; repeating 2030 boundary conditions",
        variability_note="Authors' 95% confidence interval for the percent anomaly",
    )
    for case, launches, forcing, du, pct, lower, upper in [
        ("conservative", 884, (1.70, 4.05, 41.93, 1.35, 1.16), -0.56, -0.17, -0.48, 0.13),
        ("ambitious", 2040, (4.25, 10.13, 104.82, 3.38, 2.91), -0.95, -0.29, -0.54, -0.04),
    ]:
        rows.append(dict(
            revell, benchmark_id=f"revell_{case}_annual", case=case, launches_yr=launches,
            response_du=du, response_pct=pct, ci95_lower_pct=lower, ci95_upper_pct=upper,
            **dict(zip(PACKED_FORCINGS, forcing, strict=True)),
        ))
    rows.append(dict(
        rows[-1], benchmark_id="revell_ambitious_son",
        latitude_domain="Antarctic (60–90° S)", season="SON", response_du=np.nan,
        response_pct=-3.9, ci95_lower_pct=-9.4, ci95_upper_pct=1.6,
        source_locator="Results (spring statistic not shown in plot); Table 1; Methods; SON confirmed in Li Table 2",
    ))
    li = dict(
        study=LI, doi=DOIS[LI], model="CESM2/WACCM6-SD, MERRA-2 nudged winds and temperature",
        model_domain="Surface to ~140 km (88 levels)",
        control="Rocket1: repeating 2019 SRM Clx inventory (0.5 Gg/yr) with matched meteorology",
        injection_pattern="Brown 2019 Clx-only inventory scaled uniformly and repeated yearly; mainly tropical SRM launch emissions",
        injection_domain="Brown profile processed in WACCM6 (includes injection above stratopause); published Clx mass basis",
        treatment="SRM Clx only",
        metric="total_column_ozone", source_locator="Tables 1–2; Sections 2 and 4",
        metric_period="1997–2012 analysed after seven-year spin-up in specified dynamics",
        variability_note="Reported ± spread in Table 2; not used here as a confidence interval",
    )
    for mult, launches, annual, son in [
        (10, 970, (-0.10, -0.04, 0.02), (-0.26, -0.20, 0.08)),
        (52, 5044, (-0.59, -0.23, 0.04), (-2.60, -1.14, 0.71)),
        (120, 11640, (-1.30, -0.53, 0.08), (-6.5, -2.79, 2.00)),
    ]:
        for season, region, values in [
            ("annual", "Near-global (60° S–60° N)", annual),
            ("SON", "Antarctic (60–90° S)", son),
        ]:
            du, pct, spread = values
            rows.append(dict(
                li, benchmark_id=f"li_rocket{mult}_{season.lower()}",
                case=f"Rocket{mult}", launches_yr=launches, reference_inventory_multiplier=mult,
                forcing_clx_gg_yr=0.5 * mult, latitude_domain=region, season=season,
                response_du=du, response_pct=pct, reported_variability_du=spread,
            ))
    table = pd.DataFrame(rows)
    # Lexicon: response_du/pct = perturbed-minus-control change; ci95_* = bounds where explicitly published.
    #          forcing_* = annual experiment inputs, not an exchangeable dose or a combined mass.
    return table


def li_reference_sensitivity(multiplier: float = 21.0) -> pd.DataFrame:
    """Interpolate signed column-percent changes only within Li's matched chlorine runs."""
    if not np.isfinite(multiplier) or not 10 <= multiplier <= 120:
        raise ValueError("Li interpolation requires a multiplier inside the published 10–120× range.")
    published = published_ozone_benchmarks().query("study == @LI")
    rows = []
    for season, group in published.groupby("season", sort=False):
        x = group["reference_inventory_multiplier"].to_numpy()
        y = group["response_pct"].to_numpy()
        low = max(x[x <= multiplier])
        high = min(x[x >= multiplier])
        rows.append(dict(
            study=LI, doi=DOIS[LI], source_locator="Table 2 (simulated nodes only)",
            latitude_domain=group["latitude_domain"].iloc[0], season=season,
            metric="total_column_ozone", multiplier=multiplier,
            bracket_low_multiplier=low, bracket_high_multiplier=high,
            published_basis_clx_gg_yr=0.5 * multiplier,
            additional_relative_to_rocket1_clx_gg_yr=0.5 * (multiplier - 1),
            conditional_response_pct=np.interp(multiplier, x, y),
            status="reference_only",
            applicability="Same repeating Brown 2019 chlorine pattern, model, control and metric; not an IGEL estimate",
            method="Piecewise linear between published rounded percent changes; no uncertainty interval inferred",
        ))
    # Lexicon: x = scaled Brown inventory multiples; y = published signed change; np.interp brackets the target.
    return pd.DataFrame(rows)


def assess_scenario_applicability(summary: pd.DataFrame) -> pd.DataFrame:
    """Show reported scenario masses alongside benchmark inputs and explain why ozone cannot be estimated."""
    columns = ["scenario", "species", "mass_kg", "coverage_fraction", "launch_equivalents", "propellant_kg"]
    missing = set(columns) - set(summary.columns)
    if missing:
        raise ValueError(f"Scenario summary is missing fields: {sorted(missing)}")
    reported = summary[columns].copy()
    if (reported[["scenario", "species"]].isna().any().any()
            or reported.duplicated(["scenario", "species"]).any()
            or "baseline" not in set(reported["scenario"])):
        raise ValueError("Expected distinct scenario/species rows including a baseline.")
    for _, group in reported.groupby("scenario"):
        if set(group["species"]) != set(MODERN_SPECIES):
            raise ValueError("Each scenario must report the five common species, including missing masses.")
    for col in columns[2:]:
        values = pd.to_numeric(reported[col], errors="raise")
        known = values.dropna()
        if not (np.isfinite(known) & known.ge(0.0)).all():
            raise ValueError(f"Expected finite nonnegative values or missing values for {col}.")
        reported[col] = values
    coverage = reported["coverage_fraction"]
    if coverage.isna().any() or coverage.gt(1.0).any():
        raise ValueError("Expected coverage_fraction between 0 and 1.")

    alignments = {
        MALONEY: {"BC": ("matching_species_only", (10.0, 100.0), "BC mass")},
        REVELL: {
            "BC": ("matching_species_only", (1.70, 4.25), "BC mass; particle size prescribed"),
            "elemental_Cl": ("different_species_definition", (4.05, 10.13), "published Clx, not harmonized to elemental Cl"),
            "H2O": ("matching_species_only", (41.93, 104.82), "H2O mass"),
            "NO": ("different_species_definition", (1.35, 3.38), "NOx, not NO alone"),
            "Al2O3": ("different_species_definition", (1.16, 2.91), "submicron Al2O3, not bulk mass"),
        },
        LI: {
            "elemental_Cl": ("different_species_definition", (5.0, 60.0),
                             "published Clx mass; perturbed runs relative to Rocket1 (0.5 Gg/yr)"),
        },
    }
    design_limits = {
        MALONEY: "Fixed 15–80 km total is not the continuous 5–70 km single-cell cold-plume BC profile; aerosol properties and mixed forcing are unmatched.",
        REVELL: "Modern IGEL geography, launch timing, altitude profiles, fleet and aerosol properties do not reproduce the modified 2019 fleet and 2030 SOCOLv4 forcing.",
        LI: "The modern fleet does not reproduce the repeating Brown 2019 SRM chlorine speciation, location, vertical profile and matched nudged background; no transfer to methane exhaust.",
    }
    reference = reported.loc[reported["scenario"].eq("baseline")].set_index("species")
    rows = []
    for r in reported.itertuples(index=False):
        for study, species_info in alignments.items():
            relation, bounds, mass_basis = species_info.get(
                r.species, ("outside_experiment", (np.nan, np.nan), "Species not varied in this experiment")
            )
            reason = design_limits[study]
            if relation == "outside_experiment":
                reason = "This species was not varied. " + reason
            if pd.isna(r.mass_kg):
                reason += " No modern mass is reported."
            elif r.coverage_fraction < 1:
                reason += " Modern mass is a reported-only subtotal; incomplete species coverage is not zero emissions."
            rows.append(dict(
                scenario=r.scenario, species=r.species, study=study, doi=DOIS[study],
                mass_kg=r.mass_kg, coverage_fraction=r.coverage_fraction,
                launch_equivalents=r.launch_equivalents, propellant_kg=r.propellant_kg,
                baseline_reported_mass_kg=reference.at[r.species, "mass_kg"],
                baseline_coverage_fraction=reference.at[r.species, "coverage_fraction"],
                modern_mass_domain=FIXED_DOMAIN, forcing_relevance=relation,
                published_forcing_min_gg_yr=bounds[0], published_forcing_max_gg_yr=bounds[1],
                published_forcing_basis=mass_basis, status="not_estimable",
                ozone_change_du=np.nan, ozone_change_pct=np.nan, why_not_estimable=reason,
            ))
    # Lexicon: published_* = context, not harmonized inputs; ozone_change_* = missing, not zero change.
    return pd.DataFrame(rows)


def reconcile_legacy_propellant(
    runs_by_scenario: dict[str, xr.Dataset], baseline_tons: dict[str, float], specs: list,
) -> pd.DataFrame:
    """Reconcile the legacy input propellant with the share placed on its altitude grid."""
    rows = []
    for spec in specs:
        run = runs_by_scenario[spec.scenario_id]
        whole = sum(mass * spec.fuel_multipliers.get(fuel, 1.0) for fuel, mass in baseline_tons.items())
        whole += spec.additional_methane_propellant_tons
        inside = float(run["propellant_burned_tons"].sum(skipna=False))
        if not (np.isfinite(whole) and np.isfinite(inside) and 0 <= inside <= whole + 1e-8):
            raise ValueError(f"Invalid propellant mass balance for {spec.scenario_id}.")
        fixed_mask = run["z_mid_km"] >= 15.0
        bc_fixed_gg = float(run["bc_tons"].sel(lev=fixed_mask).sum(skipna=False)) / 1000.0
        rows.append(dict(
            scenario_id=spec.scenario_id,
            scenario_label=("Legacy S4 high-growth fleet" if spec.scenario_id.startswith("S4_") else spec.name),
            whole_flight_propellant_tons_yr=whole, in_domain_propellant_tons_yr=inside,
            unallocated_propellant_tons_yr=whole - inside,
            in_domain_fraction=inside / whole if whole else np.nan,
            grid_bottom_km=float(run["z_lower_km"].min()), grid_top_km=float(run["z_upper_km"].max()),
            in_domain_bc_gg_yr=float(run["bc_tons"].sum(skipna=False)) / 1000.0,
            fixed_ge_15km_bc_gg_yr=bc_fixed_gg,
            fixed_height_definition="Layer-center altitude >=15 km; not a physical stratosphere",
        ))
    # Lexicon: whole = scaled input; inside = propellant assigned to the original grid; 1000 metric tons = 1 Gg.
    return pd.DataFrame(rows)


def legacy_s4_mass_comparison(totals: pd.DataFrame) -> pd.DataFrame:
    """Compare S4 and Maloney on mass only, retaining the nonmatching source domains."""
    s4 = totals.loc[totals["scenario_id"].str.startswith("S4_")].iloc[0]
    mass = s4["fixed_ge_15km_bc_gg_yr"]
    rows = [dict(
        scenario_id=s4["scenario_id"], modernized_label=s4["scenario_label"],
        fixed_ge_15km_bc_gg_yr=mass, legacy_in_domain_bc_gg_yr=s4["in_domain_bc_gg_yr"],
        published_bc_gg_yr=10.0, fraction_of_published_bc_mass=mass / 10.0,
        doi=DOIS[MALONEY], applicability="mass_only",
        domain_note="Legacy layer centers >=15 km versus published 5–70 km single-cell source; neither an exact forcing match nor an ozone estimate.",
    )]
    # Lexicon: fraction_of_published_bc_mass compares annual masses only; it is not a scaling coefficient.
    return pd.DataFrame(rows)


def pressure_overlap_weights(
    centres_hpa: xr.DataArray, interfaces_hpa: np.ndarray, top_hpa: float, bottom_hpa: float,
) -> xr.DataArray:
    """Give each level the pressure thickness that lies inside a requested band."""
    centres = centres_hpa.to_numpy()
    interfaces = np.asarray(interfaces_hpa, dtype=float)
    if (centres.ndim != 1 or centres.size < 1 or interfaces.shape != (centres.size + 1,)
            or not np.isfinite(interfaces).all() or not np.isfinite(centres).all()):
        raise ValueError("Pressure layers require one more finite interface than centre.")
    if not (np.all(np.diff(interfaces) > 0) or np.all(np.diff(interfaces) < 0)):
        raise ValueError("Pressure interfaces must be strictly monotonic.")
    layer_top = np.minimum(interfaces[:-1], interfaces[1:])
    layer_bottom = np.maximum(interfaces[:-1], interfaces[1:])
    if not np.all((layer_top < centres) & (centres < layer_bottom)):
        raise ValueError("Each pressure centre must lie within its interfaces.")
    if not 0 <= interfaces.min() <= top_hpa < bottom_hpa <= interfaces.max():
        raise ValueError("Requested pressure band must be contained in the interface range.")
    dp = np.clip(np.minimum(layer_bottom, bottom_hpa) - np.maximum(layer_top, top_hpa), 0.0, None)
    dim = centres_hpa.dims[0]
    # Lexicon: dp = overlap in hPa, including fractional edge layers; zero means outside the band.
    return xr.DataArray(dp, dims=dim, coords={dim: centres_hpa}, attrs={"units": "hPa"})


def maloney_pressure_weights(ds: xr.Dataset, top_hpa: float = 0.1, bottom_hpa: float = 100.0) -> xr.DataArray:
    """Use archive pressure interfaces only where they are independent of surface pressure."""
    if ds["lev"].attrs.get("units") != "hPa" or ds["P0"].attrs.get("units") != "Pa":
        raise ValueError("Expected archive lev in hPa and P0 in Pa.")
    p0_hpa = float(ds["P0"]) / 100.0
    a = ds["hyai"].to_numpy()
    b = ds["hybi"].to_numpy()
    reference_interfaces = (a + b) * p0_hpa
    if not np.allclose(reference_interfaces, ds["ilev"], rtol=2e-6, atol=0):
        raise ValueError("Archived ilev does not match the hybrid-coordinate formula.")
    dp = pressure_overlap_weights(ds["lev"], reference_interfaces, top_hpa, bottom_hpa)
    used = dp.to_numpy() > 0
    if np.any(b[:-1][used] != 0.0) or np.any(b[1:][used] != 0.0):
        raise ValueError("This pressure band needs local surface-pressure weighting, not a nominal grid.")
    # Lexicon: p = A × P0 + B × PS; B is zero at all interfaces used, so nominal pressures are physical here.
    return dp


def _latitude_band_areas(lat: xr.DataArray) -> xr.DataArray:
    """Find latitude belt areas on the archived pole-to-pole zonal grid."""
    centres = lat.to_numpy()
    if (centres.ndim != 1 or centres.size < 2 or np.any(np.diff(centres) <= 0)
            or not np.allclose(centres[[0, -1]], [-90.0, 90.0])):
        raise ValueError("Expected a south-to-north latitude grid that includes both poles.")
    edges = np.r_[-90.0, (centres[:-1] + centres[1:]) / 2.0, 90.0]
    area = np.diff(np.sin(np.deg2rad(edges)))
    # Lexicon: sin(edge north) minus sin(edge south) weights each belt by its spherical area.
    return xr.DataArray(area, dims="lat", coords={"lat": lat})


def _archive_annual_means(ds: xr.Dataset, variable: str, start_year: int, end_year: int) -> xr.DataArray:
    """Group monthly means by the month they cover and weight them by days."""
    dim = next(d for d in ds["time_bnds"].dims if d != "time")
    starts = ds["time_bnds"].isel({dim: 0})
    ends = ds["time_bnds"].isel({dim: 1})
    year = starts.dt.year.to_numpy()
    month = starts.dt.month.to_numpy()
    keep = (year >= start_year) & (year <= end_year)
    expected_years = np.repeat(np.arange(start_year, end_year + 1), 12)
    expected_months = np.tile(np.arange(1, 13), end_year - start_year + 1)
    if (not np.array_equal(year[keep], expected_years) or not np.array_equal(month[keep], expected_months)
            or not np.all(starts.dt.day.to_numpy()[keep] == 1)
            or not np.all(ends.dt.day.to_numpy()[keep] == 1)
            or not np.all(ends.dt.year.to_numpy()[keep] * 12 + ends.dt.month.to_numpy()[keep]
                          == year[keep] * 12 + month[keep] + 1)):
        raise ValueError("Archive must cover all 12 start-to-end months in each requested model year.")
    values = ds[variable].isel(time=keep).assign_coords(year=("time", year[keep])).astype(float)
    days = xr.DataArray(starts.dt.days_in_month.to_numpy()[keep], dims="time", coords={"time": values["time"],
                                                                                     "year": values["year"]})
    # Lexicon: starts = included month's first date, unlike end-labelled time; days sets month-length weights.
    return (values * days).groupby("year").sum("time", skipna=False) / days.groupby("year").sum()


def corrected_maloney_scaling(
    datasets_by_bc_gg: dict[float, xr.Dataset], variables: tuple[str, ...] = ("T", "O3", "bc_a4"),
    *, start_year: int = DEFAULT_START_YEAR, end_year: int = DEFAULT_END_YEAR,
    top_hpa: float = 0.1, bottom_hpa: float = 100.0,
) -> pd.DataFrame:
    """Measure model anomalies and proportional departures as two separate quantities."""
    if 0 not in datasets_by_bc_gg or 10 not in datasets_by_bc_gg:
        raise ValueError("Expected the matched non-rocket control (0) and 10 Gg/yr reference case.")
    if end_year < start_year or any(not np.isfinite(m) or m < 0 for m in datasets_by_bc_gg):
        raise ValueError("Expected an ordered model-year window and nonnegative BC case masses.")
    control = datasets_by_bc_gg[0]
    dp = maloney_pressure_weights(control, top_hpa, bottom_hpa)
    area = _latitude_band_areas(control["lat"])
    weights = dp * area
    active = dp > 0
    center_in_band = (control["lev"] >= top_hpa) & (control["lev"] <= bottom_hpa)
    if not center_in_band.any():
        raise ValueError("No centres in the requested band for the equal-level comparison.")

    cases = sorted(m for m in datasets_by_bc_gg if m != 0)
    for mass in cases:
        scenario = datasets_by_bc_gg[mass]
        scenario_dp = maloney_pressure_weights(scenario, top_hpa, bottom_hpa)
        if not scenario_dp.equals(dp) or not scenario["lat"].equals(control["lat"]):
            raise ValueError("Pressure weights and latitude grids must match across cases.")
        if not scenario["time_bnds"].equals(control["time_bnds"]):
            raise ValueError("Monthly time bounds must match across archive cases.")

    rows = []
    for variable in variables:
        ctrl = _archive_annual_means(control, variable, start_year, end_year).mean("year", skipna=False)
        anomalies = {}
        for mass in cases:
            ds = datasets_by_bc_gg[mass]
            verify_experiment_compatibility(ds, control, variable)
            case = _archive_annual_means(ds, variable, start_year, end_year).mean("year", skipna=False)
            delta = case - ctrl
            if not np.isfinite(delta.sel(lev=active)).all():
                raise ValueError(f"{variable} has missing or nonfinite data in the pressure domain.")
            anomalies[mass] = delta
        ref_delta = anomalies[10]
        for mass, delta in anomalies.items():
            proportional = ref_delta * (mass / 10.0)
            difference = delta - proportional
            actual_mean = float(delta.weighted(weights).mean(("lat", "lev")))
            proportional_mean = float(proportional.weighted(weights).mean(("lat", "lev")))
            reference_rms = float(np.sqrt((proportional ** 2).weighted(weights).mean(("lat", "lev"))))
            stable_ratio = abs(proportional_mean) > reference_rms * 1e-8
            rows.append(dict(
                bc_injection_gg_yr=mass, variable=variable, units=control[variable].attrs["units"],
                model_case=datasets_by_bc_gg[mass].attrs.get("cas590_case_key"),
                control_case=control.attrs.get("cas590_case_key"),
                source_url=datasets_by_bc_gg[mass].attrs.get("cas590_source_url"),
                model_year_start=start_year, model_year_end=end_year, n_complete_years=end_year - start_year + 1,
                pressure_top_hpa=top_hpa, pressure_bottom_hpa=bottom_hpa,
                weighting="Archive hybrid interfaces clipped to band (B=0) × spherical latitude-belt area",
                anomaly_from_control=actual_mean,
                equal_center_level_anomaly=float(delta.sel(lev=center_in_band).weighted(area).mean(("lev", "lat"))),
                proportional_from_10gg=proportional_mean,
                departure_from_proportional=actual_mean - proportional_mean,
                rms_departure_from_proportional=float(np.sqrt((difference ** 2).weighted(weights).mean(("lat", "lev")))),
                actual_to_proportional_ratio=(actual_mean / proportional_mean if stable_ratio else np.nan),
                ratio_status=("defined" if stable_ratio else "undefined_near_zero_reference"),
                inference_status=("reference_anchor" if mass == 10 else "descriptive_only"),
            ))
    # Lexicon: anomaly = X_m − C; proportional departure = (X_m − C) − (m/10)(X_10 − C).
    #          rms = weighted spatial size of departure; the ratio is missing for a near-zero denominator.
    return pd.DataFrame(rows)
