"""Turn verified notebook results into a reproducible synthesis and scientific poster."""

from __future__ import annotations

from pathlib import Path
from textwrap import fill

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import io

SPECIES = {"BC": "Black carbon", "elemental_Cl": "Elemental chlorine", "H2O": "Water vapor",
           "NO": "Nitric oxide", "Al2O3": "Alumina"}


def _one(data: pd.DataFrame, field: str, value: str) -> pd.Series:
    """Require one exact match so a different analysis cannot silently replace a planned result."""
    hit = data.loc[data[field].eq(value)]
    if len(hit) != 1:
        raise ValueError(f"Expected one row for {field}={value!r}, found {len(hit)}")
    return hit.iloc[0]


def collect_findings(root: Path) -> tuple[dict, dict[str, pd.DataFrame]]:
    """Check that the inputs supporting poster claims are complete and internally consistent."""
    tables = root / "outputs/tables"
    sensitivity = pd.read_csv(tables / "12_october_trend_sensitivity.csv")
    trend = sensitivity.query("start_year == 2002 and end_year == 2024 and block_years == 3")
    ozone = _one(trend, "metric", "antarctic_60_80S_ozone")
    alternate = _one(trend, "metric", "antarctic_60_75S_ozone")
    eesc = _one(trend, "metric", "antarctic_eesc")
    wide_window = _one(sensitivity.query("start_year == 1992 and block_years == 3"), "metric", "antarctic_60_80S_ozone")
    profile = pd.read_csv(root / "data/interim/final_inputs/igel_2024_launches.csv")
    scales = pd.read_csv(tables / "10_scenario_summary.csv")
    parameter = pd.read_csv(tables / "12_scenario_parameter_sensitivity.csv")
    applicability = pd.read_csv(tables / "11_scenario_applicability.csv")
    benchmarks = pd.read_csv(tables / "11_published_benchmarks.csv")
    replay = pd.read_csv(tables / "12_scenario_mass_replay.csv")
    archived = pd.read_csv(tables / "11_maloney_pressure_scaling.csv")
    if replay.empty or not replay["agrees_with_nb10"].eq(True).all():
        raise ValueError("Notebook 12 mass checks must pass before synthesis")
    if applicability.empty or scales.empty or set(scales["scenario"]) != set(applicability["scenario"]):
        raise ValueError("Notebook 11 must screen all Notebook 10 scenarios")
    if not (applicability["status"].eq("not_estimable").all()
            and applicability[["ozone_change_du", "ozone_change_pct"]].isna().all().all()):
        raise ValueError("This synthesis describes a comparison without any transferred ozone-response estimates")
    base = scales.loc[scales["scenario"].eq("baseline")].set_index("species").reindex(SPECIES)
    if base["mass_kg"].isna().any():
        raise ValueError("Expected reported totals for the five 2024 baseline species")
    results = scales.assign(
        species_label=scales["species"].map(SPECIES),
        reported_mass_gg=scales["mass_kg"] / 1e6,
        mass_ratio_to_baseline=scales["mass_kg"] / scales["species"].map(base["mass_kg"].where(base["mass_kg"] > 0)),
    ).merge(parameter[["scenario", "species", "ratio_p025", "ratio_p975"]], on=["scenario", "species"],
            how="left", validate="one_to_one")
    grid = pd.read_csv(tables / "12_igel_numerical_reconciliation.csv")
    height = pd.read_csv(tables / "12_altitude_sensitivity.csv").query(
        "scenario == 'baseline' and species == 'BC' and height_cutoff_km == 15 and boundary_rule == 'center'"
    )
    facts = {
        "slope": float(ozone["slope_per_decade"]), "low": float(ozone["p025"]), "high": float(ozone["p975"]),
        "alternate_slope": float(alternate["slope_per_decade"]), "eesc_slope": float(eesc["slope_per_decade"]),
        "wide_window_slope": float(wide_window["slope_per_decade"]),
        "launches": len(profile), "vehicle_labels": profile["vehicle"].nunique(),
        "starship_tests": int(profile["starship_test_flight"].sum()), "cases": scales["scenario"].nunique(),
        "cells_replayed": len(replay), "max_replay_kg": float(replay["kg_difference"].abs().max()),
        "grid_error": float(grid["relative_discrepancy"].abs().max()),
        "base_bc": float(base.at["BC", "mass_kg"] / 1e6), "bc_coverage": float(base.at["BC", "coverage_fraction"]),
        "bc_at_80": float(height.loc[height["upper_cutoff_km"].eq(80), "reported_mass_kg"].iloc[0] / 1e6),
        "bc_uncapped": float(height.loc[height["upper_cutoff_km"].isna(), "reported_mass_kg"].iloc[0] / 1e6),
        "chlorine_coverage": float(base.at["elemental_Cl", "coverage_fraction"]),
        "maloney_10_du": float(_one(benchmarks, "benchmark_id", "maloney_10gg_annual")["response_du"]),
    }
    modern = pd.read_csv(tables / "09_vehicle_comparison.csv")
    # Lexicon: Gg = 1 million kg; coverage is a share of modeled launch equivalents, not mass.
    return facts, {
        "annual": pd.read_csv(tables / "08_october_ozone_eesc.csv"), "scenarios": results,
        "trends": sensitivity, "benchmarks": benchmarks, "applicability": applicability, "vehicles": modern,
        "archived_pressure_diagnostics": archived,
    }


def write_interpretations(facts: dict, data: dict[str, pd.DataFrame], output: Path) -> None:
    """Explain the same findings in scientific and general-reader language."""
    m = facts
    vehicles = data["vehicles"].query("species == 'H2O'")
    starship = _one(vehicles, "vehicle", "Starship V1.0")
    falcon = _one(vehicles, "vehicle", "Falcon 9")
    fuel_basis = "reported_g_per_kg_modeled_propellant"
    matched = data["scenarios"].query("scenario == 'mixed_matched_count' and species == 'H2O'").iloc[0]
    prop_matched = data["scenarios"].query("scenario == 'mixed_matched_propellant' and species == 'H2O'").iloc[0]
    solid = data["scenarios"].query("scenario == 'more_solid_assisted' and species == 'elemental_Cl'").iloc[0]
    order = data["scenarios"].loc[~data["scenarios"]["scenario"].eq("baseline")].copy()
    large = order.loc[order["species"].isin(["BC", "elemental_Cl", "H2O"]) & order["mass_ratio_to_baseline"].notna()]
    extremes = ""
    for species, part in large.groupby("species", sort=False):
        x = part.loc[part["mass_ratio_to_baseline"].idxmax()]
        extremes += (f'- {SPECIES[species]}: largest reported ratio {x["mass_ratio_to_baseline"]:.2f}× in '
                     f'`{x["scenario"]}`, with {x["coverage_fraction"]:.1%} of launch equivalents reporting the species.\n')
    crosses_zero = m["low"] <= 0 <= m["high"]
    qualifier = "includes zero" if crosses_zero else "does not include zero"
    (output / "13_scientific_findings.md").write_text(f"""# CAS 590 — Scientific findings

## What was measured and what was modeled
NASA MOD v2 Release 3 supplies the observed ozone columns through December 2025. The NOAA Antarctic EESC record used here ends in 2024 and estimates ozone-depleting halogen loading; it is not an ozone measurement or a rocket chlorine inventory. EPA ODP values apply to specific controlled substances and were not applied to exhaust.

## Observation and uncertainty
The 2002–2024 October total-column slope for 60°–80°S was {m["slope"]:+.1f} DU/decade (3-year residual-block resampling: [{m["low"]:+.1f}, {m["high"]:+.1f}] DU/decade). This conditional interval {qualifier}. The 60°–75°S estimate was {m["alternate_slope"]:+.1f} DU/decade. Extending the 60°–80°S fit back to 1992 yields {m["wide_window_slope"]:+.1f} DU/decade, illustrating sensitivity to the start year. In 2002–2024 Antarctic EESC declined by {abs(m["eesc_slope"]):.1f} ppt/decade. The study compares fixed-band, same-month summaries; it does not estimate an ozone-hole area trend, a recovery date, or causal attribution. See Notebook 12 for alternative windows and block lengths.

## Independent inventory and fleet experiments
The IGEL 2024 reference contains {m["launches"]} modeled launches and {m["vehicle_labels"]} vehicle labels, including {m["starship_tests"]} integrated Starship/Super Heavy tests. The modeled Starship tests report water vapor and nitric oxide but do not report black carbon or chlorine. Unreported does not mean absent. In the 15–80 km window, water averaged {starship["kg_per_reporting_launch"]/1000:,.0f} t per Starship test vs {falcon["kg_per_reporting_launch"]/1000:,.0f} t per Falcon 9 launch. Dividing by modeled propellant for each reporting group narrows the contrast to {starship[fuel_basis]:.0f} vs {falcon[fuel_basis]:.0f} g/kg. This is a sample and vehicle-size comparison, not a pure fuel effect. No plume correction was applied a second time to IGEL's final emissions. The final-emission mass need not equal consumed propellant because plume chemistry includes reactions with ambient air.

The {m["cases"]} cases (including 2024 reference) compare reported ascent emissions under fixed-height accounting, not tropopause-relative injection. Baseline reported BC is {m["base_bc"]:.3f} Gg in the Notebook 10 comparison window (coverage {m["bc_coverage"]:.1%}). Elemental chlorine coverage is {m["chlorine_coverage"]:.1%} of baseline launch equivalents. Starting at the same 15 km cutoff, baseline BC is {m["bc_at_80"]:.3f} Gg with an 80 km ceiling and {m["bc_uncapped"]:.3f} Gg if the reported masses above it are retained. The change describes accounting, not where the plume moves or how ozone responds.

{extremes}
These maxima are experiment contrasts, not technology rankings, and may reflect reporting coverage, fleet composition, or activity. The machine-readable results include each case and species, units, coverage and illustrative parameter sensitivity. The bootstrap uncertainty and inventory stress tests answer different questions. Numerical replays agreed with the scenario tables ({m["cells_replayed"]} scenario/species entries; maximum finite mass difference {m["max_replay_kg"]:.3g} kg). The IGEL grid checks compare masses against the published verification reports; they do not integrate the original volumetric NetCDF rates.

At matched launch count, shifting 10% of the kerosene-dominant, non-solid equivalents toward the Starship test profiles yields {matched["mass_ratio_to_baseline"]:.2f}× the baseline water subtotal. The illustrative input ranges place that ratio between {matched["ratio_p025"]:.2f}× and {matched["ratio_p975"]:.2f}× at the central 95% of draws. When the same composition is instead matched by propellant, the ratio is {prop_matched["mass_ratio_to_baseline"]:.2f}×. Doubling solid-associated profiles yields {solid["mass_ratio_to_baseline"]:.2f}× the reported chlorine, not necessarily twice the true fleet chlorine. The time and latitude redistributions change the coarse source fields but preserve year-integrated masses by design.

## Ozone implications and limits
Maloney et al. (2022), Revell et al. (2025), and Li et al. (2026) describe distinct perturbations with different chemistry, altitude, backgrounds, geographical domains and controls. For example, Maloney's 10 Gg/year BC-only experiment gave a {m["maloney_10_du"]:+.2f} DU annual global mean column difference; it is a benchmark, not an estimate for this fleet. The modern cases do not reproduce the benchmark forcing definitions or designs. No new ozone loss or forecast for 2026 or later is calculated here.

Notebook 11 also revises the legacy diagnostics without changing the prior files. S4 is a high-growth fleet whose fixed-height BC subtotal is compared with Maloney by mass only. The archived WACCM6 layer-weighted mixing-ratio differences are separate from total-column DU, and a forced anomaly is a different contrast from a departure from proportional scaling. The prior stippling cannot establish significant departures from proportionality.

## Governance context
The Montreal Protocol provides the policy context for studying recovery. The emissions comparisons do not establish an ozone-based policy threshold or recommend a regulatory or technology outcome.
""", encoding="utf-8")
    (output / "13_plain_english_findings.md").write_text(f"""# What the CAS 590 results tell us

**Ozone and halogens are two different records.** The estimated amount of ozone-depleting halogens over Antarctica went down from 2002 to 2024. The October ozone readings averaged within 60°–80°S did not show a positive trend over the same period. The trend estimate depends on which years and latitude bands you compare. That does not tell us when the ozone layer will recover or why any particular year was high or low.

**The rocket data are estimates, not measurements of exhaust in the sky.** The 2024 inventory covers {m["launches"]} modeled launches, including {m["starship_tests"]} integrated Starship/Super Heavy flights. It lists water vapor and nitric oxide for those tests but gives no values for soot or chlorine. A blank is not proof that the vehicle emits none.

**Changing the fleet can change what it puts into the atmosphere.** The experiments change the number of launches, the mix of vehicles, or where and when emissions are counted. The tables report the amount of each species that the inventory can account for. Height cutoffs and assumptions about emission amounts affect the comparisons. The results are “what if” tests, not predictions of how many rockets will launch.

**How to read the poster.** The left plots show how October ozone and Antarctic halogens moved over time, on separate scales. The middle panel compares reported exhaust with the same substance in the 2024 inventory: 2× means twice the reported mass, not twice the ozone damage. On the right, a line that crosses zero means the trend estimate is not clear enough to distinguish a rise from a fall under that statistical check.

**The study does not forecast ozone in 2026.** Other researchers ran atmospheric models under their own assumptions and found that rocket exhaust can change ozone. Those experiments do not tell us how much ozone would change for these exact fleets. That would require a compatible atmospheric model that follows the movement and chemistry of the exhaust.
""", encoding="utf-8")
    # Lexicon: descriptive trend ≠ causal attribution; scenario ≠ calendar-year forecast.


def render_poster(facts: dict, data: dict[str, pd.DataFrame], output: Path) -> None:
    """Draw a three-column AGU-style poster with editable vector text and plots in the PDF."""
    m = facts
    fig = plt.figure(figsize=(42, 30), facecolor="#f4f7f8")
    fig.suptitle("Historical and Prospective Impacts of Rocket Launch Emissions\non Stratospheric Ozone Recovery",
                 x=0.034, y=0.973, ha="left", fontsize=49, fontweight="bold", color="#163447")
    fig.text(0.035, 0.891, "CAS 590  •  Computational Atmospheric Science and Complex Systems Science",
             fontsize=25, color="#426878")
    cols = (0.035, 0.353, 0.671)
    width = 0.287
    blue, orange, green, ink = "#004b6b", "#ae5719", "#467237", "#163447"

    def text(col: int, y: float, title: str, body: str) -> None:
        fig.text(cols[col], y, title, fontsize=28, fontweight="bold", color=blue, va="top")
        fig.text(cols[col], y - 0.024, fill(body, width=79), fontsize=18, linespacing=1.38, color=ink, va="top")

    text(0, 0.846, "1  Motivation",
         "Will growth and shifts in propulsion change the mix and altitude of rocket exhaust? "
         "We compare emissions scenarios against an observed ozone record and distinct published model experiments.")
    text(1, 0.846, "2  Observations and inventory",
         f"NASA ozone and NOAA halogens share 1992–2024. IGEL supplies {m['launches']} modeled launches, "
         f"{m['vehicle_labels']} vehicle labels and {m['starship_tests']} Starship/Super Heavy tests. "
         "EPA ODP is chemical reference context only.")
    text(2, 0.846, "3  Controlled fleet experiments",
         f"{m['cases']} cases vary cadence, propulsion mix, timing or spatial weights. Matched comparisons hold "
         "launch equivalents or modeled propellant fixed. A fixed height is not a physical tropopause.")

    for col, title in enumerate(("4  October ozone and Antarctic EESC", "5  Reported mass by fleet experiment",
                                 "6  October ozone trend checks")):
        fig.text(cols[col], 0.702, title, fontsize=27, fontweight="bold", color=blue, va="top")
    annual = data["annual"].query("region == 'antarctic_60_80S' and 1992 <= year <= 2024")
    top = fig.add_axes((cols[0] + 0.033, 0.522, width - 0.055, 0.137))
    lower = fig.add_axes((cols[0] + 0.033, 0.361, width - 0.055, 0.125), sharex=top)
    top.plot(annual["year"], annual["anomaly_du"], "o-", color=blue, lw=2.3, ms=5)
    top.axhline(0, color="0.55", ls="--")
    top.set(ylabel="Ozone anomaly (DU)", title="October, 60°–80°S (relative to 1991–2020)")
    top.tick_params(labelbottom=False)
    lower.plot(annual["year"], annual["eesc_ppt"], ".-", color=green, lw=2.4, ms=7)
    lower.set(ylabel="EESC (ppt)", xlabel="Year", title="NOAA Antarctic halogen loading")
    for ax in (top, lower):
        ax.grid(axis="y", alpha=0.23)

    scenario = data["scenarios"]
    ratios = scenario.pivot(index="scenario", columns="species", values="mass_ratio_to_baseline")
    ratios = ratios.loc[["baseline", *sorted(set(ratios.index) - {"baseline"})], list(SPECIES)]
    ax = fig.add_axes((cols[1] + 0.096, 0.361, width - 0.133, 0.300))
    colors = np.log2(ratios.clip(lower=0.25, upper=4))
    colored = ax.imshow(colors, cmap="RdBu_r", aspect="auto", vmin=-2, vmax=2)
    colored.cmap.set_bad("#d9dfe1")
    ax.set_xticks(np.arange(len(SPECIES)), ["BC", "Cl", "H₂O", "NO", "Al₂O₃"])
    ax.set_yticks(np.arange(len(ratios)), [s.replace("_", " ") for s in ratios.index])
    for i, row in enumerate(ratios.to_numpy()):
        for j, v in enumerate(row):
            ax.text(j, i, f"{v:.2f}×" if np.isfinite(v) else "—", ha="center", va="center",
                    fontsize=15, color="white" if np.isfinite(v) and (v < 0.39 or v > 2.6) else ink)
    ax.set(xlabel="Reported mass divided by that species' 2024 subtotal")
    checks = data["trends"].query("unit == 'DU/decade' and start_year == 2002 and block_years == 3").set_index("metric").loc[
        ["antarctic_60_80S_ozone", "antarctic_60_75S_ozone", "60S_60N_ozone"]
    ]
    ax = fig.add_axes((cols[2] + 0.054, 0.401, width - 0.067, 0.234))
    y = np.arange(len(checks))
    ax.hlines(y, checks["p025"], checks["p975"], color=blue, lw=3)
    ax.scatter(checks["slope_per_decade"], y, color=blue, s=90)
    ax.axvline(0, color=orange, ls="--", lw=2)
    ax.set_yticks(y, ["60°–80°S", "60°–75°S", "60°S–60°N"])
    ax.set(xlabel="DU/decade", title="2002–2024 • 95% resampling intervals")
    ax.set_ylim(len(y) - 0.5, -0.5)
    ax.grid(axis="x", alpha=0.23)
    for axes in fig.axes:
        axes.tick_params(labelsize=17)
        axes.xaxis.label.set_size(18)
        axes.yaxis.label.set_size(18)
        axes.title.set_fontsize(19)

    text(0, 0.305, "7  Observational finding",
         f"October ozone trend: {m['slope']:+.1f} DU/decade at 60°–80°S, interval "
         f"[{m['low']:+.1f}, {m['high']:+.1f}] with 3-year blocks. EESC: {m['eesc_slope']:+.1f} ppt/decade. "
         "This record does not attribute the ozone changes to rockets.")
    text(1, 0.305, "8  Emissions finding",
         f"Reported baseline BC is {m['bc_at_80']:.3f} Gg at 15–80 km and {m['bc_uncapped']:.3f} Gg when "
         f"the above-80 km mass is retained ({m['bc_coverage']:.0%} launch-equivalent coverage). "
         "The four Starship tests report H₂O and NO; BC and Cl are unreported.")
    text(2, 0.305, "9  Ozone-response limits",
         f"Maloney's 10 Gg/year BC case gives {m['maloney_10_du']:+.2f} DU globally. Revell varies multiple "
         "species; Li varies solid-motor chlorine. Different forcing patterns and chemistry prevent a "
         "fleet-specific estimate. No new chemistry–climate simulation or ozone forecast.")
    fig.text(0.035, 0.114,
             "Original contribution: put 2024 vehicle-level emissions, controlled fleet comparisons and the observed ozone record on a common evidentiary footing.",
             color=ink, fontsize=22, fontweight="bold")
    fig.text(0.035, 0.069,
             "Sources: IGEL 2024; NASA MOD v2 R3; NOAA Antarctic ODGI; EPA ODS reference. "
             "Response benchmarks: 10.1029/2021JD036373 • 10.1038/s41612-025-01098-6 • 10.5194/acp-26-3621-2026.",
             color=ink, fontsize=17)
    fig.text(0.035, 0.043, "Reproducibility: CAS 590 Notebooks 07–13. Numerical results, assumptions and case definitions accompany the poster.",
             color=ink, fontsize=17)
    with plt.rc_context({"pdf.fonttype": 42}):
        fig.savefig(output / "13_agu_scientific_poster.pdf", metadata={"Title": "CAS 590 — Rocket Launch Emissions and Ozone Recovery"})
    fig.savefig(output / "13_agu_scientific_poster.png", dpi=65)
    plt.close(fig)
    # Lexicon: left = measured ozone and halogen estimate; middle = modeled mass; right = statistical sensitivity.


def run_synthesis(root: Path | None = None) -> dict:
    """Generate the poster, its supporting tables and two interpretations."""
    root = io.get_project_root() if root is None else root
    facts, data = collect_findings(root)
    output = root / "outputs/presentation"
    output.mkdir(parents=True, exist_ok=True)
    for name in ("scenarios", "trends", "benchmarks", "applicability", "vehicles", "archived_pressure_diagnostics"):
        data[name].to_csv(output / f"13_{name}.csv", index=False)
    write_interpretations(facts, data, output)
    render_poster(facts, data, output)
    # Lexicon: presentation outputs are regenerated from notebooks, not hand-copied from charts.
    return facts
