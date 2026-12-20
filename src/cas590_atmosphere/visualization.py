"""
Plotting helpers for the CAS 590 rocket-atmosphere notebooks.

These figures are meant to make three results easy to see:
1) launch count is not the same as emissions (fuel type matters),
2) temperature / ozone / BC responses to rocket black carbon can be non-linear, and
3) Stage I fleet forcing can be compared against published Maloney injection cases.
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr


def plot_emissions_by_fuel_and_year(
    annual_summary_df: pd.DataFrame,
    save_path: Optional[Path] = None,
) -> plt.Figure:
    """
    Compare yearly launches with BC and alumina emissions by fuel type.

    This figure supports the experiment claim that fuel mix, not launch count alone,
    controls atmospheric forcing.
    """
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)

    pivot_counts = annual_summary_df.pivot(
        index="Year", columns="Dominant_Fuel_Type", values="Launch_Count"
    ).fillna(0)
    pivot_bc = annual_summary_df.pivot(
        index="Year", columns="Dominant_Fuel_Type", values="Primary_BC_tons"
    ).fillna(0)
    pivot_al = annual_summary_df.pivot(
        index="Year", columns="Dominant_Fuel_Type", values="Primary_Al2O3_tons"
    ).fillna(0)

    # Panel (a): how many launches each year, colored by dominant fuel
    pivot_counts.plot(kind="bar", stacked=True, ax=axes[0], colormap="tab10")
    axes[0].set_title("(a) Orbital Launches by Dominant Propellant")
    axes[0].set_ylabel("Number of Launches")
    axes[0].set_xlabel("Year")
    axes[0].tick_params(axis="x", rotation=0)

    # Panel (b): black carbon is driven mainly by kerosene
    pivot_bc.plot(kind="bar", stacked=True, ax=axes[1], colormap="tab10")
    axes[1].set_title("(b) Primary Black Carbon Emitted (tons)")
    axes[1].set_ylabel("Black Carbon Mass (metric tons)")
    axes[1].set_xlabel("Year")
    axes[1].tick_params(axis="x", rotation=0)

    # Panel (c): alumina is driven mainly by solid rockets
    pivot_al.plot(kind="bar", stacked=True, ax=axes[2], colormap="tab10")
    axes[2].set_title(r"(c) Primary Alumina $\mathrm{Al_2O_3}$ Emitted (tons)")
    axes[2].set_ylabel(r"$\mathrm{Al_2O_3}$ Mass (metric tons)")
    axes[2].set_xlabel("Year")
    axes[2].tick_params(axis="x", rotation=0)

    for ax in axes:
        ax.grid(axis="y", linestyle="--", alpha=0.4)

    if save_path is not None:
        save_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=200, bbox_inches="tight")
    # Lexicon: pivot(Year × Dominant_Fuel_Type) reshapes annual_summary_df for stacked bars.
    #          three panels = Launch_Count, Primary_BC_tons, Primary_Al2O3_tons.
    return fig


def plot_zonal_temperature_anomalies(
    anomalies_by_mass_gg: dict[float, xr.Dataset],
    p_min_hpa: float = 0.01,
    p_max_hpa: float = 300.0,
    save_path: Optional[Path] = None,
) -> plt.Figure:
    """Map temperature change after rocket BC injection (thin wrapper for older notebooks)."""
    return plot_zonal_response_anomalies(
        anomalies_by_mass_gg,
        variable="T",
        p_min_hpa=p_min_hpa,
        p_max_hpa=p_max_hpa,
        save_path=save_path,
        cmap="RdBu_r",
        center_zero=True,
        colorbar_label=r"$\Delta T = T_{\mathrm{scenario}} - T_{\mathrm{control}}$ (K)",
        title_suffix=r"$\Delta T$",
    )


def plot_zonal_response_anomalies(
    anomalies_by_mass_gg: dict[float, xr.Dataset],
    variable: str = "T",
    p_min_hpa: float = 0.01,
    p_max_hpa: float = 300.0,
    save_path: Optional[Path] = None,
    cmap: str = "RdBu_r",
    center_zero: bool = True,
    colorbar_label: Optional[str] = None,
    title_suffix: Optional[str] = None,
) -> plt.Figure:
    """
    Map where a chosen atmosphere field changes after rocket BC injection.

    Works for temperature (T), ozone (O3), or black carbon (bc_a4).
    Each panel is one BC injection rate (for example 10, 30, or 100 Gg/yr).
    """
    n_cases = len(anomalies_by_mass_gg)
    fig, axes = plt.subplots(1, n_cases, figsize=(5.2 * n_cases, 4.8), sharey=True, constrained_layout=True)
    if n_cases == 1:
        axes = [axes]

    delta_key = f"delta_{variable}"
    t_stat_key = f"t_stat_{variable}"
    label = title_suffix or rf"$\Delta {variable}$"
    if colorbar_label is None:
        colorbar_label = rf"$\Delta {variable}$ (scenario $-$ control)"

    # Shared color scale across panels so cases are visually comparable
    abs_vals = []
    for ds_anom in anomalies_by_mass_gg.values():
        sub0 = ds_anom.sel(lev=(ds_anom["lev"] >= p_min_hpa) & (ds_anom["lev"] <= p_max_hpa))
        abs_vals.append(np.abs(sub0[delta_key].values))
    vmax = float(np.nanpercentile(np.concatenate([a.ravel() for a in abs_vals]), 98))
    if vmax <= 0:
        vmax = 1.0
    if center_zero:
        levels = np.linspace(-vmax, vmax, 21)
    else:
        levels = 21

    for ax, (mass_gg, ds_anom) in zip(axes, sorted(anomalies_by_mass_gg.items())):
        sub = ds_anom.sel(lev=(ds_anom["lev"] >= p_min_hpa) & (ds_anom["lev"] <= p_max_hpa))
        delta = sub[delta_key]
        t_stat = sub[t_stat_key]

        cf = ax.contourf(
            sub["lat"],
            sub["lev"],
            delta,
            levels=levels,
            cmap=cmap,
            extend="both",
        )

        # Dot hatching marks places where the difference is statistically stronger
        sig_mask = np.abs(t_stat) >= 2.13
        ax.contourf(
            sub["lat"],
            sub["lev"],
            sig_mask.astype(int),
            levels=[0.5, 1.5],
            colors="none",
            hatches=["..."],
        )

        ax.set_yscale("log")
        ax.set_ylim(p_max_hpa, p_min_hpa)  # lower pressure = higher altitude
        ax.set_title(f"{mass_gg:.0f} Gg/yr BC ({label})")
        ax.set_xlabel("Latitude (°N)")
        ax.grid(True, linestyle=":", alpha=0.4)

    axes[0].set_ylabel("Pressure Level (hPa)")
    cbar = fig.colorbar(cf, ax=axes, orientation="vertical", pad=0.02, aspect=25)
    cbar.set_label(colorbar_label)

    if save_path is not None:
        save_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=200, bbox_inches="tight")
    # Lexicon: delta_key / t_stat_key = fields from compute_zonal_anomaly.
    #          contourf fills Δ values; hatch where |t_stat| >= 2.13; ylim flips so high altitude is up.
    return fig


def plot_scaling_linearity_summary(
    scaling_by_variable: dict[str, pd.DataFrame],
    save_path: Optional[Path] = None,
) -> plt.Figure:
    """
    Show actual vs linear-benchmark stratospheric means for each response variable.

    A curve below the dashed linear line means the atmosphere responded less than
    a simple 3x / 10x scale-up of the 10 Gg/yr case would predict.
    """
    variables = list(scaling_by_variable.keys())
    n = len(variables)
    fig, axes = plt.subplots(1, n, figsize=(4.8 * n, 4.4), constrained_layout=True)
    if n == 1:
        axes = [axes]

    for ax, var in zip(axes, variables):
        df = scaling_by_variable[var].sort_values("BC_Injection_Gg_yr")
        mean_col = f"Strat_Mean_Delta_{var}"
        lin_col = f"Linear_Benchmark_Strat_Mean_{var}"

        ax.plot(
            df["BC_Injection_Gg_yr"],
            df[mean_col],
            "o-",
            color="navy",
            lw=2,
            label="Actual stratospheric mean",
        )
        ax.plot(
            df["BC_Injection_Gg_yr"],
            df[lin_col],
            "s--",
            color="gray",
            lw=1.5,
            label="Linear benchmark from 10 Gg/yr",
        )
        ax.set_title(f"{var}: actual vs linear scaling")
        ax.set_xlabel("Rocket BC injection (Gg/yr)")
        ax.set_ylabel(f"Stratospheric mean Δ{var}")
        ax.grid(True, linestyle=":", alpha=0.5)
        ax.legend(fontsize=8)

    if save_path is not None:
        save_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=200, bbox_inches="tight")
    # Lexicon: mean_col = Strat_Mean_Delta_<var>; lin_col = Linear_Benchmark_Strat_Mean_<var>.
    #          solid = actual WACCM response; dashed = times-table scale-up from 10 Gg/yr.
    return fig


def plot_ozone_history(tables: dict[str, pd.DataFrame], output_dir: Path) -> None:
    """Plot observed October ozone and Antarctic halogen loading on separate scales."""
    output_dir.mkdir(parents=True, exist_ok=True)
    annual = tables["08_october_ozone_eesc"]
    fig, (ozone_ax, halogen_ax) = plt.subplots(2, 1, sharex=True, figsize=(9, 6), layout="constrained")
    colors = {"antarctic_60_80S": ("60°–80°S", "#004c6d"), "antarctic_60_75S": ("60°–75°S", "#b35c16")}
    for region, (label, color) in colors.items():
        band = annual.loc[annual["region"].eq(region)]
        ozone_ax.plot(band["year"], band["anomaly_du"], "o-", color=color, ms=3, label=label)
    ozone_ax.axhline(0, color="0.55", lw=1)
    ozone_ax.set(title="Observed October total-column ozone", ylabel="Anomaly (DU)")
    ozone_ax.legend(title="Fixed latitude band", frameon=False, loc="best")
    ref = tables["08_antarctic_halogen_record"]
    halogen_ax.plot(ref["year"], ref["eesc_ppt"], ".-", color="#517837", label="NOAA Antarctic EESC")
    halogen_ax.set(title="Estimated Antarctic ozone-depleting halogen loading", xlabel="Calendar year", ylabel="EESC (ppt)")
    halogen_ax.legend(frameon=False)
    for ax in (ozone_ax, halogen_ax):
        ax.axvspan(1992, 2024, color="#516b79", alpha=0.07)
        ax.grid(axis="y", alpha=0.25)
    fig.savefig(output_dir / "08_antarctic_ozone_and_eesc.png", dpi=210)
    plt.close(fig)

    examples = tables["08_epa_examples"]
    x = np.arange(len(examples))
    fig, ax = plt.subplots(figsize=(7, 3.9), layout="constrained")
    ax.scatter(x - 0.1, examples["odp1_min"], color="#004c6d", label="Montreal Protocol (ODP1)")
    ax.scatter(x + 0.1, examples["odp2_wmo_min"], marker="s", color="#b35c16", label="WMO (ODP2)")
    ax.set_xticks(x, examples["label"])
    ax.set(title="EPA reference values for selected controlled substances", ylabel="ODP relative to CFC-11", yscale="log")
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.25)
    fig.savefig(output_dir / "08_epa_ozone_depletion_potentials.png", dpi=210)
    plt.close(fig)
    # Lexicon: the shaded years are the shared record; ODP is dimensionless and is not an ozone observation.


def plot_uncertainty_checks(tables: dict[str, pd.DataFrame], output_dir: Path) -> None:
    """Keep uncertainty in observed ozone separate from sensitivity of reported emissions."""
    output_dir.mkdir(parents=True, exist_ok=True)
    history = tables["12_october_trend_sensitivity"]
    names = {"antarctic_60_80S_ozone": "60°–80°S", "antarctic_60_75S_ozone": "60°–75°S"}
    history = history.loc[history["metric"].isin(names) & history["block_years"].eq(3)].sort_values(["start_year", "metric"])
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    y = np.arange(len(history))
    left.hlines(y, history["p025"], history["p975"], color="#004c6d", lw=1.5)
    left.scatter(history["slope_per_decade"], y, color="#004c6d", zorder=3)
    left.axvline(0, color="0.55", ls="--")
    left.set_yticks(y, [f"{r.start_year}–{r.end_year}, {names[r.metric]}" for r in history.itertuples()])
    left.invert_yaxis()
    left.set(title="Observed October ozone trend", xlabel="DU per decade (95% block-resampling interval)")
    baseline = tables["12_altitude_sensitivity"]
    baseline = baseline.loc[
        baseline["scenario"].eq("baseline") & baseline["upper_cutoff_km"].eq(80) & baseline["boundary_rule"].eq("center")
    ]
    for species, data in baseline.groupby("species"):
        ref = data.loc[data["height_cutoff_km"].eq(15), "reported_mass_kg"].iloc[0]
        if ref > 0:
            right.plot(data["height_cutoff_km"], data["reported_mass_kg"] / ref, "o-", label=species)
    right.set(title="2024 reported mass vs height cutoff", xlabel="Fixed lower cutoff (km); ceiling 80 km",
              ylabel="Mass relative to the 15 km cutoff", xticks=[10, 15, 20])
    right.legend(frameon=False, ncol=2)
    for ax in (left, right):
        ax.grid(axis="x", alpha=0.25)
    fig.savefig(output_dir / "12_observation_and_inventory_sensitivity.png", dpi=210)
    plt.close(fig)
    # Lexicon: the left shows sampling variability; the right compares deterministic scenario definitions.
