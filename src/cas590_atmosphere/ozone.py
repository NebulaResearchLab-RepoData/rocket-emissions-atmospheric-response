"""Compare observed ozone and estimated halogen loading without treating them as the same thing."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import io, visualization

REGIONS = {"antarctic_60_80S": (-80, -60), "antarctic_60_75S": (-75, -60), "60S_60N": (-60, 60)}
CLIMATOLOGY_YEARS = (1991, 2020)
TREND_WINDOWS = ((1992, 2001), (2002, 2024))


def zonal_region_monthly(
    sbuv: pd.DataFrame, south: float, north: float, *, field: str = "total_ozone_du",
) -> pd.DataFrame:
    """Average a fixed latitude band and leave incomplete months blank."""
    if not -90 <= south < north <= 90:
        raise ValueError("Region must be an ascending latitude band within [-90, 90]")
    all_months = pd.Index(sorted(sbuv["month"].unique()), name="month")
    bounds = ["lat_south_deg", "lat_north_deg"]
    if sbuv.duplicated(["month", *bounds]).any():
        raise ValueError("Duplicate SBUV latitude-month bins")
    selected = sbuv.loc[(sbuv[bounds[1]] > south) & (sbuv[bounds[0]] < north)].copy()
    grid = selected[bounds].drop_duplicates().sort_values(bounds).to_numpy()
    if (len(grid) == 0 or grid[0, 0] > south or grid[-1, 1] < north
            or (grid[:, 0] >= grid[:, 1]).any() or not (grid[:-1, 1] == grid[1:, 0]).all()):
        raise ValueError("SBUV latitude bins must partition the target band")

    high = np.sin(np.deg2rad(selected[bounds[1]].clip(upper=north)))
    low = np.sin(np.deg2rad(selected[bounds[0]].clip(lower=south)))
    weight = high - low
    values = selected[field]
    valid = np.isfinite(values)
    sum_by_month = (values.where(valid) * weight).groupby(selected["month"]).sum(min_count=1).reindex(all_months)
    used = weight.where(valid, 0).groupby(selected["month"]).sum().reindex(all_months, fill_value=0)
    target_area = np.sin(np.deg2rad(north)) - np.sin(np.deg2rad(south))
    coverage = (used / target_area).clip(0, 1)
    mean = (sum_by_month / used.where(used > 0)).where(np.isclose(coverage, 1, atol=1e-10, rtol=0))
    # Lexicon: sine differences give relative surface area; missing cells never change the target band.
    return pd.DataFrame({"ozone_du": mean, "area_coverage": coverage}).reset_index()


def month_anomalies(
    monthly: pd.DataFrame, baseline: tuple[int, int] = CLIMATOLOGY_YEARS, *, min_years: int = 15,
) -> pd.DataFrame:
    """Subtract a baseline for the same calendar month, not an all-season mean."""
    out = monthly.copy()
    dates = pd.PeriodIndex(out["month"], freq="M")
    out["year"], out["month_number"] = dates.year, dates.month
    valid_year = out["year"].between(*baseline)
    climatology = out.loc[valid_year].groupby("month_number")["ozone_du"].agg(["mean", "count"])
    out["baseline_year_count"] = out["month_number"].map(climatology["count"]).fillna(0).astype(int)
    out["climatology_du"] = out["month_number"].map(climatology["mean"]).where(out["baseline_year_count"] >= min_years)
    out["anomaly_du"] = out["ozone_du"] - out["climatology_du"]
    # Lexicon: January compares only with Januaries; unavailable months are never imputed.
    return out


def trend_per_decade(year: pd.Series, values: pd.Series) -> dict[str, float | int]:
    """Fit a descriptive slope to complete years within the requested window."""
    keep = np.isfinite(year) & np.isfinite(values)
    x, y = year[keep].to_numpy(dtype=float), values[keep].to_numpy(dtype=float)
    # Lexicon: polyfit gives units/year; multiply by ten for units/decade.
    return {"n_years": len(x), "slope_per_decade": float(np.polyfit(x - x.mean(), y, 1)[0] * 10)
            if len(x) >= 3 and np.unique(x).size == len(x) else float("nan")}


def history_tables(
    sbuv: pd.DataFrame, odgi: pd.DataFrame, ods: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Build observational trend, halogen, and chemical-reference tables."""
    regional = pd.concat([
        month_anomalies(zonal_region_monthly(sbuv, south, north)).assign(region=label)
        for label, (south, north) in REGIONS.items()
    ], ignore_index=True)
    october = regional.loc[regional["month_number"].eq(10)].copy()
    annual = october.merge(odgi[["year", "eesc_ppt", "antarctic_odgi_revised"]],
                           on="year", how="left", validate="many_to_one")
    fits = []
    for (lo, hi) in TREND_WINDOWS:
        for region, series in october.groupby("region"):
            obs = series.loc[series["year"].between(lo, hi)]
            fits.append({"metric": region, "start_year": lo, "end_year": hi, "unit": "DU/decade",
                         **trend_per_decade(obs["year"], obs["ozone_du"])})
        ref = odgi.loc[odgi["year"].between(lo, hi)]
        fits.append({"metric": "antarctic_eesc", "start_year": lo, "end_year": hi, "unit": "ppt/decade",
                     **trend_per_decade(ref["year"], ref["eesc_ppt"])})
    summary = ods.groupby("us_ods_class").agg(
        substances=("molecular_formula", "size"), lifetime_reported=("atmospheric_lifetime_years", "count"),
        odp1_reported=("odp1_min", "count"), odp2_reported=("odp2_wmo_min", "count"),
    ).reset_index()
    references = {
        "CFC-11": "75-69-4", "CFC-12": "75-71-8", "Halon 1301": "75-63-8", "HCFC-22": "75-45-6",
    }
    examples = ods.assign(label=ods["cas_number"].map({v: k for k, v in references.items()})).dropna(subset=["label"])
    if set(examples["label"]) != set(references) or examples["label"].duplicated().any():
        raise ValueError("Expected one EPA row for each named reference substance")
    # Lexicon: October metrics use the same season and band each year; not the ozone-hole area or minimum.
    return {
        "08_ozone_monthly_anomalies": regional, "08_october_ozone_eesc": annual,
        "08_historical_trends": pd.DataFrame(fits), "08_epa_class_summary": summary,
        "08_epa_examples": examples, "08_antarctic_halogen_record": odgi,
    }


def run_history(root: Path | None = None) -> dict[str, pd.DataFrame]:
    """Read Notebook 07 inputs and save the historical evidence for later notebooks."""
    root = io.get_project_root() if root is None else root
    inputs = root / "data/interim/final_inputs"
    tables = history_tables(
        pd.read_csv(inputs / "nasa_sbuv_monthly.csv"),
        pd.read_csv(inputs / "noaa_antarctic_odgi.csv"),
        pd.read_csv(inputs / "epa_ods_reference.csv"),
    )
    (root / "outputs/tables").mkdir(parents=True, exist_ok=True)
    for name, df in tables.items():
        df.to_csv(root / "outputs/tables" / f"{name}.csv", index=False)
    visualization.plot_ozone_history(tables, root / "outputs/figures")
    # Lexicon: output tables return the underlying data plotted in Notebook 08.
    return tables
