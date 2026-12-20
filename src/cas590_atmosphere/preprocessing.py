"""
Helpers that put different atmospheric datasets onto comparable grids and units.

Why this matters: Barker inventories use altitude (km), while WACCM6 uses
pressure levels (hPa). These functions help convert and align those coordinates
before we compare emissions or temperature responses.
"""

from __future__ import annotations

import re
from typing import Optional

import numpy as np
import pandas as pd
import xarray as xr

EARTH_RADIUS_M = 6_371_000.0


def attach_geoschem_altitude(ds: xr.Dataset, grid_df: pd.DataFrame) -> xr.Dataset:
    """Add altitude (km) labels to each atmospheric layer in a Barker 3D dataset."""
    if "lev" not in ds.dims:
        raise ValueError("Dataset does not contain a 'lev' dimension.")
    if len(grid_df) != ds.sizes["lev"]:
        raise ValueError(
            f"Vertical grid table length ({len(grid_df)}) does not match dataset "
            f"'lev' dimension ({ds.sizes['lev']})."
        )
    indexed = grid_df.set_index("lev").reindex(ds["lev"].values)
    out = ds.copy()
    out = out.assign_coords(
        z_mid_km=("lev", indexed["z_mid_km"].values, {"units": "km", "long_name": "Layer midpoint altitude"}),
        z_lower_km=("lev", indexed["z_lower_km"].values, {"units": "km", "long_name": "Layer lower altitude"}),
        z_upper_km=("lev", indexed["z_upper_km"].values, {"units": "km", "long_name": "Layer upper altitude"}),
        dz_km=("lev", indexed["dz_km"].values, {"units": "km", "long_name": "Layer vertical thickness"}),
    )
    # Lexicon: lev = model layer index; assign_coords attaches altitude labels without changing data.
    #          z_mid_km / z_lower_km / z_upper_km / dz_km come from the GEOS-Chem grid table.
    return out


def compute_grid_cell_area_m2(
    lat: np.ndarray | xr.DataArray,
    lon: np.ndarray | xr.DataArray,
    dlat_deg: Optional[float] = None,
    dlon_deg: Optional[float] = None,
) -> xr.DataArray:
    """
    Estimate Earth-surface area of each lat-lon grid box (m^2).

    Needed to convert emission flux (kg/m2/s) into total emitted mass (kg).
    """
    lat_vals = np.asarray(lat, dtype=np.float64)
    lon_vals = np.asarray(lon, dtype=np.float64)

    if dlat_deg is None:
        dlat_deg = float(np.median(np.abs(np.diff(lat_vals))))
    if dlon_deg is None:
        dlon_deg = float(np.median(np.abs(np.diff(lon_vals))))

    lat_min = np.deg2rad(np.clip(lat_vals - dlat_deg / 2.0, -90.0, 90.0))
    lat_max = np.deg2rad(np.clip(lat_vals + dlat_deg / 2.0, -90.0, 90.0))
    dlon_rad = np.deg2rad(dlon_deg)

    # Sphere formula: area of a latitude band times longitude width
    band_area = (EARTH_RADIUS_M ** 2) * dlon_rad * (np.sin(lat_max) - np.sin(lat_min))
    area_2d = np.repeat(band_area[:, np.newaxis], len(lon_vals), axis=1)

    # Lexicon: dlat_deg / dlon_deg = grid spacing; deg2rad converts degrees to radians for trig.
    #          band_area is m^2 for one latitude strip; repeat spreads it across all longitudes.
    return xr.DataArray(
        area_2d,
        coords={"lat": lat_vals, "lon": lon_vals},
        dims=("lat", "lon"),
        attrs={"units": "m2", "long_name": "Spherical grid cell surface area"},
    )


def pressure_to_approx_altitude_km(
    pressure_hpa: np.ndarray | xr.DataArray,
    p0_hpa: float = 1013.25,
    scale_height_km: float = 7.0,
) -> np.ndarray | xr.DataArray:
    """
    Convert pressure (hPa) to an approximate altitude (km).

    Used for readable plot labels; quantitative comparisons stay on pressure levels.
    """
    # Lexicon: p0_hpa = surface reference pressure; H = scale_height_km in z = -H ln(p/p0).
    #          This altitude is for plot labels only; science comparisons stay on lev (hPa).
    z_km = -scale_height_km * np.log(pressure_hpa / p0_hpa)
    if isinstance(z_km, xr.DataArray):
        z_km.attrs = {
            "units": "km",
            "long_name": f"Approximate log-pressure altitude (H={scale_height_km} km)",
        }
    return z_km


def cosine_latitude_weights(lat: xr.DataArray) -> xr.DataArray:
    """
    Build latitude weights for area-mean averages.

    Polar latitudes cover less Earth area, so they get lower weight than the tropics.
    """
    # Lexicon: cos(lat) is smaller near the poles, so weighted.mean() is area-aware.
    weights = np.cos(np.deg2rad(lat))
    weights.name = "cos_lat_weights"
    weights.attrs["long_name"] = "Cosine of latitude area weight"
    return weights


_CHLORINE_FORMULA_ATOMS = {"AL": 26.9815384, "CL": 35.45, "FE": 55.845, "H": 1.008, "O": 15.999}


def igel_chlorine_mass_fraction(species: str) -> float:
    """Find how much of a reported IGEL compound's mass is elemental chlorine."""
    formula = species.upper()
    if "CL" not in formula:
        return 0.0
    tokens = list(re.finditer(r"(AL|CL|FE|H|O)([1-9][0-9]*)?", formula))
    if "".join(t[0] for t in tokens) != formula:
        raise ValueError(f"Unmapped chlorine-bearing IGEL species: {species}")
    chlorine = sum(int(t[2] or 1) * _CHLORINE_FORMULA_ATOMS["CL"] for t in tokens if t[1] == "CL")
    total = sum(int(t[2] or 1) * _CHLORINE_FORMULA_ATOMS[t[1]] for t in tokens)
    # Lexicon: tokens pair atom labels with counts; chlorine / total is kg Cl per kg of compound.
    return chlorine / total


def igel_profile_mass(frame: pd.DataFrame, *, propellant: bool = False) -> tuple[pd.DataFrame, pd.Series]:
    """Separate measured-in-kg fields from the profile's reported row totals."""
    suffix = "_sum" if propellant else ""
    prefix = "species_mass_"
    total_column = f"{prefix}Total{suffix}"
    mass = frame.filter(regex=rf"^{prefix}.*{suffix}$").drop(columns=total_column)
    mass = mass.rename(columns=lambda c: c.removeprefix(prefix).removesuffix(suffix))
    total = frame[total_column]
    if mass.empty:
        raise ValueError("IGEL profile has no engine or species mass fields")
    for axis in ("ALTITUDE", "LATITUDE", "LONGITUDE"):
        bounds = frame[[f"{axis}_MIN", f"{axis}_MAX"]].to_numpy(dtype=float)
        if not np.isfinite(bounds).all() or (bounds[:, 1] <= bounds[:, 0]).any():
            raise ValueError(f"Invalid IGEL {axis.lower()} bounds")
        # IGEL bins are centered; a near-surface bin may begin at -0.5 km, and
        # longitude is sometimes expressed beyond +180 degrees.
        if axis == "LATITUDE" and (np.abs(bounds) > 90.5).any():
            raise ValueError("IGEL latitude bounds are outside the centered grid")
        if axis == "LONGITUDE" and (bounds[:, 1] - bounds[:, 0] > 360).any():
            raise ValueError("IGEL longitude cell spans more than a full turn")
    for values in (mass, total):
        arr = values.to_numpy(dtype=float)
        if not np.isfinite(arr).all() or (arr < 0).any():
            raise ValueError("IGEL mass is missing, negative, or non-finite")
    # Lexicon: mass keeps the individual engine/species labels; total is the upstream sum.
    return mass, total


def validate_igel_grid(ds: xr.Dataset) -> list[str]:
    """Check that the monthly rates have the coordinates and units their labels imply."""
    prefix = "species_molecule_rate_per_volume_"
    dims = ("time", "lev", "lat", "lon")
    if tuple(ds.sizes.get(k) for k in dims) != (12, 81, 181, 361):
        raise ValueError("Unexpected IGEL monthly grid shape")
    for axis in dims:
        if ds[f"{axis}_bnds"].shape != (ds.sizes[axis], 2):
            raise ValueError(f"Malformed IGEL {axis} bounds")
        centers = ds[axis].values
        bounds = ds[f"{axis}_bnds"].values
        if not ((centers >= bounds.min(axis=1)) & (centers <= bounds.max(axis=1))).all():
            raise ValueError(f"IGEL {axis} centers outside their bounds")
        if not (bounds[:-1, 1] == bounds[1:, 0]).all():
            raise ValueError(f"IGEL {axis} bounds have gaps or overlaps")
    if ds["lev"].attrs.get("units") != "Pa" or (np.diff(ds["lev"].values) >= 0).any():
        raise ValueError("Expected decreasing IGEL ambient pressure in Pa")
    if ds["time"].dt.strftime("%Y-%m").values.tolist() != [f"2024-{m:02}" for m in range(1, 13)]:
        raise ValueError("Expected all twelve IGEL 2024 monthly intervals")
    species = [v for v in ds.data_vars if v.startswith(prefix)]
    if not species or any(ds[v].dims != dims or ds[v].attrs.get("units") != "molecules m-3 s-1" for v in species):
        raise ValueError("Unexpected IGEL species dimensions or rate units")
    # Lexicon: *_bnds are cell edges, not duplicate sampling points at the poles or antimeridian.
    return [v.removeprefix(prefix) for v in species if v != f"{prefix}Total"]
