"""
Data loading helpers for the CAS 590 rocket-atmosphere experiment.

In plain terms: this file finds the research datasets and opens them.
Large files stay on Google Drive Cloud (or are streamed online) so we do not
unpack bulky archives onto the local hard disk.
"""

from __future__ import annotations

import hashlib
import re
from calendar import month_abbr
from datetime import datetime, timezone

import io
import os
import tarfile
from pathlib import Path
from typing import Optional

import fsspec
import numpy as np
import pandas as pd
import xarray as xr
import requests
from bs4 import BeautifulSoup

# NOAA CSL web location for Maloney et al. (2022) climate-model outputs
MALONEY_BASE_URL = "https://csl.noaa.gov/groups/csl8/modeldata/data/Maloney_etal_2021"

# Short labels for each Maloney model case we compare (control vs BC injection)
MALONEY_REMOTE_FILES = {
    "control_BW_2033_2049": (
        f"{MALONEY_BASE_URL}/Control_simulation/"
        "BWma2000_f19_g17_default_rad_bc.cam.2033-2049.zonal.concat.nc"
    ),
    "10Gg_BW_2033_2049": (
        f"{MALONEY_BASE_URL}/10_Gg_emissions_case/"
        "BWma2000_f19_g17_10Gg_BC_emiss_rad_bc.cam.2033-2049.zonal.concat.nc"
    ),
    "30Gg_BW_2033_2049": (
        f"{MALONEY_BASE_URL}/30_Gg_emissions_case/"
        "BWma2000_f19_g17_30Gg_BC_emiss_rad_bc.cam.2033-2049.zonal.concat.nc"
    ),
    "100Gg_BW_2033_2049": (
        f"{MALONEY_BASE_URL}/100_Gg_emissions_case/"
        "BWma2000_f19_g17_100Gg_BC_emiss_rad_bc.cam.2033-2049.zonal.concat.nc"
    ),
    "10Gg_noBCSAD_BW_2000_2049": (
        f"{MALONEY_BASE_URL}/10_Gg_minus_BCSAD_case/"
        "BWma2000_f19_g17_10Gg_BC_emiss_minus_BC_SAD.cam.2000-2049.zonal.concat.nc"
    ),
    "control_FW_2028_2049": (
        f"{MALONEY_BASE_URL}/Control_simulation/"
        "FWma2000climo_default_case_fixed_rad_bc.cam.2028-2049.zonal.concat.nc"
    ),
    "10Gg_FW_2028_2049": (
        f"{MALONEY_BASE_URL}/10_Gg_emissions_case/"
        "FWma2000climo_f19_f19_mg17_BC_10Gg_case_fixed_num_err_rad_bc.cam.2028-2049.zonal.concat.nc"
    ),
    "30Gg_FW_2028_2049": (
        f"{MALONEY_BASE_URL}/30_Gg_emissions_case/"
        "FWma2000climo_f19_f19_mg17_BC_30Gg_case_fixed_num_err_rad_bc.cam.2028-2049.zonal.concat.nc"
    ),
    "100Gg_FW_2028_2049": (
        f"{MALONEY_BASE_URL}/100_Gg_emissions_case/"
        "FWma2000climo_f19_f19_mg17_BC_100Gg_case_fixed_num_err_rad_bc.cam.2028-2049.zonal.concat.nc"
    ),
}


def get_project_root() -> Path:
    """Return the root folder of this research repository."""
    return Path(__file__).resolve().parents[2]


def get_datasets_dir(custom_dir: Optional[str | Path] = None) -> Path:
    """
    Find the Google Drive Cloud `data/` folder used by this project.

    Order of preference: custom path -> CAS590_DATASETS_DIR -> <repo>/data.
    """
    if custom_dir is not None:
        return Path(custom_dir).resolve()
    env_dir = os.environ.get("CAS590_DATASETS_DIR")
    if env_dir:
        return Path(env_dir).resolve()
    return (get_project_root() / "data").resolve()


def get_barker_raw_dir(datasets_dir: Optional[Path] = None) -> Path:
    """Folder with Barker et al. (2024) raw launch/re-entry databases."""
    base = get_datasets_dir(datasets_dir)
    candidate = base / "raw" / "barker_2024"
    if candidate.exists():
        return candidate
    return base


def get_barker_code_dir(datasets_dir: Optional[Path] = None) -> Path:
    """Folder with the Barker inventory code, emission tables, and vertical grids."""
    raw_dir = get_barker_raw_dir(datasets_dir)
    return raw_dir / "cbarker211-Satellite-Megaconstellation-Emission-Inventory-Development-65ccfb3"


def get_barker_archive_dir(datasets_dir: Optional[Path] = None) -> Path:
    """Folder with processed 3D daily emission archives (compressed .tar.gz files)."""
    base = get_datasets_dir(datasets_dir)
    candidate = base / "processed" / "barker_2024_gridded"
    if candidate.exists():
        return candidate
    return base / "Global 3D rocket launch_#1"


def load_barker_launch_activity(datasets_dir: Optional[Path] = None) -> xr.Dataset:
    """Load the list of orbital launches for 2020-2022 (446 events)."""
    path = get_barker_raw_dir(datasets_dir) / "launch_activity_data_2020-2022.nc"
    if not path.exists():
        path = get_barker_code_dir(datasets_dir) / "databases" / "launch_activity_data_2020-2022.nc"
    return xr.open_dataset(path)


def load_barker_rocket_attributes(datasets_dir: Optional[Path] = None) -> xr.Dataset:
    """Load rocket stage/fuel details for the 79 vehicle types in the inventory."""
    path = get_barker_raw_dir(datasets_dir) / "rocket_attributes_2020-2022.nc"
    if not path.exists():
        path = get_barker_code_dir(datasets_dir) / "databases" / "rocket_attributes_2020-2022.nc"
    return xr.open_dataset(path)


def load_barker_reentry_activity(datasets_dir: Optional[Path] = None) -> xr.Dataset:
    """Load re-entering objects for 2020-2022 (3,622 events)."""
    path = get_barker_raw_dir(datasets_dir) / "reentry_activity_data_2020-2022.nc"
    if not path.exists():
        path = get_barker_code_dir(datasets_dir) / "databases" / "reentry_activity_data_2020-2022.nc"
    return xr.open_dataset(path)


def load_barker_emission_indices(datasets_dir: Optional[Path] = None) -> pd.DataFrame:
    """Load how much of each pollutant is emitted per kg of each rocket fuel."""
    path = get_barker_code_dir(datasets_dir) / "input_files" / "primary_emission_indices.csv"
    df = pd.read_csv(path, index_col=0)
    return df


def load_barker_chlorine_partitioning(datasets_dir: Optional[Path] = None) -> pd.DataFrame:
    """Load how solid-rocket chlorine splits into Cl, HCl, and Cl2 with altitude."""
    path = get_barker_code_dir(datasets_dir) / "chlorine_partitioning" / "chlorine_pei.csv"
    return pd.read_csv(path)


def load_geoschem_vertical_grid(levels: int = 47, datasets_dir: Optional[Path] = None) -> pd.DataFrame:
    """
    Load altitude layer edges (km) for the 47- or 72-layer atmospheric grid.

    The source CSV is top-down; we flip it so level 1 is near the surface.
    """
    if levels not in (47, 72):
        raise ValueError(f"Supported GEOS-Chem vertical levels are 47 or 72; got {levels}")
    path = get_barker_code_dir(datasets_dir) / "input_files" / f"geoschem_vertical_grid_{levels}.csv"
    df = pd.read_csv(
        path,
        header=None,
        names=["z_lower_km", "z_mid_km", "z_upper_km"],
    )
    # Flip so the surface is first and the upper atmosphere is last
    df = df.iloc[::-1].reset_index(drop=True)
    df["lev"] = df.index + 1
    df["dz_km"] = df["z_upper_km"] - df["z_lower_km"]
    # Lexicon: iloc[::-1] reverses row order; lev = 1..N from surface upward.
    #          dz_km = layer thickness = z_upper_km - z_lower_km.
    return df[["lev", "z_lower_km", "z_mid_km", "z_upper_km", "dz_km"]]


def load_barker_event_altitudes(datasets_dir: Optional[Path] = None) -> pd.DataFrame:
    """Load stage cutoff altitudes (BECO, MECO, SEI, SECO) for each rocket type."""
    path = get_barker_code_dir(datasets_dir) / "input_files" / "launch_event_altitudes.csv"
    return pd.read_csv(path)


def stream_barker_gridded_member(
    archive_name: str = "byproduct_emis_4x5_47L.tar.gz",
    member_substring: Optional[str] = None,
    datasets_dir: Optional[Path] = None,
) -> tuple[str, xr.Dataset]:
    """
    Open one day of 3D emissions from a compressed archive.

    Important: the .tar.gz is read in memory. Nothing is unpacked to disk.
    """
    archive_path = get_barker_archive_dir(datasets_dir) / archive_name
    if not archive_path.exists():
        raise FileNotFoundError(f"Archive not found in Cloud Drive: {archive_path}")

    with tarfile.open(archive_path, "r:gz") as tar:
        for member in tar:
            if not member.isfile():
                continue
            if not (member.name.endswith(".nc") or member.name.endswith(".nc4")):
                continue
            # Optional filter, e.g. pick one date like "20220727"
            if member_substring is not None and member_substring not in member.name:
                continue
            fobj = tar.extractfile(member)
            if fobj is None:
                continue
            # Keep the NetCDF bytes in memory rather than writing a temp file
            raw_bytes = io.BytesIO(fobj.read())
            ds = xr.open_dataset(raw_bytes, engine="h5netcdf").load()
            # Lexicon: tarfile opens .tar.gz; extractfile reads one member as bytes.
            #          BytesIO = in-memory file; h5netcdf opens NetCDF4; .load() pulls data into RAM.
            return member.name, ds

    raise FileNotFoundError(
        f"No matching NetCDF member (substring={member_substring!r}) found in {archive_name}"
    )


def load_brown_supplementary_tables(datasets_dir: Optional[Path] = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Load Brown et al. (2024) vehicle emission tables.

    Table S2 = pollutants per vehicle; Table S3 = vehicle family and launch sites.
    """
    base = get_datasets_dir(datasets_dir)
    xlsx_path = base / "raw" / "brown_2024" / "Emissions_Inventory_tables_v2.2.xlsx"
    if not xlsx_path.exists():
        xlsx_path = base / "Emissions_Inventory_tables_v2.2.xlsx"
    table_s2 = pd.read_excel(xlsx_path, sheet_name="Table S2")
    # Clean header newlines from the Excel sheet
    table_s2.columns = [
        " ".join(str(c).split()) for c in table_s2.columns
    ]

    raw_s3 = pd.read_excel(xlsx_path, sheet_name="Table S3", header=1)
    raw_s3.columns = [" ".join(str(c).split()) for c in raw_s3.columns]
    # Lexicon: read_excel loads a sheet into a DataFrame; " ".join(str(c).split()) flattens multiline headers.
    #          table_s2 = per-vehicle pollutants; raw_s3 = vehicle family / site metadata.
    return table_s2, raw_s3


def open_maloney_dataset(
    case_key: str,
    variables: Optional[list[str]] = None,
    datasets_dir: Optional[Path] = None,
) -> xr.Dataset:
    """
    Open a Maloney et al. (2022) CESM2/WACCM6 climate-model case.

    Prefer a Cloud Drive cache if present; otherwise stream from NOAA CSL over HTTPS.
    """
    if case_key not in MALONEY_REMOTE_FILES:
        raise KeyError(
            f"Unknown Maloney case_key {case_key!r}. Valid keys: {list(MALONEY_REMOTE_FILES)}"
        )

    url = MALONEY_REMOTE_FILES[case_key]
    filename = url.split("/")[-1]
    base = get_datasets_dir(datasets_dir)
    local_drive_candidate = base / "raw" / "maloney_2022" / filename

    # Use local Cloud Drive copy when available
    if local_drive_candidate.exists():
        ds = xr.open_dataset(local_drive_candidate, engine="scipy")
        if variables is not None:
            keep = [v for v in variables if v in ds]
            ds = ds[keep]
        # Lexicon: case_key indexes MALONEY_REMOTE_FILES; engine="scipy" reads NetCDF3.
        #          variables= keeps only named fields; .load() materializes lazy arrays.
        return ds.load()

    # Otherwise stream only the needed fields from the NOAA server
    fs = fsspec.filesystem("https")
    with fs.open(url, "rb") as remote_file:
        ds = xr.open_dataset(remote_file, engine="scipy")
        attrs = dict(ds.attrs)
        attrs["cas590_case_key"] = case_key
        attrs["cas590_source_url"] = url
        if variables is not None:
            keep = [v for v in variables if v in ds]
            ds = ds[keep].load()
        else:
            ds = ds.load()
        ds.attrs.update(attrs)
        # Lexicon: fsspec "https" opens a remote file-like object; attrs store provenance keys.
        return ds


IGEL_DOI = "https://doi.org/10.5281/zenodo.21667787"
ODGI_DRIVE_URL = "https://gml.noaa.gov/odgi/"
ODGI_CSV = "odgi_table1.csv_utm_source=chatgpt - odgi_table1.csv_utm_source=chatgpt.csv"
SBUV_URL = "https://acd-ext.gsfc.nasa.gov/Data_services/merged/data/sbuv_v87_mod.int_lyr.70-25.za.r3.txt"
SBUV_PDF = "acd-ext.gsfc.nasa.gov_Data_services_merged_data_sbuv_v87_mod.int_lyr.70-25.za.r3.txt.pdf"
EPA_ODS_URL = "https://www.epa.gov/ozone-layer-protection/ozone-depleting-substances"

IGEL_PROFILE_LAYOUT = {
    "propellant": ("input_data/propellant_profiles", "_propellant_use_profile.csv"),
    "primary": ("inventory/primary_exhaust_profiles", "_primary_exhaust_profile.csv"),
    "final": ("inventory/final_emission_profiles", "_final_emission_profile.csv"),
}
IGEL_GRID_FILES = {
    "discard_above_80km": "IGEL_2024_inventory.nc",
    "place_above_80km_in_top_layer": "IGEL_2024_above80km_toplayer_inventory.nc",
}


def get_completion_source_dir(path: str | Path | None = None) -> Path:
    """Find the shared Final Project/Datasets folder without copying its contents."""
    location = path or os.environ.get("CAS590_COMPLETION_DATASETS_DIR")
    return Path(location).expanduser().resolve() if location else get_project_root().parent / "Datasets"


def load_igel_catalog(source_dir: str | Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read the launch and vehicle lookup tables for emissions accounting."""
    base = get_completion_source_dir(source_dir) / "IGEL_2024" / "input_data"
    launches = pd.read_csv(base / "Launch_List.csv", dtype={"Launch_Tag": "string"})
    # Keep only catalog fields used for linking and dating the atmospheric records.
    launches = launches[["Launch_Tag", "Launch_Date", "LV_Type"]].copy()
    launches["Launch_Date"] = pd.to_datetime(
        launches["Launch_Date"].str.replace(r"\s+", " ", regex=True),
        format="%Y %b %d",
    )
    vehicles = pd.read_csv(base / "Launch_Vehicle_Data.csv")
    # Lexicon: Launch_Tag links profiles; LV_Type links vehicle and engine names.
    return launches, vehicles


def igel_profile_paths(kind: str, source_dir: str | Path | None = None) -> dict[str, Path]:
    """Index the published files by launch tag for one kind of profile."""
    directory, suffix = IGEL_PROFILE_LAYOUT[kind]
    root = get_completion_source_dir(source_dir) / "IGEL_2024" / directory
    return {p.name.removesuffix(suffix): p for p in sorted(root.glob(f"*{suffix}"))}


def open_igel_inventory(kind: str, source_dir: str | Path | None = None) -> xr.Dataset:
    """Open one gridded inventory without reading all the species into memory."""
    root = get_completion_source_dir(source_dir) / "IGEL_2024" / "inventory" / "inventory_netcdf"
    return xr.open_dataset(root / IGEL_GRID_FILES[kind])


def load_antarctic_odgi(source_dir: str | Path | None = None) -> pd.DataFrame:
    """Read NOAA's annual halogen record and leave the footnotes out of the data."""
    path = get_completion_source_dir(source_dir) / ODGI_CSV
    raw = pd.read_csv(path, dtype={"Year": "string"})
    records = raw.loc[raw["Year"].str.fullmatch(r"[0-9]{4}", na=False)].copy()
    records = records.rename(columns={
        "Year": "year", "SUM* (ppt)": "reactive_halogen_unlagged_ppt",
        "EESC SUM (ppt)": "eesc_ppt",
        "ODGI(old) Antarctic": "antarctic_odgi_old",
        "ODGI(new) Antarctic": "antarctic_odgi_revised",
    }).apply(pd.to_numeric, errors="raise")
    if records["year"].tolist() != list(range(1992, 2025)):
        raise ValueError(f"{path.name}: expected one ODGI record per year from 1992 through 2024")
    if records[["eesc_ppt", "antarctic_odgi_revised"]].isna().any().any():
        raise ValueError(f"{path.name}: revised ODGI or Antarctic EESC is missing")
    # Lexicon: unlagged halogen and EESC are different NOAA columns, not ozone measurements.
    return records.reset_index(drop=True)


def _web_source(url: str) -> tuple[bytes, dict[str, str]]:
    """Fetch an official source and fingerprint the exact bytes used."""
    with requests.get(url, timeout=(10, 60)) as response:
        response.raise_for_status()
        content = response.content
        # Lexicon: SHA-256 identifies a specific version even when the URL does not change.
        return content, {
            "source": response.url,
            "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "sha256": hashlib.sha256(content).hexdigest(),
            "last_modified": response.headers.get("Last-Modified", ""),
        }


SBUV_LAYER_COLUMNS = (
    "layers_01_08_du", "layers_01_09_du", "layer_09_du", "layer_10_du",
    "layer_11_du", "layer_12_du", "layer_13_du", "layer_14_du", "layer_15_du",
    "layers_16_21_du", "total_ozone_du",
)
SBUV_PRESSURE_BOUNDS_HPA = {
    "layers_01_08_du": (1013.25, 25.45),
    "layers_01_09_du": (1013.25, 16.06),
    "layer_09_du": (25.45, 16.06),
    "layer_10_du": (16.06, 10.13),
    "layer_11_du": (10.13, 6.393),
    "layer_12_du": (6.393, 4.034),
    "layer_13_du": (4.034, 2.545),
    "layer_14_du": (2.545, 1.606),
    "layer_15_du": (1.606, 1.013),
    "layers_16_21_du": (1.013, None),
}


def parse_sbuv_monthly(text: str, first_month: str = "1970-01", last_month: str = "2025-12") -> pd.DataFrame:
    """Read the original monthly zonal ozone tables and identify unusable cells."""
    if "V8.7 SBUV MOD Profile Layer Data" not in text[:512]:
        raise ValueError("Expected the original NASA SBUV V8.7 text, not the PDF or an HTML page")
    month_number = {name: n for n, name in enumerate(month_abbr) if n}
    starts = list(re.finditer(r"^([A-Z][a-z]{2})[ \t]+([0-9]{4})[ \t]*\r?$", text, re.M))
    months = [f"{m[2]}-{month_number[m[1]]:02d}" for m in starts]
    if months != pd.period_range(first_month, last_month, freq="M").astype(str).tolist():
        raise ValueError(f"SBUV month sequence does not cover {first_month} through {last_month}")

    expected_bins = [(lo, lo + 5) for lo in range(-90, 90, 5)]
    rows = []
    for i, (month, start) in enumerate(zip(months, starts)):
        end = starts[i + 1].start() if i + 1 < len(starts) else len(text)
        lines = [line.split() for line in text[start.end():end].splitlines() if line.strip()]
        if not lines or lines[0][:2] != ["Lat", "Bin"] or len(lines) != 37:
            raise ValueError(f"SBUV {month}: incomplete or unexpected latitude-band block")
        for fields, bounds in zip(lines[1:], expected_bins):
            if len(fields) != 13 or tuple(map(int, fields[:2])) != bounds:
                raise ValueError(f"SBUV {month}: bad row for latitude bin {bounds}")
            rows.append((month, *bounds, *map(float, fields[2:])))

    out = pd.DataFrame(rows, columns=["month", "lat_south_deg", "lat_north_deg", *SBUV_LAYER_COLUMNS])
    layers = list(SBUV_LAYER_COLUMNS[:-1])
    tropical = (out["lat_south_deg"] >= -20) & (out["lat_north_deg"] <= 20)
    if not np.isfinite(out[list(SBUV_LAYER_COLUMNS)]).all().all() or (out[list(SBUV_LAYER_COLUMNS)] < 0).any().any():
        raise ValueError("Unexpected non-finite or negative SBUV ozone value")
    if (out.loc[tropical, ["layers_01_08_du", "layer_09_du"]] != 0).any().any() or (
        out.loc[~tropical, "layers_01_09_du"] != 0
    ).any():
        raise ValueError("SBUV has nonzero values in structurally inapplicable layers")
    out.loc[tropical, ["layers_01_08_du", "layer_09_du"]] = float("nan")
    out.loc[~tropical, "layers_01_09_du"] = float("nan")
    layer_sum = out[layers].sum(axis=1)
    out["observed"] = out["total_ozone_du"] > 0
    out["profile_observed"] = layer_sum > 0
    paired = out["profile_observed"]
    # The source rounds totals to tenths of a DU and layers to thousandths.
    if ((layer_sum - out["total_ozone_du"]).abs()[paired] > 0.06).any() or (paired & ~out["observed"]).any():
        raise ValueError("SBUV reported layers do not close to the observed column within rounding")
    out.loc[~out["observed"], "total_ozone_du"] = float("nan")
    out.loc[~paired, layers] = float("nan")
    # Lexicon: observed tracks total-column coverage; profile_observed tracks layer coverage independently.
    return out


def load_sbuv_monthly(path: str | Path | None = None) -> tuple[pd.DataFrame, dict[str, str]]:
    """Read the official SBUV text online or use an explicitly supplied original copy."""
    if path is None:
        content, provenance = _web_source(SBUV_URL)
    else:
        path = Path(path)
        content = path.read_bytes()
        provenance = {"source": SBUV_URL, "local_path": str(path), "sha256": hashlib.sha256(content).hexdigest()}
    # Lexicon: provenance records the URL and hash for the exact text that was parsed.
    return parse_sbuv_monthly(content.decode("utf-8-sig")), provenance


def _odp_range(text: str) -> tuple[float | None, float | None]:
    """Keep the original endpoints even when EPA gives a range instead of one value."""
    if not text:
        return None, None
    values = [float(v) for v in re.split(r"\s*[-–—]\s*", text.replace("\xad", ""))]
    if len(values) not in (1, 2) or not 0 <= values[0] <= values[-1]:
        raise ValueError(f"Unexpected EPA ODP value: {text!r}")
    return values[0], values[-1]


def parse_epa_ods(html: bytes | str) -> pd.DataFrame:
    """Separate regulatory classes, Montreal Protocol ODPs, and WMO estimates."""
    tables = []
    for table in BeautifulSoup(html, "html.parser").find_all("table"):
        rows = [[c.get_text(" ", strip=True) for c in tr.find_all(["td", "th"], recursive=False)]
                for tr in table.find_all("tr")]
        if rows and rows[0][:4] == [
            "Chemical Name", "Lifetime, in years", "ODP1 (Montreal Protocol)", "ODP2 (WMO 2011)",
        ]:
            tables.append(rows[1:])
    if len(tables) != 2 or not all(tables) or not tables[0][0][0].startswith("Group ") or not tables[1][0][0].startswith("HCFC-"):
        raise ValueError("Expected EPA Class I and Class II ODS tables")

    out = []
    for ods_class, rows in zip(("I", "II"), tables):
        group = None
        for row in rows:
            if row and row[0].startswith("Group "):
                group = row[0].removeprefix("Group ")
                continue
            name, lifetime, odp1, odp2, _, _, cas = row
            name = re.sub(r"\s+(?=[0-9])", "", name) if name.startswith(("CCl", "CH")) else name
            formula_source = name.split("(", 1)[1].split(")", 1)[0] if "(" in name else name.split()[0]
            formula = re.sub(r"\s+", "", formula_source)
            if not re.fullmatch(r"(?:[A-Z][a-z]?[0-9]*)+", formula):
                raise ValueError(f"Cannot identify EPA molecular formula: {name!r}")
            low, high = _odp_range(odp1)
            wmo_low, wmo_high = _odp_range(odp2)
            out.append((ods_class, group, name, formula, cas or None, float(lifetime) if lifetime else None,
                        odp1 or None, low, high, odp2 or None, wmo_low, wmo_high))
    # Lexicon: odp1 is the Montreal Protocol value; odp2 is the WMO estimate. Blanks stay missing.
    return pd.DataFrame(out, columns=[
        "us_ods_class", "us_ods_group", "chemical_name_epa", "molecular_formula", "cas_number",
        "atmospheric_lifetime_years", "odp1_epa_text", "odp1_min", "odp1_max",
        "odp2_wmo_text", "odp2_wmo_min", "odp2_wmo_max",
    ])


def load_epa_ods() -> tuple[pd.DataFrame, dict[str, str]]:
    """Read the chemical reference tables directly from EPA."""
    content, provenance = _web_source(EPA_ODS_URL)
    return parse_epa_ods(content), provenance
