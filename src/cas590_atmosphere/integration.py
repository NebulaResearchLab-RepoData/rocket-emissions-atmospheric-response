"""Verify the source files and prepare the tables the remaining notebooks will share."""

from __future__ import annotations

import hashlib
import re
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import pandas as pd

from . import emissions, io, preprocessing


STARSHIP_TEST_TAGS = frozenset({"IFT-3", "IFT-4", "IFT-5", "IFT-6"})


def _igel_log_totals(path: Path) -> pd.Series:
    """Read the supplier's reported NetCDF mass totals, in kg."""
    text = path.read_text(encoding="utf-8")
    _, start, totals = text.partition("Total emissions by species (kg):")
    if not start or "TOTAL_ALL_SPECIES" not in totals:
        raise ValueError(f"{path.name}: missing IGEL mass-verification table")
    summary, _, _ = totals.partition("Per-timestep species totals")
    values = re.findall(r"^  ([A-Za-z0-9_]+): ([0-9.eE+-]+)$", summary, re.M)
    if not values or len({key for key, _ in values}) != len(values):
        raise ValueError(f"{path.name}: missing or duplicate IGEL species totals")
    # Lexicon: the report totals are independent of our sum of the per-launch CSVs.
    return pd.Series({key: float(value) for key, value in values}, dtype=float)


def _igel_grid_checks(source_dir: Path, expected: dict[str, pd.Series]) -> pd.DataFrame:
    """Reconcile the CSV profiles against each gridded inventory's verification report."""
    root = source_dir / "IGEL_2024/inventory/inventory_netcdf"
    rows = []
    for kind, filename in io.IGEL_GRID_FILES.items():
        report = root / filename.replace(".nc", "_verification_log.txt")
        totals = _igel_log_totals(report)
        with io.open_igel_inventory(kind, source_dir) as ds:
            species = preprocessing.validate_igel_grid(ds)
            version = ds.attrs.get("software_version", "")
            if not version or ds.attrs.get("post_combustion") != "CSVEM":
                raise ValueError(f"{filename}: IGEL processing provenance is missing or unexpected")
        profile = expected[kind]
        if set(species) != set(totals.index) - {"TOTAL_ALL_SPECIES"} or set(species) != set(profile.index) - {"TOTAL_ALL_SPECIES"}:
            raise ValueError(f"{filename}: species mismatch between grid, profiles and verification report")
        difference = profile.reindex(totals.index) - totals
        if not np.allclose(profile.reindex(totals.index), totals, rtol=1e-7, atol=1e-6):
            raise ValueError(f"{filename}: IGEL CSV totals disagree with supplier report: {difference.abs().max():.4g} kg")
        for label in totals.index:
            rows.append((kind, filename, version, label, profile[label], totals[label], difference[label]))
    # Lexicon: profile_kg is our independent CSV sum; grid_report_kg is from the upstream verification log.
    return pd.DataFrame(rows, columns=[
        "above_80km_treatment", "netcdf_file", "generator_version", "species",
        "profile_kg", "grid_report_kg", "difference_kg",
    ])


def prepare_igel_inputs(source_dir: Path) -> dict[str, pd.DataFrame]:
    """Check joins and mass accounting; keep the modeled species separate."""
    launches, vehicles = io.load_igel_catalog(source_dir)
    by_tag = launches.set_index("Launch_Tag", verify_integrity=True).sort_index()
    if (len(by_tag), by_tag["LV_Type"].nunique()) != (223, 25) or not by_tag["Launch_Date"].dt.year.eq(2024).all():
        raise ValueError("Unexpected IGEL 2024 launch or vehicle coverage")
    if set(by_tag.index[by_tag["LV_Type"].str.startswith("Starship", na=False)]) != STARSHIP_TEST_TAGS:
        raise ValueError("IGEL Starship test-flight tags do not match the reviewed release")
    vehicle_engines = vehicles.set_index("LV_Type", verify_integrity=True).filter(regex=r"_Engine_Name$")
    engine_dir = source_dir / "IGEL_2024/input_data/engine_data"
    engine_files = {p.name.removesuffix("_primary_exhaust_indices.csv"): p
                    for p in engine_dir.glob("*_primary_exhaust_indices.csv")}
    paths = {kind: io.igel_profile_paths(kind, source_dir) for kind in io.IGEL_PROFILE_LAYOUT}
    for kind, entries in paths.items():
        if set(entries) != set(by_tag.index):
            raise ValueError(f"IGEL {kind} profile tags do not match the launch catalog")

    altitude_tables, launch_totals, engine_totals = [], [], []
    checked_engines = set()
    for tag, launch in by_tag.iterrows():
        prop, primary, final = (pd.read_csv(paths[kind][tag]) for kind in ("propellant", "primary", "final"))
        engines, prop_total = preprocessing.igel_profile_mass(prop, propellant=True)
        primary_mass, primary_total = preprocessing.igel_profile_mass(primary)
        final_mass, final_total = preprocessing.igel_profile_mass(final)
        if not np.allclose(engines.sum(axis=1), prop_total, rtol=1e-10, atol=1e-8):
            raise ValueError(f"{tag}: engine masses do not add up to the reported propellant mass")
        if not np.isclose(primary_total.sum(), prop_total.sum(), rtol=1e-9, atol=1e-6):
            raise ValueError(f"{tag}: published primary total differs from consumed propellant")
        if not np.allclose(final_mass.sum(axis=1), final_total, rtol=1e-9, atol=1e-8):
            raise ValueError(f"{tag}: final species do not add up to the reported final mass")

        expected = {s.replace(" ", "_") for s in vehicle_engines.loc[launch["LV_Type"]].dropna()}
        # The catalog gives the engine family for this launch; the profile gives its variant.
        if tag == "2024-128" and "Vulcain_2.1" in expected:
            expected.remove("Vulcain_2.1")
            expected.add("Vulcain_2.1_R62")
        if set(engines) != expected or not expected <= engine_files.keys():
            raise ValueError(f"{tag}: IGEL engine columns, vehicle, or index files do not match")
        for engine in expected - checked_engines:
            indices = pd.read_csv(engine_files[engine])
            if (indices.empty or indices["Species"].isna().any() or indices["Species"].duplicated().any()
                    or not np.isfinite(indices["Absolute_Mass_Fraction"]).all()
                    or (indices["Absolute_Mass_Fraction"] < 0).any()):
                raise ValueError(f"{engine}: invalid IGEL primary exhaust index table")
        checked_engines.update(expected)
        engine_totals.extend((tag, engine, kg) for engine, kg in engines.sum().items())

        fields = final[["ALTITUDE_MIN", "ALTITUDE_MAX"]].rename(columns={
            "ALTITUDE_MIN": "altitude_lower_km", "ALTITUDE_MAX": "altitude_upper_km",
        })
        fields = fields.assign(TOTAL_ALL_SPECIES=final_total).join(final_mass)
        chlorine = {s: preprocessing.igel_chlorine_mass_fraction(s) for s in final_mass if "CL" in s.upper()}
        fields["reported_elemental_cl_kg"] = final_mass[list(chlorine)].mul(pd.Series(chlorine, dtype=float)).sum(
            axis=1, min_count=1,
        )
        per_altitude = fields.groupby(["altitude_lower_km", "altitude_upper_km"]).sum(min_count=1).reset_index()
        altitude_tables.append(per_altitude.assign(launch_tag=tag))
        launch_totals.append((tag, prop_total.sum(), primary_total.sum(), primary_mass.sum().sum(), final_total.sum()))

    altitude = pd.concat(altitude_tables, ignore_index=True)
    midpoint = (altitude["altitude_lower_km"] + altitude["altitude_upper_km"]) / 2.0
    mass_columns = altitude.drop(columns=["altitude_lower_km", "altitude_upper_km", "launch_tag", "reported_elemental_cl_kg"])
    grid_checks = _igel_grid_checks(source_dir, {
        "discard_above_80km": mass_columns.loc[midpoint <= 80].sum(),
        "place_above_80km_in_top_layer": mass_columns.sum(),
    })
    launch_mass = pd.DataFrame(launch_totals, columns=[
        "launch_tag", "modeled_propellant_use_kg", "published_primary_total_kg",
        "sum_of_reported_primary_species_kg", "published_final_total_kg",
    ])
    per_launch = by_tag.reset_index().rename(columns={
        "Launch_Tag": "launch_tag", "Launch_Date": "launch_date", "LV_Type": "vehicle",
    }).merge(launch_mass, on="launch_tag", validate="one_to_one")
    per_launch["starship_test_flight"] = per_launch["launch_tag"].isin(STARSHIP_TEST_TAGS)
    rename_mass = {s: "final_total_kg" if s == "TOTAL_ALL_SPECIES" else f"final_{s}_kg" for s in mass_columns}
    # Lexicon: blank species/Cl masses mean the upstream profile did not report them; kg values are not mixing ratios.
    return {
        "igel_2024_launches": per_launch,
        "igel_2024_final_by_altitude": altitude.rename(columns=rename_mass),
        "igel_2024_engine_propellant": pd.DataFrame(engine_totals, columns=["launch_tag", "engine", "propellant_kg"]),
        "igel_2024_grid_mass_checks": grid_checks,
    }


def prepare_completion_inputs(
    source_dir: str | Path | None = None,
    *,
    sbuv_path: str | Path | None = None,
) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    """Prepare a source manifest and analysis inputs without rewriting raw data."""
    shared = io.get_completion_source_dir(source_dir)
    igel = prepare_igel_inputs(shared)
    odgi = io.load_antarctic_odgi(shared)
    sbuv, nasa_source = io.load_sbuv_monthly(sbuv_path)
    ods, epa_source = io.load_epa_ods()
    with io.load_barker_launch_activity() as launches, io.load_barker_rocket_attributes() as vehicles:
        _, barker = emissions.summarize_launch_activity_and_emissions(launches, vehicles, io.load_barker_emission_indices())
    brown, brown_catalog = io.load_brown_supplementary_tables()

    for source, suffix, target_suffix in [(barker, "_tons", "_kg"), (brown, " (tons)", " (kg)")]:
        units = {c: c.removesuffix(suffix) + target_suffix for c in source if c.endswith(suffix)}
        source[list(units)] = source[list(units)].apply(pd.to_numeric, errors="raise") * 1000
        source.rename(columns=units, inplace=True)

    layers = pd.DataFrame([
        (label, lower, upper) for label, (lower, upper) in io.SBUV_PRESSURE_BOUNDS_HPA.items()
    ], columns=["ozone_column", "pressure_lower_boundary_hpa", "pressure_upper_boundary_hpa"])
    inputs = {
        **igel, "noaa_antarctic_odgi": odgi, "nasa_sbuv_monthly": sbuv, "nasa_sbuv_pressure_layers": layers,
        "epa_ods_reference": ods, "barker_2020_2022_primary_by_dominant_fuel": barker,
        "brown_2019_stratospheric_per_vehicle": brown, "brown_2019_vehicle_catalog": brown_catalog,
    }
    odgi_hash = hashlib.sha256((shared / io.ODGI_CSV).read_bytes()).hexdigest()
    manifest = pd.DataFrame([
        {"dataset": "Barker", "coverage": "2020–2022", "source": "https://rdr.ucl.ac.uk/articles/dataset/26325382",
         "local_path": "Research Discovery/data/raw/barker_2024", "table": "barker_2020_2022_primary_by_dominant_fuel",
         "scope": "Primary launch emissions grouped by vehicle dominant fuel; not a final-emission grid."},
        {"dataset": "Brown", "coverage": "2019", "source": "https://doi.org/10.5281/zenodo.6499776",
         "local_path": "Research Discovery/data/raw/brown_2024/Emissions_Inventory_tables_v2.2.xlsx",
         "table": "brown_2019_stratospheric_per_vehicle",
         "scope": "Published per-vehicle stratospheric totals (Table S2); S3 catalog exported separately."},
        {"dataset": "IGEL", "coverage": "2024", "source": io.IGEL_DOI,
         "local_path": "Datasets/IGEL_2024", "table": "igel_2024_launches",
         "scope": "223 modeled launches, including four suborbital Starship tests; final emissions are post-combustion."},
        *[{"dataset": f"IGEL: {kind}", "coverage": "2024", "source": io.IGEL_DOI,
           "local_path": f"Datasets/IGEL_2024/inventory/inventory_netcdf/{filename}",
           "table": "igel_2024_grid_mass_checks",
           "scope": "Checked grid metadata; profile mass reconciled with supplier report under this altitude treatment."}
          for kind, filename in io.IGEL_GRID_FILES.items()],
        {"dataset": "NOAA Antarctic ODGI", "coverage": "1992–2024", "source": io.ODGI_DRIVE_URL,
         "local_path": f"Datasets/{io.ODGI_CSV}", "sha256": odgi_hash, "table": "noaa_antarctic_odgi",
         "scope": "NOAA EESC (ppt) and revised Antarctic ODGI; neither is observed ozone."},
        {"dataset": "NASA SBUV V8.7 r3", "coverage": "1970-01–2025-12", **nasa_source,
         "table": "nasa_sbuv_monthly",
         "scope": f"{sbuv['observed'].sum()} total-column bins and {sbuv['profile_observed'].sum()} profile bins; PDF not used."},
        {"dataset": "EPA ODS", "coverage": "Class I and II reference", **epa_source, "table": "epa_ods_reference",
         "scope": f"{len(ods)} EPA entries. Montreal Protocol ODP1 and WMO ODP2 kept separate."},
    ])
    # Lexicon: manifest links each source to a prepared table; inventories keep their original years and emission definitions.
    return manifest, inputs


def _write_csv(frame: pd.DataFrame, path: Path) -> None:
    """Replace a complete table, so a failed write cannot leave a partial CSV."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, suffix=".tmp", delete=False) as handle:
        pending = Path(handle.name)
    try:
        frame.to_csv(pending, index=False)
        pending.replace(path)
    finally:
        pending.unlink(missing_ok=True)


def save_completion_inputs(
    manifest: pd.DataFrame, inputs: dict[str, pd.DataFrame], root: Path | None = None,
) -> Path:
    """Save derived inputs on Drive and publish the manifest after the tables are written."""
    root = io.get_project_root() if root is None else root
    folder = root / "data/interim/final_inputs"
    for name, frame in inputs.items():
        _write_csv(frame, folder / f"{name}.csv")
    path = root / "outputs/tables/07_dataset_manifest.csv"
    indexed = manifest.assign(prepared_file=manifest["table"].map(lambda name: f"data/interim/final_inputs/{name}.csv"))
    _write_csv(indexed, path)
    # Lexicon: prepared_file is relative to the project root and can be reused by later notebooks.
    return path
