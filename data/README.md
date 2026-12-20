# Dataset Access & Cloud Storage Guide (`data/README.md`)

## Storage Policy: Google Drive Cloud + Remote Streaming (Zero Local Disk Extraction)

Per project architecture requirements:
1. **No raw datasets or simulation outputs are stored on local hard disk storage** outside the Google Drive Cloud mount.
2. **No raw NetCDF (`.nc`, `.nc4`), GRIB, or `.tar.gz`/`.zip` archives are committed to GitHub** (`data/raw/*`, `data/interim/*`, and `data/processed/*` are excluded via `.gitignore`).
3. All datasets are organized inside `data/` according to their processing tier:
   * **`data/raw/barker_2024/`**: Primary event databases (`launch_activity_data_2020-2022.nc`, `reentry_activity_data_2020-2022.nc`, `rocket_attributes_2020-2022.nc`), upstream codebase (`cbarker211-Satellite-Megaconstellation-Emission-Inventory-Development-65ccfb3/`), and raw archive zips.
   * **`data/raw/brown_2024/`**: Brown et al. (2024) 2019 inventory supplementary tables (`Emissions_Inventory_tables_v2.2.xlsx`, `vehicle_specific_references.pdf`, `README.md`).
   * **`data/interim/`**: Intermediate harmonized vertical profiles and scenario staging tables generated during processing.
   * **`data/processed/barker_2024_gridded/`**: Processed 3D daily gridded HEMCO/GEOS-Chem NetCDF4 emission archives (`byproduct_emis_4x5_47L.tar.gz`, `byproduct_emis_4x5_72L.tar.gz`, `byproduct_emis_2x25_47L.tar.gz`, `byproduct_emis_2x25_72L.tar.gz`), streamed directly into memory via `cas590_atmosphere.io.stream_barker_gridded_member()` without unpacking to disk.
4. Remote published model outputs (Maloney et al., 2022 CESM2/WACCM6 simulations on NOAA CSL) are streamed directly over HTTPS range requests via `cas590_atmosphere.io.open_maloney_dataset()` (or cached in `data/raw/maloney_2022/`).

---

## Directory Layout Inside `data/`

```text
data/
├── README.md
├── raw/
│   ├── .gitkeep
│   ├── barker_2024/
│   │   ├── launch_activity_data_2020-2022.nc
│   │   ├── reentry_activity_data_2020-2022.nc
│   │   ├── rocket_attributes_2020-2022.nc
│   │   ├── launch_reentry_airpollutant_co2_emissions_2020-2022.png
│   │   ├── cbarker211-Satellite-Megaconstellation-Emission-Inventory-Development-65ccfb3/
│   │   ├── Global 3D rocket launch_#1.zip
│   │   └── Satellite-Megaconstellation-Emission-Inventory-Development-v1.0.0.zip
│   └── brown_2024/
│       ├── Emissions_Inventory_tables_v2.2.xlsx
│       ├── vehicle_specific_references.pdf
│       └── README.md
├── interim/
│   └── .gitkeep
└── processed/
    ├── .gitkeep
    └── barker_2024_gridded/
        ├── byproduct_emis_2x25_47L.tar.gz
        ├── byproduct_emis_2x25_72L.tar.gz
        ├── byproduct_emis_4x5_47L.tar.gz
        └── byproduct_emis_4x5_72L.tar.gz
```

---

## Reference Data Sources

| Dataset | Citation & Source URL | Cloud Drive Location (`data/`) |
| :--- | :--- | :--- |
| **Barker et al. (2024)**<br>2020–2022 3D Launch & Re-entry Inventory | UCL Research Data Repository:<br>[https://rdr.ucl.ac.uk/articles/dataset/26325382](https://rdr.ucl.ac.uk/articles/dataset/26325382)<br>Codebase: [`cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development`](https://github.com/cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development) | • **Raw Databases & Code:** `data/raw/barker_2024/`<br>• **Processed 3D Gridded Archives:** `data/processed/barker_2024_gridded/` |
| **Brown et al. (2024)**<br>2019 Rocket Launch Emission Inventory | Zenodo (`10.5281/zenodo.6499776` / `10872533`):<br>[https://doi.org/10.5281/zenodo.6499776](https://doi.org/10.5281/zenodo.6499776) | • **Raw Tables & Docs:** `data/raw/brown_2024/`<br>*(3D file `launch_emissions_2019_v1.2.nc`, 2.97 GB, available on Zenodo record `10872533`)* |
| **Maloney et al. (2022)**<br>CESM2/WACCM6 Black Carbon Scenarios | NOAA CSL Model Data Archive:<br>[https://csl.noaa.gov/groups/csl8/modeldata/data/Maloney_etal_2021/](https://csl.noaa.gov/groups/csl8/modeldata/data/Maloney_etal_2021/) | • **Direct HTTPS Cloud Streaming** via `cas590_atmosphere.io.open_maloney_dataset()` (optional cache: `data/raw/maloney_2022/`) |
| **ERA5 Reanalysis**<br>Pressure-Level Reference Fields | Copernicus Climate Data Store (CDS):<br>[https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels) | • **Not downloaded locally** (optional cache: `data/raw/era5/`) |


## Public release: final integration sources

The archives named above are external prerequisites, not files included in this repository. Notebook 07 also requires IGEL 2024 ([Zenodo](https://doi.org/10.5281/zenodo.21667787)), Antarctic ODGI ([NOAA](https://gml.noaa.gov/odgi/)), NASA SBUV V8.7 R3 ([source text](https://acd-ext.gsfc.nasa.gov/Data_services/merged/data/sbuv_v87_mod.int_lyr.70-25.za.r3.txt)), and [EPA ODS tables](https://www.epa.gov/ozone-layer-protection/ozone-depleting-substances). See the [final manifest](../outputs/tables/07_dataset_manifest.csv) and `src/cas590_atmosphere/io.py` for formats, filenames and the source-directory configuration. The original NOAA CSV snapshot must conform to the columns expected by the loader. No third-party bulk or prepared-input inventories are deposited in this release.
