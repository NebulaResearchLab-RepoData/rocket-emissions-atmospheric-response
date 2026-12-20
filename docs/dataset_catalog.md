# CAS 590 Dataset Catalog (`docs/dataset_catalog.md`)

This catalog documents the verified structure, dimensions, coordinates, units, calendars, and completeness status of all datasets inspected for Phases 1–2. Private machine-local user paths are omitted; paths are referenced relative to the repository's Google Drive Cloud `data/` directory (`data/raw/`, `data/interim/`, `data/processed/`) or remote cloud endpoints.

---

## 1. Barker et al. (2024) — Global 3D Rocket Launch & Re-entry Inventory (2020–2022)

* **Source URL:** [https://rdr.ucl.ac.uk/articles/dataset/26325382](https://rdr.ucl.ac.uk/articles/dataset/26325382)
* **Code & Database Repository:** `cbarker211-Satellite-Megaconstellation-Emission-Inventory-Development-65ccfb3` (v1.0.0)
* **Completeness Status:** **Complete in Google Drive Cloud (`data/raw/barker_2024/` and `data/processed/barker_2024_gridded/`)**

### 1.1 Event & Vehicle NetCDF Databases
Located in `data/raw/barker_2024/` and `data/raw/barker_2024/cbarker211-.../databases/`:

| File Name | Size | Dimensions | Variables & Units | Notes / Conventions |
| :--- | :--- | :--- | :--- | :--- |
| `launch_activity_data_2020-2022.nc` | 114.6 KB | `launches: 446` | • `COSPAR_ID` (`<U8`)<br>• `Date` (`<U8`, `YYYYMMDD`)<br>• `Time(UTC)` (`float64`, UTC decimal hours)<br>• `Longitude` (`float64`, `Degrees`)<br>• `Latitude` (`float64`, `Degrees`)<br>• `Rocket_Name` (`<U34`)<br>• `DISCOSweb_Rocket_ID` (`int64`)<br>• `Megaconstellation_Flag` (`bool`) | Covers 446 orbital launches across 2020 (114), 2021 (146), and 2022 (186). Megaconstellation launches grow from 19 (2020) to 40 (2022). |
| `rocket_attributes_2020-2022.nc` | 59.5 KB | `rockets: 79` | • `Rocket_Name` (`<U34`)<br>• `Booster_No` (`<U1`)<br>• `Booster_PropMass`, `Stage1_PropMass`..`Stage4_PropMass` (`float64`, `kg`)<br>• `Booster_Fuel_Type`, `Stage1_Fuel_Type`..`Stage4_Fuel_Type` (`<U10`: `Kerosene`, `Solid`, `Hypergolic`, `Hydrogen`, `Methane`, `""`)<br>• `Booster_StageMass`, `Stage1_StageMass`..`Stage4_StageMass` (`float64`, `kg`)<br>• `Fairing_Mass` (`float64`, `kg`)<br>• `Proxy_Rocket` (`<U18`) | Stage-by-stage propellant mass and fuel classification for 79 distinct launch vehicle configurations. Missing stages use `0.0` mass and empty string `""` fuel type. |
| `reentry_activity_data_2020-2022.nc` | 1.13 MB | `reentries: 3622` | • `COSPAR_ID` (`<U10`), `Object_Name` (`<U27`), `Category` (`<U2`)<br>• `Date` (`<U8`, `YYYYMMDD`), `Time (UTC)` (`float64`)<br>• `Latitude`, `Longitude` (`float64`, `Degrees`)<br>• `Ablatable_Mass`, `Other_Mass` (`float64`, `kg`)<br>• `Ablation_Degree`, `Percent_Aluminium` (`float64`)<br>• `Megaconstellation_Flag` (`int8`), `Location_Constraint` (`int64`)<br>• `Apogee` (`float64`, `km`) | Tracks 3,622 re-entering objects (stages, boosters, payloads, fairings). Total ablatable mass increases from 3,036 tons (2020) to 4,929 tons (2022). |
| `discosweb_reentries_2020-2022.nc` | 1.03 MB | `discosweb_reentries: 3568` | • `DISCOSweb_Reentry_Name` (`<U85`)<br>• `DISCOSweb_Reentry_Mass` (`float64`, `kg`)<br>• `DISCOSweb_Reentry_ID` (`<U11`)<br>• `DISCOSweb_Reentry_Class` (`<U30`)<br>• `DISCOSweb_Reentry_Epoch` (`<U10`) | Raw DISCOSweb reentry lookup database. |

### 1.2 Gridded 3D Daily Emission Archives (Streamed In-Memory from Cloud Drive)
Located in `data/processed/barker_2024_gridded/`:
* `byproduct_emis_4x5_47L.tar.gz` (77.2 MB) — $4^\circ \times 5^\circ$ horizontal grid, 47 GEOS-Chem vertical levels (up to 80.58 km)
* `byproduct_emis_4x5_72L.tar.gz` (107.1 MB) — $4^\circ \times 5^\circ$ horizontal grid, 72 GEOS-Chem vertical levels (up to 80.58 km)
* `byproduct_emis_2x25_47L.tar.gz` (217.4 MB) — $2^\circ \times 2.5^\circ$ horizontal grid, 47 GEOS-Chem vertical levels
* `byproduct_emis_2x25_72L.tar.gz` (321.8 MB) — $2^\circ \times 2.5^\circ$ horizontal grid, 72 GEOS-Chem vertical levels

**Internal Daily NetCDF4 Structure** (e.g., `47/2022/07/byproduct_emis_nonsmc_4x5_47L_20220727.nc4` and `byproduct_emis_smc_...`):
* **Coordinates:**
  * `time`: `(24,)` hourly `datetime64[ns]` steps for each UTC day
  * `lev`: `(47,)` or `(72,)` integer GEOS-Chem model levels (`positive: up`, mapped to altitude in km via `geoschem_vertical_grid_47.csv` / `geoschem_vertical_grid_72.csv`)
  * `lat`: `float32` (`degrees_north`)
  * `lon`: `float32` (`degrees_east`)
* **Variables (all in flux units of `kg/m2/s`):**
  * `launch_bc` (Launch Black Carbon emissions)
  * `launch_h2o` (Launch $\text{H}_2\text{O}$ emissions)
  * `launch_co` (Launch $\text{CO}$ emissions)
  * `launch_nox_thermal`, `launch_nox_fuel`, `reentry_nox` ($\text{NO}_x$ emissions)
  * `launch_al`, `reentry_al` ($\text{Al}_2\text{O}_3$ alumina emissions)
  * `launch_hcl`, `launch_cl`, `launch_cl2` (Chlorine species)

### 1.3 Auxiliary Input Tables (`input_files/`)
* `primary_emission_indices.csv`: Primary emission indices ($\text{g kg}^{-1}$ propellant burned) across 5 fuel types (`Hypergolic`, `Kerosene`, `Solid`, `Hydrogen`, `Methane`) for `H2O`, `H2`, `CO`, `CO2`, `BC`, `NOx`, `Al2O3`, `Cly`.
* `geoschem_vertical_grid_47.csv` & `geoschem_vertical_grid_72.csv`: Lower, midpoint, and upper altitudes (km) for each GEOS-Chem vertical layer.
* `launch_event_altitudes.csv`: Vehicle-specific BECO, MECO, SEI, and SECO staging altitudes (km).

---

## 2. Brown et al. (2024) — 2019 Rocket Launch Emission Inventory

* **Source URL:** [https://doi.org/10.5281/zenodo.6499776](https://doi.org/10.5281/zenodo.6499776) (Zenodo Record `10872533`, University of Canterbury)
* **Completeness Status:**
  * **Present in Google Drive Cloud (`data/raw/brown_2024/`):**
    * `Emissions_Inventory_tables_v2.2.xlsx`:
      * `Table S2`: Per-launch stratospheric emissions (in metric tons) for 66 rocket vehicles across 6 species: `Stratospheric CO2 (tons)`, `Stratospheric H2O (tons)`, `Stratospheric Black Carbon (tons)`, `Stratospheric NOx (tons)`, `Stratospheric Clx (tons)`, and `Stratospheric Alumina (tons)`.
      * `Table S3`: Vehicle family, country, and associated launch sites for the 66 rocket configurations.
    * `vehicle_specific_references.pdf` (93 KB)
    * `README.md` (962 B): Documents the 3D gridded dataset specification (`time: 12` months in 2019, `lat: 179` from $-89^\circ$ to $89^\circ$, `lon: 360` from $0^\circ$ to $359^\circ$, `elev: 80` from $1$ to $80\text{ km}$).
  * **Remote Only (Not in Local/Drive Folder):**
    * `launch_emissions_2019_v1.2.nc` (2.97 GB HDF5/NetCDF4 at `https://zenodo.org/api/records/10872533/files/launch_emissions_2019_v1.2.nc/content`).

---

## 3. Maloney et al. (2022) — CESM2/WACCM6 Black Carbon Injection Simulations

* **Source URL:** [https://csl.noaa.gov/groups/csl8/modeldata/data/Maloney_etal_2021/](https://csl.noaa.gov/groups/csl8/modeldata/data/Maloney_etal_2021/)
* **Completeness Status:** **Accessible via Direct HTTPS Cloud Streaming (`fsspec` + `scipy` NetCDF3 backend)** without downloading gigabytes to local disk.
* **Experiment Structure:**
  * **`BWma2000_*`**: Transient interactive-ocean coupled simulations initialized with year 2000 SSTs and middle-atmosphere chemistry (50 simulation years: `2000-2033` + `2033-2049`, where `2033-2049` provides the final 16-year quasi-equilibrium window, 192 monthly steps).
  * **`FWma2000climo_*`**: Time-slice simulations with repeating year 2000 climatological SSTs (`2000-2027` + `2028-2049`).
  * **Scenarios Available:**
    * `Control_simulation/` (baseline without extra rocket BC)
    * `10_Gg_emissions_case/` ($10\text{ Gg yr}^{-1}$ rocket BC injection)
    * `30_Gg_emissions_case/` ($30\text{ Gg yr}^{-1}$ rocket BC injection)
    * `100_Gg_emissions_case/` ($100\text{ Gg yr}^{-1}$ rocket BC injection)
    * `10_Gg_minus_BCSAD_case/` ($10\text{ Gg yr}^{-1}$ BC without heterogeneous surface area density chemical feedback)
* **Grid & Coordinates (Zonal Mean Files `*.zonal.concat.nc`):**
  * `time`: 192 monthly steps in `2033-2049` (`cftime.DatetimeNoLeap` calendar, units `days since 2000-01-01`). **Note:** Simulation years `2000–2049` represent model integration years under year-2000 boundary conditions, **not** historical/forecast calendar years.
  * `lev`: 70 hybrid sigma-pressure levels (`hPa` approximate midpoint pressure $p = a_k P_0 + b_k PS$, from $\sim 5.96 \times 10^{-6}\text{ hPa}$ mesosphere/lower thermosphere to surface).
  * `lat`: 96 latitude bands ($-90^\circ$ to $+90^\circ$, $\sim 1.89^\circ$ spacing).
  * **Key Variables:** `T` (Temperature, `K`), `O3` (Ozone volume mixing ratio, `mol/mol`), `bc_a4` & `bc_a1` (primary/aged black carbon mass mixing ratio, `kg/kg`), `Z3` (Geopotential height, `m`), `U` (Zonal wind, `m/s`), `FUS`/`FUL` (upwelling shortwave/longwave fluxes).

---

## 4. ERA5 Pressure-Level Reanalysis

* **Source URL:** [https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels)
* **Completeness Status:** **Not Present Locally.**
* **Scientific Role:** Observational atmospheric reference background. Note that Maloney et al. (2022) `BWma2000`/`FWma2000` simulations use year-2000 boundary conditions (`365_day` no-leap calendar), so baseline stratospheric structure (`T`, `U`, `Z3`, `O3`) in Notebook 03 is established using the WACCM6 `Control_simulation` reference climatology, with explicit documentation of how ERA5 reanalysis coordinates (`level` in `hPa`, `proleptic_gregorian` calendar) map to WACCM hybrid levels when observational comparisons are performed.
