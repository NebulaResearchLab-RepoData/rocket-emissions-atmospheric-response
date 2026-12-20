# CAS 590 Research Log (`docs/research_log.md`)

## Entry 001 — Phases 1–2 Workspace Assembly, Dataset Audit & Baseline Verification
**Date:** 2026-11-04  
**Organizations:** Arizona State University, UC Berkeley, Monash University  
**Contributors:** Derick F. Tangap, MS, Jinyang (Jay) Li, PhD, and Gerry Nagtzaam, JD

### 1. Environment & Storage Architecture Verified
* **Workspace Location:** Mounted inside Google Drive Cloud (`.../CAS 590/Course Material /Final Project/Research Discovery`).
* **Storage Policy Enforced:** Zero raw datasets or simulation outputs stored on local Mac disk outside the Google Drive Cloud mount; raw data excluded from Git via `.gitignore`.
* **Python & Jupyter Kernel:** Configured `/opt/miniconda3` (`Python 3.14.9`) with `numpy 2.5.4`, `pandas 3.1.0`, `scipy 1.18.1`, `xarray 2026.9.0`, `netCDF4 1.7.5`, `h5netcdf 1.8.2`, `h5py 3.16.0`, `dask 2026.8.0`, `matplotlib 3.11.2`, `cftime 1.6.6`, `fsspec 2026.9.0`, `aiohttp 3.14.5`, and `pytest 9.2.0`. Registered Jupyter kernel `cas590-atmosphere` (`Python 3.14 (CAS 590 Atmosphere)`).

### 2. Dataset Discovery & Verification Summary
1. **Barker et al. (2024) 2020–2022 Inventory (`../Datasets/`):**
   * Verified `launch_activity_data_2020-2022.nc` (446 launches: 114 in 2020, 146 in 2021, 186 in 2022; megaconstellation launches rose from 19 to 40).
   * Verified `rocket_attributes_2020-2022.nc` (79 rocket configurations across 5 propellant types: Kerosene, Solid, Hypergolic, Hydrogen, Methane).
   * Verified `reentry_activity_data_2020-2022.nc` (3,622 re-entry objects; total ablatable mass grew from 3,036 t in 2020 to 4,929 t in 2022).
   * Verified in-memory streaming of `byproduct_emis_*.tar.gz` archives (`4x5` and `2x25` horizontal grids, `47L` and `72L` GEOS-Chem vertical grids) without unpacking archives to local disk.
2. **Brown et al. (2024) 2019 Inventory (`../Datasets/`):**
   * Verified `Emissions_Inventory_tables_v2.2.xlsx` (`Table S2` & `Table S3`, 66 vehicles with per-launch stratospheric $\text{CO}_2$, $\text{H}_2\text{O}$, BC, $\text{NO}_x$, $\text{Cl}_x$, and Alumina in tons) and `README.md`.
   * Documented remote Zenodo location (`record 10872533`) for the 2.97 GB 3D file `launch_emissions_2019_v1.2.nc`.
3. **Maloney et al. (2022) CESM2/WACCM6 Outputs (NOAA CSL Archive):**
   * Verified direct HTTPS range-request streaming (`fsspec` + `scipy` NetCDF3 backend) of `Control_simulation`, `10_Gg_emissions_case`, `30_Gg_emissions_case`, `100_Gg_emissions_case`, and `10_Gg_minus_BCSAD_case` (`2033-2049` post-spin-up window, 192 months, 70 hybrid levels, 96 latitudes) with zero local disk footprint.
4. **ERA5 Reanalysis:**
   * Confirmed not downloaded locally; documented CDS acquisition procedure and coordinate/calendar differences relative to free-running WACCM6 time-slice/transient experiments.

---

## Entry 002 — Stage II Atmospheric Response & Validation
**Date:** 2026-11-14  
**Organizations:** Arizona State University, UC Berkeley, Monash University  
**Contributors:** Derick F. Tangap, MS, Jinyang (Jay) Li, PhD, and Gerry Nagtzaam, JD

### Progress against the Launch Atmospheric Processes Model
* Extended `comparisons.py` for multi-variable anomalies (`T`, `O3`, `bc_a4`), a Stage I→Maloney BC bridge (`bridge_stage1_to_maloney`), and a compact validation summary.
* Extended `visualization.py` with generic zonal response maps and linearity summary plots.
* Added Notebook `06_atmospheric_response_validation.ipynb` and note `docs/notes/atmospheric_response_validation.md`.
* Governance / Decision Theater remain outside this stage (science/policy firewall).

---

## Entry 003 — Final-phase preflight and Notebook 07

**Date:** 2026-12-12

The original seven tests and Notebooks 01–06 passed in the configured environment. All 19 regenerated outputs matched the preserved figures and tables byte for byte. Notebook 07 then generated a [source manifest](../outputs/tables/07_dataset_manifest.csv) and 11 prepared tables on Drive, using the original NASA SBUV text instead of the truncated PDF. See [final dataset integration](notes/final_dataset_integration.md) for the execution record, versions, verification limits, and Notebook 08–09 handoff.

---

## Entry 004 — Final scientific analysis

The [final analysis guide](notes/final_analysis.md) links the 08–13 notebooks, outputs, and reproducibility instructions. This phase treats observed ozone, estimated halogen loading, inventory-based emission experiments, and published chemistry–climate runs as different kinds of evidence. Historical trend estimates depend on the sampled latitude band and start year; the co-occurring decline in Antarctic EESC is not a causal attribution to or away from rocket launches.

**Verification, December 12, 2026:** Notebooks 08, 09, and 10 ran in order against the prepared inputs from Notebook 07. The older archive-reading route reached the Notebook 11 cell timeout; the retry used verified NetCDF3 byte ranges for the same NOAA cases. Notebook 11 finished in 73 seconds, then 12 and 13 ran successfully in the same sequence. All 33 automated tests passed in the unchanged environment documented in Entry 003. Notebook sources and preliminary S0–S4 outputs were not rewritten by execution.

The eight fleet cases contain 40 scenario–species rows. Independently replayed scenario masses agree with the saved tables to a maximum finite difference of `1.49e-8 kg`. The two altitude-boundary choices and the two gridded IGEL accounting treatments remain separate. The published-study screen did not establish an applicable ozone response for any new fleet. The reported historical trend, the scenario sensitivities and the final poster are in [presentation outputs](../outputs/presentation/).
