# Final-phase preflight and dataset integration

## Reproducibility preflight — December 12, 2026

The original test suite passed **7/7** before the new integration code was added. Notebooks 01–06 ran successfully with the registered `cas590-atmosphere` Jupyter kernel (`/opt/miniconda3/bin/python`, Python 3.14.9). An in-memory setup cell redirected their writes to `outputs/simulations/.completion-preflight/`; the original notebooks and outputs were not rewritten. All 11 PNG figures and 8 CSV tables from the rerun were byte-for-byte identical to the existing results. The ignored `report.json` in that directory records the notebook hashes, package versions, and execution status.

Versions used: NumPy 2.5.4, pandas 3.1.0, xarray 2026.9.0, SciPy 1.18.1, netCDF4 1.7.5.1.post1, h5netcdf 1.8.2, cftime 1.6.6.1, fsspec 2026.9.0, aiohttp 3.14.5, Matplotlib 3.11.2, openpyxl 3.1.5, nbclient 0.11.0, nbformat 5.11.1, jupyter-client 8.10.0, ipykernel 7.4.0, pytest 9.2.0. Notebook 07 also used Requests 2.34.2 and Beautiful Soup 4.15.0.

Baseline inputs were the Drive Barker 2020–2022 NetCDF records, tables and compressed grid archive (`data/raw/barker_2024`, `data/processed/barker_2024_gridded`); the Brown 2019 supplementary workbook (`data/raw/brown_2024`); and the [NOAA CSL Maloney archive](https://csl.noaa.gov/groups/csl8/modeldata/data/Maloney_etal_2021/) for the matched BW control and 10/30/100 Gg/year cases. The earlier remote loading stall did not recur in the full rerun. Some of the original notebooks reported a missing-cell-ID format warning, but execution succeeded.

The Maloney products are **benchmarks derived from published WACCM6 simulations**, not atmospheric simulations of the project's fleet scenarios. Neither the rerun nor Notebook 07 corrects the preliminary scientific diagnostics listed in Section 8 of the completion brief.

## Notebook 07 handoff

Run [`07_final_dataset_integration.ipynb`](../../notebooks/07_final_dataset_integration.ipynb) in the same Jupyter kernel. It reads IGEL and NOAA from the sibling `Final Project/Datasets` folder. If that directory is mounted elsewhere, set `CAS590_COMPLETION_DATASETS_DIR`. For the earlier Barker and Brown loaders, `CAS590_DATASETS_DIR` still points to the `Research Discovery/data` layout. NASA and EPA are fetched directly from their official sites. The NASA loader can also take an explicit path to the original `.txt` when a verified copy is available.

The [source manifest](../../outputs/tables/07_dataset_manifest.csv) records coverage, source links, and prepared file locations. Eleven derived CSVs live in the gitignored `data/interim/final_inputs/` folder. Web source hashes and retrieval times identify the downloaded versions; the supplied NASA PDF was not parsed or used.

- **Notebook 08:** `nasa_sbuv_monthly.csv`, `nasa_sbuv_pressure_layers.csv`, `noaa_antarctic_odgi.csv`, and `epa_ods_reference.csv`. NASA covers 672 monthly blocks and 36 latitude bands: 18,063 bins have observed total column ozone and 17,326 have layer data. Preserve total-only observations and keep missing/inapplicable layers blank. NOAA provides 33 annual records; revised Antarctic ODGI and EESC are separate from ozone. The EPA extract has 90 Class I/II entries, with Montreal Protocol and WMO values in separate fields.
- **Notebooks 09 and 10:** The IGEL launch, altitude, engine propellant, and grid-check tables are separate from the Barker primary-emission and Brown stratospheric comparison tables. The inventories have different years, coverage, and emission definitions even after converting mass to kg. Notebook 07 does not remap native grids onto a common atmospheric grid.

### IGEL verification and limitations

- The launch list joins one-to-one with all three profile sets (223 tags and 25 vehicle labels). The used engine columns join to index files, including the `Vulcain_2.1_R62` variant recorded in the `2024-128` profile. The four Starship records are suborbital tests. The final profiles report NO and H₂O but do not report BC or chlorine species for those flights; those absences remain blank.
- The final species sum matches the reported final mass. Consumed propellant matches the published primary totals; the sum of individual reported primary species differs from those totals by about **15.3 kg across the inventory**. Both primary quantities are retained as supplied. Final emissions already include plume chemistry; the Barker afterburning correction is not reapplied.
- The released NetCDF metadata were checked. Independently summing the final profiles by altitude-bin center reproduces the supplier verification-log totals for both cases: **105.26 kt** when the above-80 km bins are excluded and **130.94 kt** when their mass is retained at the top. This cross-check verifies the published mass accounting, not an independent reintegration of the NetCDF volumetric rates. The top-layer case does not locate the actual high-altitude emissions.
- Elemental chlorine is computed only from reported chlorine-bearing species. This is a mass diagnostic, not an assigned ODP, a prediction of ozone loss, or a measure of stratospheric ozone recovery.
