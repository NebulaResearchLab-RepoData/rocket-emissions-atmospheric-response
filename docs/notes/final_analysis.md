# Final analysis: Notebooks 08–13

The analysis follows the course completion brief. Run Notebook 07 first to produce the [harmonized input manifest](../../outputs/tables/07_dataset_manifest.csv), then use the `cas590-atmosphere` kernel to run 08–13. From the project root, `python scripts/run_completion.py` runs those six notebooks in order and stops if a prerequisite fails. It writes the output files without changing notebook sources.

## What goes where

- [08 — Ozone and halogens](../../notebooks/08_ods_and_ozone_recovery.ipynb): October ozone and Antarctic EESC are in separate panels and units. EPA ODP is a substance reference. Use the fixed-band series for a like-season comparison, not for ozone-hole area or minimum.
- [09 — Modern launch emissions](../../notebooks/09_modern_rocket_emissions.ipynb): vehicle, propulsion, engine and altitude comparisons. Primary engine indices are not post-plume measurements. The four integrated Starship/Super Heavy flights are modeled tests; missing BC and chlorine are not emissions of zero.
- [10 — Controlled experiments](../../notebooks/10_prospective_launch_experiments.ipynb): ascent-only sensitivities around the 2024 inventory, not calendar-year forecasts. Launch equivalents represent scenario weights, not a future manifest. The altitude cut is not a stratospheric boundary.
- [11 — Published response evidence](../../notebooks/11_ozone_response_assessment.ipynb): paper-specific ozone metrics and applicability. Separate tables correct the legacy diagnostics without changing the prior files. The S4 comparison is by mass only; pressure-weighted WACCM6 mixing ratio is not total-column ozone.
- [12 — Verification and uncertainty](../../notebooks/12_validation_and_uncertainty.ipynb): numerical closure, alternative height and observational definitions, an illustrative inventory stress test, and published response variability. These are separate uncertainty statements, not a common error bar.
- [13 — Synthesis](../../notebooks/13_scientific_synthesis.ipynb): [scientific findings](../../outputs/presentation/13_scientific_findings.md), [plain-English findings](../../outputs/presentation/13_plain_english_findings.md), and the [research poster](../../outputs/presentation/13_agu_scientific_poster.pdf).

Notebook 11 prefers the existing local Drive cache. Otherwise it reads the selected NetCDF3 variables and their coordinate metadata by byte range from NOAA; it does not create four full-file copies. The published paper comparisons use the metrics reported in each paper, which are distinct from these recalculated archive diagnostics.

The scenario fields are tabular masses in coarse month × latitude-band × height-band cells, based on launch-site latitude as a proxy. The equal-month and equal-latitude comparisons are mass-conserving redistribution experiments. They do not reconstruct plume locations or furnish native-grid forcing for a chemistry–climate model. The 15–80 km comparison table is separate from the field sensitivity that moves above-80 km mass into the top band.

## Boundaries for interpretation

The IGEL 2024, Barker 2020–2022, and Brown 2019 records do not share identical launch and re-entry coverage, chemical reporting, altitude definitions, or gridding. Notebook 07 preserves the separate harmonized inventories. Do not treat differences across those products as a measured historical emissions trend, add overlapping columns, or inject a legacy re-entry source into a modern ascent control.

The original computational result is a controlled comparison of reported modern vehicle emissions placed alongside observed ozone and historical halogen loading. A new ozone prediction would need a verified chemistry–transport or chemistry–climate simulation with plume speciation, spatial and temporal emission distributions, aerosol evolution, and meteorology. Chemistry and geography are not matched across the published references, so the results do not carry a forecast for 2026 or another future year.

The analysis validates modern scenario bookkeeping by rebuilding totals and reporting coverage from per-launch profiles and weights. That is not validation of the engine emission indices against flight measurements. The external-model evidence is checked against the cited case definitions, not calibrated to the modern fleet.
