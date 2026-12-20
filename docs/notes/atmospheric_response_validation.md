# Stage II Atmospheric Response & Validation (`docs/notes/atmospheric_response_validation.md`)

**Organizations:** Arizona State University, UC Berkeley, Monash University  
**Contributors:** Derick F. Tangap, MS, Jinyang (Jay) Li, PhD, and Gerry Nagtzaam, JD  
**Model Stage:** Stage II — Atmospheric response loop (`Emissions` → `Atmospheric response model` → `Aerosol, temperature, and ozone responses` → `Validation and uncertainty analysis`)

---

## 1. Purpose in the Launch Atmospheric Processes Model

Stage I built launch futures and altitude-resolved emissions (`scenarios.py`, Notebook 05).  
Stage II asks what those emissions do to the atmosphere, using **published** CESM2/WACCM6 outputs from Maloney et al. (2022) rather than running a full chemistry-climate model in this repository.

Diagram path covered here:

1. Emissions by species and altitude (Stage I / S4 bridge)
2. Atmospheric data and uncertainties (Maloney control + injection cases)
3. Atmospheric response model (published WACCM6; consumed, not re-run)
4. Aerosol, temperature, and ozone responses (`ΔT`, `ΔO3`, `Δbc_a4`)
5. Validation and uncertainty analysis (linearity test + experiment guardrails)

Governance scenarios and Decision Theater inputs remain **out of scope** for this stage (science/policy firewall).

---

## 2. What the code does

| Function | Role |
|---|---|
| `comparisons.compute_multi_variable_anomalies` | Scenario − control for T, O3, and BC together |
| `comparisons.evaluate_atmospheric_response_suite` | Loop over 10 / 30 / 100 Gg/yr and build linearity tables |
| `comparisons.bridge_stage1_to_maloney` | Compare S4 stratospheric BC tons/yr to Maloney’s 10 Gg/yr target |
| `comparisons.summarize_response_validation` | Short validation table for notebooks and the research log |
| `visualization.plot_zonal_response_anomalies` | Latitude–pressure maps for any response variable |
| `visualization.plot_scaling_linearity_summary` | Actual vs linear-benchmark curves |

---

## 3. Scientific checks (unchanged guardrails)

* Compare only matched experiment families (`BWma2000` with `BWma2000`).
* Average over the post-spin-up window `2034–2049` (model years under year-2000 conditions).
* Do **not** assume temperature or ozone scale linearly with BC mass; test it.
* Physical metrics stay separate from regulatory thresholds.

---

## 4. Primary notebook

`notebooks/06_atmospheric_response_validation.ipynb`

---

## 5. Key reference

Maloney, C. M., Portmann, R. W., Ross, M. N., & Rosenlof, K. H. (2022). The climate and ozone impacts of black carbon emissions from global rocket launches. *Journal of Geophysical Research: Atmospheres*, 127(12), e2021JD036373. https://doi.org/10.1029/2021JD036373
