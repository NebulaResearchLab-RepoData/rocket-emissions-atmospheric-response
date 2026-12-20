# Scientific Observation & Dissection of CAS 590 Outputs

**Organizations:** Arizona State University, UC Berkeley, Monash University  
**Contributors:** Derick F. Tangap, MS, Jinyang (Jay) Li, PhD, and Gerry Nagtzaam, JD  
**Scope:** Factual interpretation of `outputs/figures/` and `outputs/tables/` from Notebooks 01–06  
**Temporal note:** Results are historical (2020–2022) inventories and scenario / WACCM6 response comparisons. They are **not** calendar-year forecasts to 2026.

---

## 1. What was observed (Stage I — emissions)

### 1.1 Geographic inventory (`01_launch_reentry_inventory_map.png`)

- **Launches (n = 446, 2020–2022)** cluster at known spaceports, mostly Northern Hemisphere mid-latitudes (~20°–60°N). Megaconstellation launches (n = 86) co-locate with those same sites; they are not a separate geographic class.
- **Re-entries (n = 3,622)** are globally distributed, denser between ~30°S and ~60°N, with ablating mass spanning orders of magnitude (log₁₀ scale). Launch injection is point-source; re-entry alumina loading is spatially diffuse.

### 1.2 Propellant-resolved historical emissions (`02_emissions_by_propellant_2020_2022.png`, `annual_emissions_by_fuel_2020_2022.csv`)

| Year | Orbital launches (approx.) | Dominant BC source | Dominant Al₂O₃ source |
| :--- | ---: | :--- | :--- |
| 2020 | ~114 | Kerosene | Solid |
| 2021 | ~146 | Kerosene | Solid |
| 2022 | ~186 | Kerosene (~1,293 t primary BC) | Solid (~4,284 t primary Al₂O₃) |

**Observations:**
1. Launch cadence and kerosene-linked primary BC rise from 2020 → 2022.
2. Primary Al₂O₃ is almost entirely solid-motor driven; it dips in 2021 then roughly doubles by 2022 (~2.7 → ~4.4 kt).
3. Hydrogen contributes water vapor and negligible BC; methane appears only in 2022 at very small propellant mass (~267 t).

### 1.3 Afterburning and vertical injection (`02_vertical_injection_profile_sample.png`, `05_launch_scenarios_vertical_profiles.png`)

- Effective BC emission index EI_BC(z) rises sharply above the tropopause (~15 km): tropospheric afterburning oxidizes most primary soot; above ~15 km quenching raises EI_BC toward the primary index (kerosene PEI ≈ 22 g kg⁻¹).
- Scenario vertical BC and H₂O profiles peak near **~55 km** (upper stratosphere / lower mesosphere), consistent with Ross–Sheaffer ascent burn mapping onto the GEOS-Chem 47-layer grid.

### 1.4 Scenario suite totals (`launch_scenarios_emissions_summary.csv`, Notebook 05)

| Scenario | Stratospheric BC (z ≥ 15 km) [t yr⁻¹] | Strat. H₂O [t yr⁻¹] | Strat. Al₂O₃ launch [t yr⁻¹] | Strat. Cl_y [t yr⁻¹] |
| :--- | ---: | ---: | ---: | ---: |
| **S0** 2022 baseline | 471 | 18,487 | 2,081 | 1,377 |
| **S1** 3× kerosene mega | 1,192 | 39,820 | 2,081 | 1,377 |
| **S2** methane heavy-lift | 442 | 38,480 | 2,081 | 1,377 |
| **S3** 3× solid | 742 | 30,543 | 6,243 | 4,130 |
| **S4** Maloney 10 Gg bridge | 6,036 | 198,053 | 6,243 | 4,130 |

**Dissection:**
- **S1** roughly 2.5× S0 stratospheric BC while leaving solid-linked Al₂O₃/Cl_y unchanged → isolates kerosene/megaconstellation BC and re-entry Al₂O₃ growth.
- **S2** keeps stratospheric BC near or below S0 (~442 vs 471 t) but raises H₂O nearly to S1 levels → BC reduction vs H₂O trade-off under methalox transition.
- **S3** triples solid Al₂O₃ and Cl_y (~2.1 → 6.2 kt Al₂O₃; ~1.4 → 4.1 kt Cl_y) with moderate BC increase → chlorine / alumina pathway.
- **S4** is a scale bridge to Maloney’s 10 Gg yr⁻¹ BC case, not a near-term operational forecast.

Afterburning correction is large: S0 primary (uncorrected) BC ≈ 1,308 t vs afterburned total ≈ 493 t (~62% reduction relative to primary PEI application without altitude quenching).

### 1.5 Stage I → Maloney bridge (`06_stage1_maloney_bc_bridge.csv`)

- S4 stratospheric BC ≈ **6,036 t yr⁻¹** ≈ **0.60** of Maloney’s 10,000 t yr⁻¹ (10 Gg yr⁻¹) target.
- Total afterburned BC ≈ 6,298 t yr⁻¹ ≈ **0.63** of that target.
- Interpretation: S4 approaches but does not fully equal the published WACCM6 injection mass under the Stage I afterburning + vertical mapping used here; response maps from Maloney remain the external atmospheric-response reference, not a re-run of WACCM inside this repo.

---

## 2. What was observed (Stage II — atmospheric response)

Source: published CESM2/WACCM6 Maloney et al. (2022) cases at **10 / 30 / 100 Gg yr⁻¹** rocket BC, anomalies relative to matched Control, post-spin-up window under year-2000 boundary conditions. Not a 2026 forecast.

### 2.1 Control baseline structure (`03_waccm6_control_baseline.png`)

- Zonal-mean **T**, **U**, and **O₃** show expected middle-atmosphere structure: stratopause warming band, polar night jet signature, tropical ozone maximum ~1–10 hPa. This is the reference state for Δ fields.

### 2.2 Temperature response (`06_maloney_delta_T_scenarios.png`, `04_*`, `06_maloney_T_scaling_evaluation.csv`)

| BC injection | Strat. mean ΔT [K] | Peak max ΔT [K] | Actual / linear ratio |
| ---: | ---: | ---: | ---: |
| 10 Gg yr⁻¹ | 0.383 | 2.05 | 1.00 (reference) |
| 30 Gg yr⁻¹ | 1.064 | 3.74 | **0.926** (near-linear) |
| 100 Gg yr⁻¹ | 3.233 | 8.08 | **0.844** (sub-linear) |

**Spatial pattern:** Lower–middle stratosphere warming intensifies with injection rate; at 100 Gg yr⁻¹, warming is strongest in NH mid/high latitudes (~100–1 hPa) with mesospheric cooling pockets aloft. Linear extrapolation from 10 Gg overpredicts stratospheric-mean warming at 100 Gg (benchmark 3.83 K vs actual 3.23 K).

### 2.3 Ozone response (`06_maloney_delta_O3_scenarios.png`, `06_maloney_O3_scaling_evaluation.csv`)

| BC injection | Strat. mean ΔO₃ | Actual / linear ratio |
| ---: | ---: | ---: |
| 10 Gg yr⁻¹ | −2.51×10⁻⁸ | 1.00 |
| 30 Gg yr⁻¹ | −7.49×10⁻⁸ | **0.996** (near-linear) |
| 100 Gg yr⁻¹ | −2.05×10⁻⁷ | **0.817** (sub-linear) |

**Spatial pattern:** Middle-stratosphere ozone decreases (especially tropics ~1–50 hPa) coexist with lower-stratosphere tropical ozone increases at higher injections (redistribution / compensating structure). Mean column of the analysis domain remains net negative. Sub-linearity is stronger for O₃ than for T at 100 Gg yr⁻¹.

### 2.4 Stratospheric BC aerosol (`06_maloney_delta_bc_a4_scenarios.png`, `06_maloney_bc_a4_scaling_evaluation.csv`)

| BC injection | Strat. mean Δbc_a4 | Actual / linear ratio |
| ---: | ---: | ---: |
| 10 Gg yr⁻¹ | 5.73×10⁻¹¹ | 1.00 |
| 30 Gg yr⁻¹ | 1.71×10⁻¹⁰ | **0.997** |
| 100 Gg yr⁻¹ | 5.40×10⁻¹⁰ | **0.943** |

Aerosol burden stays closer to linear than temperature or ozone through 100 Gg yr⁻¹ (ratio still ≥ 0.94).

### 2.5 Linearity summary (`06_response_scaling_linearity.png`, `06_response_validation_summary.csv`)

- **10 → 30 Gg yr⁻¹:** T, O₃, and bc_a4 remain near-linear (ratios ≈ 0.93–1.00).
- **10 → 100 Gg yr⁻¹:** T and O₃ become clearly **sub-linear** (0.84 and 0.82); bc_a4 remains nearer linear (0.94).
- Scientific implication: response magnitude cannot be assumed proportional to BC mass across the full Maloney injection range; validation requires the published multi-case suite, not 10 Gg–only scaling.

---

## 3. Cross-cutting factual conclusions

1. **Historical forcing (2020–2022):** Kerosene dominates primary BC growth; solids dominate Al₂O₃ and Cl_y; activity is geographically concentrated at launches and diffuse at re-entry.
2. **Altitude physics matter:** Afterburning strongly suppresses tropospheric EI_BC; stratospheric/mesospheric burns dominate effective soot yield per kg propellant.
3. **Scenario levers are chemically distinct:** S1 (BC), S2 (H₂O vs BC), S3 (Al₂O₃/Cl_y), S4 (mass bridge to Maloney).
4. **Atmospheric response:** Stratospheric warming and mid-stratospheric ozone loss strengthen with BC injection; both show sub-linear mean scaling by 100 Gg yr⁻¹ relative to a 10 Gg linear benchmark.
5. **Scope limit:** No ERA5-driven or calendar projection into 2026 is present in these outputs.

---

## 4. Source files

| Class | Path |
| :--- | :--- |
| Figures | `outputs/figures/01_*.png` … `06_*.png` |
| Tables | `outputs/tables/*.csv` |
| Method notes | `docs/notes/launch_scenarios_barker2024.md`, `docs/notes/atmospheric_response_validation.md` |
