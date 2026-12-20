# External Credit Log — Launch Scenarios & Altitude-Resolved Emissions

**Document:** `docs/external_credit_log.md`  
**Date:** 2026-11-14  
**Organizations:** Arizona State University, UC Berkeley, Monash University  
**Contributors:** Derick F. Tangap, MS, Jinyang (Jay) Li, PhD, and Gerry Nagtzaam, JD  
**Model stage:** Stage I — Physical Forcing (`Launch scenarios` $\rightarrow$ `Emissions by species and altitude`)  
**Local implementation:** `src/cas590_atmosphere/scenarios.py`  
**Companion note:** `docs/notes/launch_scenarios_barker2024.md`

This log records the external papers, datasets, and source code that the CAS 590 launch-scenario module adapts. Equations, staging windows, and emission indices below are credited to those sources. The five scenario definitions are original experimental designs for this workspace; they use the credited methods and do not replace the published inventories.

---

## 1. Credit boundary

| Item | Status | Credit |
| :--- | :--- | :--- |
| Vertical propellant-burn profile ($0$–$105\text{ km}$, $5\text{ km}$ increments) | Adapted | Ross & Sheaffer (2014), as implemented in Barker et al. (2024) |
| Vehicle stage cutoff windows (BECO, MECO, SEI, SECO) and reusable Falcon 9 / Falcon Heavy burn fractions | Adapted | Barker et al. (2024) codebase |
| Altitude-dependent afterburning for BC, thermal $\text{NO}_x$, $\text{CO}/\text{CO}_2$, $\text{H}_2\text{O}$, and chlorine | Adapted | National Academies (2021), as coded in Barker et al. (2024) |
| Primary emission indices by propellant | Used as published inputs | Barker et al. (2024), `primary_emission_indices.csv` |
| 2020–2022 launch, rocket, and re-entry inventories | Used as published data | Barker et al. (2024); UCL Research Data Repository |
| $10\text{ Gg yr}^{-1}$ and $30\text{ Gg yr}^{-1}$ stratospheric BC climate experiments | Comparison targets | Maloney et al. (2022) |
| 2019 worldwide launch inventory (cross-check) | Comparison inventory | Brown et al. (2024) |
| Five CAS 590 scenario IDs and fleet multipliers | Original to this workspace | CAS 590; built on the sources above |
| Chlorine mass-fraction profiles | Used as published inputs | Gomberg, Zittel & Leone data, via Barker et al. (2024) `chlorine_pei.csv` |

---

## 2. Software and data provenance

**Paper.** Barker, C. R., Marais, E. A., et al. (2024). *Global 3D rocket launch and re-entry air pollutant and $\text{CO}_2$ emissions at the onset of the megaconstellation era.* *Earth's Future*, 12, e2024EF004684.

**Code.** [`cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development`](https://github.com/cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development), v1.0.0. Zenodo DOI: [`10.5281/zenodo.13136211`](https://doi.org/10.5281/zenodo.13136211).

**Dataset.** UCL Research Data Repository, [https://rdr.ucl.ac.uk/articles/dataset/26325382](https://rdr.ucl.ac.uk/articles/dataset/26325382).

The repository translates **Node 1 (`Launch scenarios`)** into **Node 2 (`Emissions by species and altitude`)** in three coupled steps. The files inspected for this module are:

| Source file | Role |
| :--- | :--- |
| `distribute_emis_func.py` | Ross & Sheaffer cumulative burn profile and interpolation onto a fine vertical grid |
| `alt_emis_func.py` | Altitude-dependent afterburning emission indices |
| `calculate_gridded_emissions_for_2020-2022.py` | Vehicle-specific stage windows, reusable-stage fractions, and re-entry ablation layers |

Local functions that carry those methods:

| Credited source | Local function in `scenarios.py` |
| :--- | :--- |
| `get_ross_profiles` | `get_ross_sheaffer_profile` |
| `interp_prop_mass` | `interpolate_propellant_fraction_on_grid` |
| `calculate_bc_ei` | `calculate_bc_ei` |
| `calculate_nox_ei` | `calculate_thermal_nox_ei` |
| `calculate_co_ei` | `calculate_co_co2_ei` |
| Water-vapor plus $\text{H}_2$ oxidation | `calculate_h2o_ei` |
| `calculate_cl_ei` | `calculate_chlorine_ei` |

---

## 3. Vertical propellant burn distribution

**Credit:** Ross & Sheaffer (2014); Barker et al. (2024), `distribute_emis_func.py` and `calculate_gridded_emissions_for_2020-2022.py`.

### 3.1 Ross & Sheaffer cumulative burn profile

`get_ross_profiles` (lines 98–118) supplies the empirical $5\text{ km}$ incremental propellant-mass burn distribution from $0$ to $105\text{ km}$. In that profile, $79\%$ of propellant is burned below $100\text{ km}$ and $21\%$ above $100\text{ km}$. `interp_prop_mass` (lines 120–144) interpolates the cumulative curve onto a $0.1\text{ km}$ vertical grid. This workspace then samples that curve onto the GEOS-Chem 47-layer and 72-layer grids, both of which end at $80.58\text{ km}$.

### 3.2 Vehicle-specific stage cutoff windows

`calculate_gridded_emissions_for_2020-2022.py` (lines 430–605 and 1438–1464) assigns each stage to a flight-event altitude window from `launch_event_altitudes.csv`. Where a vehicle-specific window is unavailable, the configuration-class fallbacks (km) are:

| Event | Fallback altitudes (km) |
| :--- | :--- |
| Booster cutoff (`booster_cutoff_alts`) | $66,\ 55,\ 29,\ 0,\ 0,\ 0$ |
| Main-engine cutoff (`MECO_alts`) | $220,\ 120,\ 64,\ 90,\ 56,\ 52$ |
| Second-stage ignition (`SEI_alts`) | $229,\ 120,\ 64,\ 103,\ 61,\ 59$ |
| Second-stage cutoff (`SECO_alts`) | $356,\ 232,\ 216,\ 312,\ 176,\ 149$ |

Stage windows used by the inventory:

* **Boosters:** $0\text{ km} \rightarrow z_{\text{BECO}}$.
* **Stage 1:** $z_{\text{FEI}} \rightarrow z_{\text{MECO}}$. Reusable Falcon 9 / Falcon Heavy ascent keeps $93.2\%$ of stage propellant for ocean landings or $87.6\%$ for ground landings. The reusable entry burn is $5.6\%$ of stage propellant over $54.7$–$70.0\text{ km}$. The landing burn is $1.2\%$ over $0$–$3.3\text{ km}$.
* **Stage 2:** $z_{\text{SEI}} \rightarrow z_{\text{SECO}}$, scaled by the fraction of the trajectory that occurs below the $80.58\text{ km}$ model top.
* **Re-entry ablation:** distributed across the mesospheric burnup zone ($\sim 60$–$80\text{ km}$): layers 46–47 on the 47-layer grid, or layers 65–72 on the 72-layer grid.

---

## 4. Altitude-dependent afterburning emission indices

**Credit:** National Academies of Sciences, Engineering, and Medicine (2021), *Commercial Space Vehicle Emissions Modeling*, [https://doi.org/10.17226/26142](https://doi.org/10.17226/26142), as implemented in Barker et al. (2024), `alt_emis_func.py`.

Primary emission indices ($\text{PEI}$, $\text{g kg}^{-1}$ propellant) are not held constant with height. The source model reduces plume afterburning in the denser lower atmosphere and reduces afterburning efficiency in the tenuous upper stratosphere and mesosphere.

### 4.1 Black carbon

`calculate_bc_ei`, lines 6–24:

$$\text{EI}_{\text{BC}}(z) = \text{PEI}_{\text{BC}} \times \max\!\Big(0.04,\; \min\!\big(1.0,\; 0.04\,\exp(0.12\,(z - 15))\big)\Big) \quad [\text{g kg}^{-1}]$$

Below $15\text{ km}$, plume afterburning oxidizes $96\%$ of primary soot, so $\text{EI}_{\text{BC}} = 0.04\,\text{PEI}_{\text{BC}}$. Above $15\text{ km}$, afterburning quenches exponentially until $\text{EI}_{\text{BC}}(z)$ reaches $100\%$ of $\text{PEI}_{\text{BC}}$ near $z \approx 41.8\text{ km}$.

### 4.2 Thermal $\text{NO}_x$

`calculate_nox_ei`, lines 26–43:

$$\text{EI}_{\text{NO}_x,\text{thermal}}(z) = 33\,\exp(-0.26\,z) \quad [\text{g kg}^{-1}]$$

This thermal term is added to fuel-bound $\text{PEI}_{\text{NO}_x}$ ($10\text{ g kg}^{-1}$ for hypergolic propellants).

### 4.3 Carbon monoxide and carbon dioxide

`calculate_co_ei`, lines 45–67:

$$\text{EI}_{\text{CO}}(z) = \min\!\Big(\text{PEI}_{\text{CO}},\; 0.0025\,\exp(0.067\,z)\,(\text{PEI}_{\text{CO}_2} + \text{PEI}_{\text{CO}})\Big)$$

$$\text{EI}_{\text{CO}_2}(z) = \text{PEI}_{\text{CO}_2} + \frac{44.01}{28.01}\big(\text{PEI}_{\text{CO}} - \text{EI}_{\text{CO}}(z)\big)$$

The factor $44.01/28.01$ is the molar-mass ratio $M_{\text{CO}_2}/M_{\text{CO}}$ used when oxidized $\text{CO}$ is counted as $\text{CO}_2$.

### 4.4 Water vapor and hydrogen oxidation

$$\text{EI}_{\text{H}_2\text{O}}(z) = \text{PEI}_{\text{H}_2\text{O}} + \frac{M_{\text{H}_2\text{O}}}{M_{\text{H}_2}}\,\text{PEI}_{\text{H}_2}$$

In the local module, $M_{\text{H}_2\text{O}} = 18.016$ and $M_{\text{H}_2} = 2.016$.

### 4.5 Chlorine species

`calculate_cl_ei`, lines 69–98, interpolates altitude-dependent mass fractions $f_{\text{HCl}}(z)$, $f_{\text{Cl}}(z)$, and $f_{\text{Cl}_2}(z)$ from `chlorine_partitioning/chlorine_pei.csv` (Gomberg, Zittel & Leone) such that

$$f_{\text{HCl}} + f_{\text{Cl}} + f_{\text{Cl}_2} = 1.$$

### 4.6 Primary indices used by the scenarios

These $\text{PEI}$ values are taken from Barker et al. (2024), `primary_emission_indices.csv`, and are the constants named in the scenario definitions:

| Propellant | $\text{PEI}_{\text{BC}}$ ($\text{g kg}^{-1}$) | Other indices named in the scenarios |
| :--- | :--- | :--- |
| Kerosene (RP-1/LOX) | $22$ | Reference hydrocarbon for megaconstellation growth |
| Methane ($\text{CH}_4$/LOX) | $5$ | $\text{PEI}_{\text{H}_2\text{O}} = 446\text{ g kg}^{-1}$ |
| Solid | $16$ | $\text{PEI}_{\text{Al}_2\text{O}_3} = 328\text{ g kg}^{-1}$; $\text{PEI}_{\text{Cl}_y} = 217\text{ g kg}^{-1}$ |
| Hypergolic | — | Fuel-bound $\text{PEI}_{\text{NO}_x} = 10\text{ g kg}^{-1}$, plus the thermal term above |

---

## 5. CAS 590 scenarios that depend on the credited methods

The scenario builder compares five cases on the 47-layer and 72-layer grids ($0$–$80.58\text{ km}$). Fleet counts for `S0` are the Barker et al. (2024) 2022 inventory. Multipliers in `S1`–`S4` are CAS 590 experimental choices. Emission totals are computed with the credited afterburning equations, not with constant emission indices.

| Scenario ID | Name | Definition and credited inputs |
| :--- | :--- | :--- |
| `S0_Baseline_2022` | 2022 Historical Baseline (Barker et al., 2024) | Observed 2022 launch fleet: 186 launches (112 kerosene, 40 hypergolic, 32 solid, 1 hydrogen, 1 methane), including 40 megaconstellation launches. |
| `S1_Megaconstellation_3x_Kerosene` | High-cadence kerosene megaconstellation expansion | $3\times$ scaling of megaconstellation cadence dominated by reusable RP-1/kerosene vehicles (`Falcon 9 v1.2`, `Soyuz-2-1B`). Tests reusable entry-burn BC injection at $54.7$–$70\text{ km}$. |
| `S2_HeavyLift_Methane_Transition` | Methane/LOX heavy-lift transition | Replaces kerosene megaconstellation growth with methalox. Uses $\text{PEI}_{\text{BC}} = 5\text{ g kg}^{-1}$ against $22\text{ g kg}^{-1}$ for kerosene, and $\text{PEI}_{\text{H}_2\text{O}} = 446\text{ g kg}^{-1}$, to compare BC mitigation with upper-stratospheric water-vapor increase. |
| `S3_Solid_SRB_Surge` | Solid-propellant and space-tourism surge | Elevated solid-rocket-motor cadence with $\text{PEI}_{\text{BC}} = 16\text{ g kg}^{-1}$, $\text{PEI}_{\text{Al}_2\text{O}_3} = 328\text{ g kg}^{-1}$, and $\text{PEI}_{\text{Cl}_y} = 217\text{ g kg}^{-1}$. Isolates co-emitted alumina and reactive chlorine in the stratosphere ($15$–$50\text{ km}$). |
| `S4_Maloney_10Gg_30Gg_Bridge` | GCM forcing bridge ($10$ and $30\text{ Gg yr}^{-1}$ BC) | Fleet multiplier and propellant mix, under the Barker et al. afterburning equations, required to reach the $10\text{ Gg yr}^{-1}$ and $30\text{ Gg yr}^{-1}$ stratospheric BC burdens in Maloney et al. (2022). The checked-in spec `S4_Maloney_10Gg_BC_Benchmark` in `scenarios.py` is the $10\text{ Gg yr}^{-1}$ member of this bridge. |

---

## 6. Bibliographic credit

1. **Barker, C. R., Marais, E. A., et al. (2024).** Global 3D rocket launch and re-entry air pollutant and $\text{CO}_2$ emissions at the onset of the megaconstellation era. *Earth's Future*, 12, e2024EF004684.
   * Dataset: [https://rdr.ucl.ac.uk/articles/dataset/26325382](https://rdr.ucl.ac.uk/articles/dataset/26325382)
   * Code: [https://github.com/cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development](https://github.com/cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development) (v1.0.0, Zenodo DOI: [`10.5281/zenodo.13136211`](https://doi.org/10.5281/zenodo.13136211))
2. **National Academies of Sciences, Engineering, and Medicine (2021).** *Commercial Space Vehicle Emissions Modeling.* Washington, DC: The National Academies Press. [https://doi.org/10.17226/26142](https://doi.org/10.17226/26142). Source of the altitude-dependent BC, $\text{CO}$, and thermal $\text{NO}_x$ afterburning parameterizations in `alt_emis_func.py`.
3. **Ross, M., & Sheaffer, P. (2014).** Radiative forcing caused by rocket engine emissions. *Earth's Future*, 2(4), 177–196. [https://doi.org/10.1002/2013EF000160](https://doi.org/10.1002/2013EF000160). Source of the $5\text{ km}$ cumulative vertical propellant-burn profile in `distribute_emis_func.py`.
4. **Brown, T. F. M., Bannister, M. K., Revell, L. E., Sukhodolov, T., & Rozanov, E. (2024).** Worldwide rocket launch emissions 2019: An inventory for use in global models. *Earth System Science Data*, 16, 2971–2990. [https://doi.org/10.5281/zenodo.6499776](https://doi.org/10.5281/zenodo.6499776).
5. **Maloney, C. M., Portmann, R. W., Ross, M. N., & Rosenlof, K. H. (2022).** The climate and ozone impacts of black carbon emissions from global rocket launches. *Journal of Geophysical Research: Atmospheres*, 127(12), e2021JD036373. [https://doi.org/10.1029/2021JD036373](https://doi.org/10.1029/2021JD036373).

Chlorine partitioning inputs are further credited to the Gomberg, Zittel & Leone profiles distributed with the Barker et al. (2024) code as `chlorine_partitioning/chlorine_pei.csv`.

---

## 7. Related files in this workspace

* `docs/notes/launch_scenarios_barker2024.md` — scientific note for the same stage
* `docs/dataset_catalog.md` — file-level description of the Barker, Brown, and Maloney archives
* `docs/modeling_assumptions.md` — guardrails on propellant heterogeneity and grid harmonization
* `src/cas590_atmosphere/scenarios.py` — local implementation of the credited algorithms and scenario specs
