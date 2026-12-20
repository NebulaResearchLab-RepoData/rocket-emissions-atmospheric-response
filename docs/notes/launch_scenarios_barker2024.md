# Stage I Launch Scenarios & Altitude-Resolved Emissions (`docs/notes/launch_scenarios_barker2024.md`)

**Organizations:** Arizona State University, UC Berkeley, Monash University  
**Contributors:** Derick F. Tangap, MS, Jinyang (Jay) Li, PhD, and Gerry Nagtzaam, JD  
**Model Stage:** Stage I — Physical Forcing & Atmospheric Modeling Loop (`Launch scenarios` $\rightarrow$ `Emissions by species and altitude`)

---

## 1. Purpose & Role in the Launch Atmospheric Processes Model

In the **Launch Atmospheric Processes Model** diagram, **Node 1 (`Launch scenarios`)** feeds directly into **Node 2 (`Emissions by species and altitude`)**, which then drives the central **`Atmospheric response model`**.

To ensure physical fidelity and avoid equating launch counts with uniform emissions, `src/cas590_atmosphere/scenarios.py` implements the altitude-dependent propellant burn and plume afterburning algorithms from [`cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development`](https://github.com/cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development) (**Barker et al., 2024**, located in `data/raw/barker_2024/cbarker211-...`).

---

## 2. Physical Equations & Parameterizations

### 2.1 Vertical Propellant Burn Distribution (`distribute_emis_func.py`)
Following **Ross & Sheaffer (2014)** and `distribute_emis_func.py:get_ross_profiles()`, cumulative propellant consumption across altitude $z \in [0, 105]\text{ km}$ is interpolated onto the GEOS-Chem 47-layer or 72-layer vertical grid (`geoschem_vertical_grid_47.csv` / `72.csv`, $0\text{–}80.58\text{ km}$):
* Approximately $79\%$ of total orbital ascent propellant is consumed below $80.58\text{ km}$, while $21\%$ is burned in the thermosphere/exosphere above the $80.58\text{ km}$ upper model boundary.
* Solid rocket boosters (`Solid`) burn between $0\text{ km}$ and $z_{\text{BECO}} \approx 55\text{ km}$, depositing their exhaust directly across the troposphere and stratosphere ($15\text{–}55\text{ km}$).

### 2.2 Altitude-Dependent Plume Afterburning (`alt_emis_func.py`)
Primary Emission Indices ($\text{PEI}$, in $\text{g kg}^{-1}$ propellant burned from `primary_emission_indices.csv`) are modified by secondary combustion (afterburning) as the exhaust plume mixes with ambient atmospheric oxygen (**National Academies, 2021**; **Barker et al., 2024**):

1. **Black Carbon ($\text{BC}$) Effective Emission Index (`calculate_bc_ei`):**
   $$\text{EI}_{\text{BC}}(z) = \text{PEI}_{\text{BC}} \times \max\!\Big(0.04,\; \min\!\big(1.0,\; 0.04\,\exp(0.12\,(z - 15))\big)\Big) \quad [\text{g kg}^{-1}]$$
   * For $z \le 15\text{ km}$ (troposphere), high ambient pressure sustains intense plume afterburning that oxidizes $96\%$ of primary soot ($\text{EI}_{\text{BC}} = 0.04\,\text{PEI}_{\text{BC}}$).
   * Above $15\text{ km}$ (stratosphere), declining ambient pressure quenches afterburning exponentially until $\text{EI}_{\text{BC}}(z)$ reaches $100\%$ of $\text{PEI}_{\text{BC}}$ at $z \approx 41.8\text{ km}$.
   * Consequently, upper-stratospheric and mesospheric rocket burns produce up to **$25\times$ more Black Carbon per kilogram of propellant** than tropospheric burns.

2. **Thermal $\text{NO}_x$ Emission Index (`calculate_nox_ei`):**
   $$\text{EI}_{\text{NO}_x,\text{thermal}}(z) = 33.0\,\exp(-0.26\,z) \quad [\text{g kg}^{-1}]$$
   * Added to fuel-bound $\text{PEI}_{\text{NO}_x}$ ($10.0\text{ g kg}^{-1}$ for hypergolic propellants).

3. **$\text{CO}$ and $\text{CO}_2$ Afterburning Partitioning (`calculate_co_ei`):**
   $$\text{EI}_{\text{CO}}(z) = \min\!\Big(\text{PEI}_{\text{CO}},\; 0.0025\,\exp(0.067\,z)\,(\text{PEI}_{\text{CO}_2} + \text{PEI}_{\text{CO}})\Big)$$
   $$\text{EI}_{\text{CO}_2}(z) = \text{PEI}_{\text{CO}_2} + \frac{44.01}{28.01}\big(\text{PEI}_{\text{CO}} - \text{EI}_{\text{CO}}(z)\big)$$

4. **Water Vapor + $\text{H}_2$ Oxidation:**
   $$\text{EI}_{\text{H}_2\text{O}} = \text{PEI}_{\text{H}_2\text{O}} + \frac{18.016}{2.016}\,\text{PEI}_{\text{H}_2}$$

5. **Reactive Chlorine Partitioning (`calculate_cl_ei`):**
   * Partitioned across altitude into $\text{HCl}$, atomic $\text{Cl}$, and $\text{Cl}_2$ using `chlorine_partitioning/chlorine_pei.csv` (Gomberg, Zittel & Leone profiles).

---

## 3. Suite of Five CAS 590 Launch Scenarios (`DEFAULT_SCENARIOS`)

| Scenario ID | Scenario Name | Scientific Hypothesis Tested |
| :--- | :--- | :--- |
| **`S0_Baseline_2022`** | 2022 Historical Baseline (Barker et al., 2024) | Establishes the observed 2022 emission profile across all 5 propellant types (`Kerosene`, `Solid`, `Hypergolic`, `Hydrogen`, `Methane`) and 3,622 re-entry events. |
| **`S1_Megaconstellation_3x_Kerosene`** | $3\times$ Kerosene Megaconstellation Expansion | Tests how tripling RP-1/Kerosene megaconstellation launches and re-entry ablation amplifies stratospheric/mesospheric BC and mesospheric $\text{Al}_2\text{O}_3$. |
| **`S2_HeavyLift_Methane_Transition`** | Next-Gen Heavy-Lift Methalox Transition | Evaluates transitioning heavy-lift cadence to liquid Methane ($\text{CH}_4/\text{LOX}$, $\text{PEI}_{\text{BC}} = 5\text{ g kg}^{-1}$ vs. $22\text{ g kg}^{-1}$ for Kerosene): quantifies BC reduction vs. increased stratospheric $\text{H}_2\text{O}$ vapor forcing. |
| **`S3_Solid_SRB_Surge`** | Solid Rocket Motor Surge ($3\times$ Solid) | Isolates the impact of Solid Rocket Booster expansion on stratospheric $\text{Al}_2\text{O}_3$ ($328\text{ g kg}^{-1}$) and ozone-depleting $\text{Cl}_y$ ($217\text{ g kg}^{-1}$) between $15$ and $55\text{ km}$. |
| **`S4_Maloney_10Gg_BC_Benchmark`** | Maloney et al. (2022) $10\text{ Gg yr}^{-1}$ BC Equivalent Fleet | Connects the Barker et al. (2024) bottom-up inventory directly to the **Maloney et al. (2022)** CESM2/WACCM6 $10\text{ Gg yr}^{-1}$ BC climate simulation. |

---

## 4. Literature References

1. **Barker, C. R., Marais, E. A., et al. (2024).** Global 3D rocket launch and re-entry air pollutant and $\text{CO}_2$ emissions at the onset of the megaconstellation era. *Earth's Future*, 12, e2024EF004684. Dataset: [https://rdr.ucl.ac.uk/articles/dataset/26325382](https://rdr.ucl.ac.uk/articles/dataset/26325382); GitHub: [https://github.com/cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development](https://github.com/cbarker211/Satellite-Megaconstellation-Emission-Inventory-Development) (Zenodo DOI: `10.5281/zenodo.13136211`).
2. **National Academies of Sciences, Engineering, and Medicine (2021).** *Commercial Space Vehicle Emissions Modeling.* Washington, DC: The National Academies Press. [https://doi.org/10.17226/26142](https://doi.org/10.17226/26142).
3. **Ross, M., & Sheaffer, P. (2014).** Radiative forcing caused by rocket engine emissions. *Earth's Future*, 2(4), 177–196. [https://doi.org/10.1002/2013EF000160](https://doi.org/10.1002/2013EF000160).
4. **Brown, T. F. M., Bannister, M. K., Revell, L. E., Sukhodolov, T., & Rozanov, E. (2024).** Worldwide rocket launch emissions 2019: An inventory for use in global models. *Earth System Science Data*, 16, 2971–2990. [https://doi.org/10.5281/zenodo.6499776](https://doi.org/10.5281/zenodo.6499776).
5. **Maloney, C. M., Portmann, R. W., Ross, M. N., & Rosenlof, K. H. (2022).** The climate and ozone impacts of black carbon emissions from global rocket launches. *Journal of Geophysical Research: Atmospheres*, 127(12), e2021JD036373. [https://doi.org/10.1029/2021JD036373](https://doi.org/10.1029/2021JD036373).
