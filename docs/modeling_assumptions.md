# Modeling Assumptions & Scientific Guardrails (`docs/modeling_assumptions.md`)

## 1. Propellant & Vehicle Heterogeneity (No Launch-Count Equivalence)
* Rocket launches **cannot** be treated as uniform point sources.
* In Barker et al. (2024) (`primary_emission_indices.csv`), primary Black Carbon (BC) emission indices vary dramatically by propellant type:
  * **Kerosene (RP-1/LOX):** $22.0\text{ g BC per kg propellant}$
  * **Hypergolic:** $16.0\text{ g BC per kg propellant}$
  * **Solid:** $16.0\text{ g BC per kg propellant}$ (plus $328.0\text{ g Al}_2\text{O}_3\text{ kg}^{-1}$ and $217.0\text{ g Cl}_y\text{ kg}^{-1}$)
  * **Methane ($\text{CH}_4$/LOX):** $5.0\text{ g BC per kg propellant}$
  * **Hydrogen ($\text{LH}_2$/LOX):** $0.0\text{ g BC per kg propellant}$ (produces $1058.0\text{ g H}_2\text{O kg}^{-1}$)
* Furthermore, effective emission indices vary with altitude due to afterburning in the plume and stage cutoff altitudes (BECO, MECO, SEI, SECO).

## 2. Coordinate, Grid, and Unit Harmonization
* **Barker et al. (2024) 3D Inventory:** Uses GEOS-Chem 47-layer or 72-layer hybrid grids (top at $\sim 80.58\text{ km}$) with hourly fluxes in $\text{kg m}^{-2}\text{ s}^{-1}$. Converting flux to mass requires multiplying by grid-cell surface area $A(\phi)$ and timestep $\Delta t = 3600\text{ s}$.
* **Brown et al. (2024) 2019 Inventory:** Uses geometric altitude levels ($1\text{–}80\text{ km}$, $1\text{ km}$ spacing) on a $1^\circ \times 1^\circ$ latitude-longitude grid, and reports per-vehicle stratospheric totals in metric tons ($10^3\text{ kg}$) in `Table S2`.
* **Maloney et al. (2022) CESM2/WACCM6 Outputs:** Uses 70 hybrid sigma-pressure levels (`lev` in `hPa`, $p_k = a_k P_0 + b_k PS$) and `cftime.DatetimeNoLeap` (`365_day`) calendars. Approximate log-pressure altitude is computed only for diagnostic visualization via $z \approx -H \ln(p / 1013.25\text{ hPa})$ with scale height $H = 7.0\text{ km}$, while quantitative comparisons are performed strictly on native model pressure levels `lev` and latitude `lat`.

## 3. Spin-up, Calendars, and Control-vs-Scenario Differencing
* In Maloney et al. (2022), simulation years `2000–2049` are **model integration years** under perpetual year-2000 boundary conditions, **not** historical calendar years.
* Stratospheric aerosol burden and dynamical adjustments require multi-year spin-up. Scenario anomalies:
  $$\Delta T(z, \phi) = \overline{T_{\text{scenario}}(z, \phi)}_{t \in [t_1, t_2]} - \overline{T_{\text{control}}(z, \phi)}_{t \in [t_1, t_2]}$$
  must be computed between **matched experiment families** (e.g., transient interactive-ocean `BWma2000` scenario vs. `BWma2000` control, or fixed-SST `FWma2000climo` scenario vs. `FWma2000climo` control) over the **identical post-spin-up averaging window** (`2033–2049`, the final 16 years / 192 months of the 50-year run).
* Mixing `BWma2000` and `FWma2000climo` runs, or differencing mismatched time windows, is scientifically invalid and blocked by `cas590_atmosphere.comparisons` guardrails.

## 4. Testing Linearity vs. Non-Linearity
* Rather than assuming $\Delta T(z, \phi)$ scales linearly with BC injection mass ($M_{\text{BC}} \in \{10, 30, 100\}\text{ Gg yr}^{-1}$), we explicitly test the linear scaling benchmark:
  $$\Delta T_{\text{linear}}(M_{\text{BC}}) = \frac{M_{\text{BC}}}{10\text{ Gg yr}^{-1}} \, \Delta T_{10\text{Gg}}(z, \phi)$$
  against the actual WACCM6 $30\text{ Gg yr}^{-1}$ and $100\text{ Gg yr}^{-1}$ simulations, quantifying sub-linear or super-linear residuals across altitude and latitude.

## 5. Aerosol Microphysics & Policy Guardrails
* Terrestrial chamber soot aging timescales (e.g., Wang et al., 2018) are **not** transferred to stratospheric rocket BC, where low water vapor, intense UV photolysis, and lack of tropospheric organic coatings govern aging and gravitational sedimentation.
* Physical metrics ($\Delta T$ in $\text{K}$, $\Delta O_3$ in $\text{ppm}$, radiative forcing in $\text{W m}^{-2}$) describe Earth-system response under specified scenarios; they do not by themselves define legal or regulatory acceptability thresholds.
