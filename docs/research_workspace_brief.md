# CAS 590 Research Workspace Brief (`docs/research_workspace_brief.md`)

## 1. Research Problem & Scope
This workspace supports the CAS 590 independent-study research project: **Scaling Rocket Launch Activity and Upper-Atmospheric Response**.

The project examines how increasing rocket-launch cadence, propellant emission profiles, injection altitudes, and atmospheric recovery processes interact to modify:
1. **Upper-atmospheric black-carbon (BC) burden** (primary aerosol forcing metric),
2. **Stratospheric temperature perturbation ($\Delta T$)** via shortwave radiative heating and dynamical adjustments,
3. **Stratospheric ozone ($O_3$) response** (secondary metric, evaluated where compatible chemical-radiative-dynamical model evidence is available).

## 2. Core Complex-Systems Questions
* **Proportionality vs. Non-Linearity:** Does scaling global rocket BC injection from $10\text{ Gg yr}^{-1}$ to $30\text{ Gg yr}^{-1}$ and $100\text{ Gg yr}^{-1}$ yield a strictly linear temperature and ozone response, or do radiative self-lofting, circulation changes, and heterogeneous surface area density (SAD) chemistry introduce non-linear departures?
* **Propellant & Vehicle Heterogeneity:** Why launch count alone is an invalid proxy for atmospheric forcing—comparing kerosene (RP-1), hypergolic, solid, liquid hydrogen, and liquid methane stages across altitude regimes.
* **Boundary Between Physical Inference and Governance:** Distinguishing mechanistic atmospheric perturbations ($\Delta T$, $\Delta \text{BC}$, $\Delta O_3$) from normative or regulatory policy thresholds.

## 3. Cloud Storage & Reproducibility Architecture
* **Google Drive Cloud Mount (`../Datasets/` and `outputs/simulations/`):** Hosts all raw and processed scientific datasets without storing bulky data on local disk.
* **GitHub (`nebularesearchlab/CAS590-Atmospheric-Research`):** Tracks source code (`src/cas590_atmosphere`), reproducible Jupyter notebooks (`notebooks/`), documentation (`docs/`), tests (`tests/`), and reviewed summary figures/tables (`outputs/figures/`, `outputs/tables/`).
