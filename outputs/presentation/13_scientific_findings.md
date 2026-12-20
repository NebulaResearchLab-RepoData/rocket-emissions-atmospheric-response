# CAS 590 — Scientific findings

## What was measured and what was modeled
NASA MOD v2 Release 3 supplies the observed ozone columns through December 2025. The NOAA Antarctic EESC record used here ends in 2024 and estimates ozone-depleting halogen loading; it is not an ozone measurement or a rocket chlorine inventory. EPA ODP values apply to specific controlled substances and were not applied to exhaust.

## Observation and uncertainty
The 2002–2024 October total-column slope for 60°–80°S was -13.4 DU/decade (3-year residual-block resampling: [-29.8, +2.8] DU/decade). This conditional interval includes zero. The 60°–75°S estimate was -13.0 DU/decade. Extending the 60°–80°S fit back to 1992 yields +1.0 DU/decade, illustrating sensitivity to the start year. In 2002–2024 Antarctic EESC declined by 268.5 ppt/decade. The study compares fixed-band, same-month summaries; it does not estimate an ozone-hole area trend, a recovery date, or causal attribution. See Notebook 12 for alternative windows and block lengths.

## Independent inventory and fleet experiments
The IGEL 2024 reference contains 223 modeled launches and 25 vehicle labels, including 4 integrated Starship/Super Heavy tests. The modeled Starship tests report water vapor and nitric oxide but do not report black carbon or chlorine. Unreported does not mean absent. In the 15–80 km window, water averaged 875 t per Starship test vs 75 t per Falcon 9 launch. Dividing by modeled propellant for each reporting group narrows the contrast to 207 vs 145 g/kg. This is a sample and vehicle-size comparison, not a pure fuel effect. No plume correction was applied a second time to IGEL's final emissions. The final-emission mass need not equal consumed propellant because plume chemistry includes reactions with ambient air.

The 8 cases (including 2024 reference) compare reported ascent emissions under fixed-height accounting, not tropopause-relative injection. Baseline reported BC is 0.343 Gg in the Notebook 10 comparison window (coverage 78.9%). Elemental chlorine coverage is 5.8% of baseline launch equivalents. Starting at the same 15 km cutoff, baseline BC is 0.343 Gg with an 80 km ceiling and 0.675 Gg if the reported masses above it are retained. The change describes accounting, not where the plume moves or how ozone responds.

- Black carbon: largest reported ratio 2.00× in `double_cadence`, with 78.9% of launch equivalents reporting the species.
- Elemental chlorine: largest reported ratio 2.00× in `double_cadence`, with 5.8% of launch equivalents reporting the species.
- Water vapor: largest reported ratio 2.00× in `double_cadence`, with 100.0% of launch equivalents reporting the species.

These maxima are experiment contrasts, not technology rankings, and may reflect reporting coverage, fleet composition, or activity. The machine-readable results include each case and species, units, coverage and illustrative parameter sensitivity. The bootstrap uncertainty and inventory stress tests answer different questions. Numerical replays agreed with the scenario tables (40 scenario/species entries; maximum finite mass difference 1.49e-08 kg). The IGEL grid checks compare masses against the published verification reports; they do not integrate the original volumetric NetCDF rates.

At matched launch count, shifting 10% of the kerosene-dominant, non-solid equivalents toward the Starship test profiles yields 1.80× the baseline water subtotal. The illustrative input ranges place that ratio between 1.58× and 2.06× at the central 95% of draws. When the same composition is instead matched by propellant, the ratio is 1.13×. Doubling solid-associated profiles yields 2.00× the reported chlorine, not necessarily twice the true fleet chlorine. The time and latitude redistributions change the coarse source fields but preserve year-integrated masses by design.

## Ozone implications and limits
Maloney et al. (2022), Revell et al. (2025), and Li et al. (2026) describe distinct perturbations with different chemistry, altitude, backgrounds, geographical domains and controls. For example, Maloney's 10 Gg/year BC-only experiment gave a -3.50 DU annual global mean column difference; it is a benchmark, not an estimate for this fleet. The modern cases do not reproduce the benchmark forcing definitions or designs. No new ozone loss or forecast for 2026 or later is calculated here.

Notebook 11 also revises the legacy diagnostics without changing the prior files. S4 is a high-growth fleet whose fixed-height BC subtotal is compared with Maloney by mass only. The archived WACCM6 layer-weighted mixing-ratio differences are separate from total-column DU, and a forced anomaly is a different contrast from a departure from proportional scaling. The prior stippling cannot establish significant departures from proportionality.

## Governance context
The Montreal Protocol provides the policy context for studying recovery. The emissions comparisons do not establish an ozone-based policy threshold or recommend a regulatory or technology outcome.
