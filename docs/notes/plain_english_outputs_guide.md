# Plain-English Guide: What the Outputs Are Saying

**Organizations:** Arizona State University, UC Berkeley, Monash University  
**Contributors:** Derick F. Tangap, MS, Jinyang (Jay) Li, PhD, and Gerry Nagtzaam, JD  
**Audience:** Anyone who needs to understand the figures and tables without wading through model jargon  
**Important:** These results describe **past launches (2020–2022)** and **“what if” emission cases**. They are **not** a weather or climate forecast for 2026.

---

## In one paragraph

Rockets put exhaust into the upper air. From 2020 to 2022, more launches—especially kerosene-fueled megaconstellation flights—meant more black carbon (soot). Solid rockets meant more aluminum oxide and chlorine-related chemicals. We built five “what if” launch futures from that baseline, then looked at published climate-model runs that inject rocket soot into the stratosphere. Those runs show the upper atmosphere warms and ozone changes as soot goes up—but **doubling soot does not exactly double the temperature or ozone change** once injections get very large. The pictures and spreadsheets in `outputs/` are the evidence for that story.

---

## Where to look

| You want… | Open… |
| :--- | :--- |
| Maps of where launches and re-entries happened | `outputs/figures/01_launch_reentry_inventory_map.png` |
| Year-by-year fuel mix and pollution totals | `outputs/figures/02_…` and `outputs/tables/annual_emissions_by_fuel_2020_2022.csv` |
| How the five “what if” futures differ by altitude | `outputs/figures/05_…` and `outputs/tables/launch_scenarios_emissions_summary.csv` |
| How the atmosphere responds in the published model | `outputs/figures/06_…` and `outputs/tables/06_*.csv` |
| Short scorecard of “does response scale linearly?” | `outputs/tables/06_response_validation_summary.csv` |

---

## Part A — What the Stage I figures communicate

### Map of launches and re-entries (`01_…`)

**What you see:** Dots on the Earth for rocket takeoffs, and a spray of dots for things burning up on the way down.

**What it means:** Pollution from *ascent* starts at a few spaceports (mostly in the Northern Hemisphere). Pollution from *re-entry* is spread around the globe. Same industry, two different geographic footprints.

### Bars by fuel type (`02_emissions_by_propellant_…`)

**What you see:** Stacked bars for 2020, 2021, and 2022 — launches, black carbon, and aluminum oxide.

**What it means in plain terms:**
- Launches went up each year.
- **Kerosene** is the main reason black carbon went up.
- **Solid rockets** are almost the only reason aluminum oxide went up.
- Hydrogen and methane barely show up in these years (methane only appears in 2022, and in small amounts).

### Vertical profiles (`05_…`)

**What you see:** Curves of how much soot and water vapor are put into each height layer for different futures (S0–S3).

**What it means:**
- High up (around **55 km**), a lot of the soot and water vapor from ascent is deposited.
- Below about **15 km**, afterburning in the plume destroys much of the soot before it can stick around—so low-altitude burns are “cleaner” in soot terms than high-altitude burns of the same fuel.
- **S1 (3× kerosene megaconstellation)** is the high-soot case.
- **S2 (more methane heavy-lift)** keeps soot closer to today’s baseline but still puts a lot of water vapor up high.
- **S3 (3× solids)** is the high aluminum oxide / chlorine case.

### Scenario summary table (`launch_scenarios_emissions_summary.csv`)

**What it means:** Each row is one “what if” world, with yearly totals of soot, water, aluminum oxide, chlorine family, and NOx after we account for altitude and afterburning. Compare columns across rows to see which chemical lever each scenario pulls. **S4** is a special scaled-up case meant to line up with a published climate-model soot experiment—not a prediction of next year’s launch calendar.

---

## Part B — What the Stage II figures communicate

These plots come from **someone else’s climate model runs** (Maloney et al., 2022) that we re-analyzed. We did not re-run the full climate model on your laptop. The model years inside those files are for settling the atmosphere under fixed year-2000 conditions—not “the real world in 2034–2049” or “2026.”

### Quiet atmosphere baseline (`03_…`)

**What you see:** Normal patterns of temperature, wind, and ozone with no extra rocket-soot experiment.

**What it means:** This is the “before” picture. All later red/blue difference maps are “after minus before.”

### Temperature change maps (`06_maloney_delta_T_…`)

**What you see:** Three panels for 10, 30, and 100 billion grams of rocket soot per year. Red = warmer than control; blue = cooler.

**What it means:** More rocket soot → stronger warming in the lower and middle stratosphere (the layer above the weather we feel). At the highest soot case, warming is especially clear in the Northern Hemisphere, with some cooling higher up. Bigger soot load → bigger temperature story—but not always in a straight-line way (see linearity plots).

### Ozone change maps (`06_maloney_delta_O3_…`)

**What you see:** Same three soot levels; blue often means less ozone, red means more, in different layers.

**What it means:** Mid-stratosphere ozone often goes down as soot goes up, while some tropical lower-stratosphere regions show increases. Net, the domain-average ozone change is negative. Ozone chemistry and transport rearrange; it is not a simple “everywhere less ozone” cartoon.

### Soot aerosol maps (`06_maloney_delta_bc_a4_…`)

**What you see:** Where extra black-carbon particles show up in the model when you inject more.

**What it means:** The soot burden rises with the injection rate and stays comparatively close to a straight-line increase—closer than temperature or ozone do at the highest case.

### “Is bigger soot just bigger response?” (`06_response_scaling_linearity.png` and the `06_*_scaling_evaluation.csv` tables)

**What you see:** Actual response (solid line) vs a straight-line guess from the smallest (10) case (dashed line).

**What it means in everyday language:**
- From **10 → 30**, temperature, ozone, and soot mostly scale almost like a ruler (near-linear).
- From **10 → 100**, temperature and ozone **increase less than a ruler would predict** (sub-linear). The atmosphere “pushes back” a bit—you get a big effect, but not ten times the small-case effect.
- That is why the project **tests** linearity instead of assuming it.

Rough numbers from your run:

| Rocket soot case | Average stratosphere warming | Compared to a straight-line guess |
| :--- | ---: | :--- |
| 10 Gg/yr | about **0.4 K** | reference |
| 30 Gg/yr | about **1.1 K** | ~93% of linear guess |
| 100 Gg/yr | about **3.2 K** | ~84% of linear guess |

Peak local warming can be much larger than the average (over **8 K** in the 100 Gg/yr case in the hottest spots of the map).

### Bridge table (`06_stage1_maloney_bc_bridge.csv`)

**What it means:** Our biggest Stage I soot future (S4) lands at about **60%** of the 10 Gg/yr soot mass used in the published climate runs (for the stratosphere piece we track). So Stage I and Stage II talk to each other, but S4 is a bit short of a perfect 1:1 match to that published injection number under our afterburning rules.

---

## Part C — How to read the data without overclaiming

1. **Tons and Gg** are masses of pollution per year. Bigger number → more mass emitted or injected—not automatically “more dangerous” until you look at the response maps.
2. **Δ (delta)** means “experiment minus control.” Red/blue maps are differences, not absolute weather.
3. **Scenarios S0–S4** are designed experiments (“turn this fuel knob”), not NASA launch manifests for a future year.
4. **No 2026 forecast** appears in these folders. If someone asks “what happens in 2026?”, the honest answer from this project is: we show **sensitivity** and **historical** structure, not a dated prediction.
5. **`outputs/simulations/`** is empty on purpose—large raw model dumps were never written there; analysis products live in `figures/` and `tables/`.

---

## Part D — Short takeaways you can say out loud

1. “From 2020 to 2022, more kerosene launches meant more black carbon; solid rockets meant more aluminum oxide.”
2. “Where you burn the fuel matters: high-altitude burns leave more soot per kilogram than low-altitude burns.”
3. “Our five scenarios separately stress soot, water vapor, and solid-rocket chemicals.”
4. “Published climate runs show stratospheric warming and ozone changes that grow with soot, but not perfectly in proportion at the highest loads.”
5. “These outputs explain mechanisms and sensitivities—they do not forecast the year 2026.”
