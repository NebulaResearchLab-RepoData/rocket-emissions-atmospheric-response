# Scaling Rocket Launch Activity and Middle-Atmospheric Response

**Derick F. Tangap** · School of Complex Adaptive Systems, Arizona State University  
CAS 590 Independent Study, Fall 2026 · Faculty advisor: Professor Manfred Laubichler  
[ORCID](https://orcid.org/0009-0005-5814-5768) · [dtangap@asu.edu](mailto:dtangap@asu.edu)

## Research overview

This investigation examines how launch frequency, propulsion technology, fleet composition and emission altitude influence atmospheric emissions, and how atmospheric responses to black carbon (BC) injection depart from proportional scaling. It combines historical launch inventories, controlled fleet experiments, reanalysis of published WACCM6 simulations, and Antarctic total-column ozone observations. The 2024 scenario comparisons account for reported ascent emissions between 15 and 80 km; that fixed altitude window is not a tropopause-relative definition.

### Principal findings

- At equal launch count, the mixed-fleet experiment increased reported water vapor by 80% and reduced reported BC by 9%. At equal total propellant mass, the respective changes were +13% and −43%. BC reporting coverage declined from 78.9% to 72.5%; the direction of fleetwide BC change remains uncertain.
- Published WACCM6 simulations yielded pressure- and area-weighted mean warming of 0.58, 1.54 and 4.23 K over 0.1–100 hPa for 10, 30 and 100 Gg/year BC injections. At the largest injection, warming reached 73.5% of proportional scaling.
- Antarctic October total-column ozone trends (60–80°S) were −13.4 DU/decade for 2002–2024 and +1.0 DU/decade for 1992–2024. Both 95% block-resampling intervals included zero.
- Independent numerical arithmetic replay reconciled 40 scenario/species subtotals. Model-specific responses are not quantitative predictions for the 2024 fleet, and observed ozone variability is not attributed to rocket activity.

## Research Materials and Reproducibility

| Material | Access |
| --- | --- |
| Research abstract | [PDF](publications/CAS590_Abstract_IEEE.pdf) · [LaTeX source](publications/CAS590_Abstract_IEEE.tex) |
| Research findings | [Scientific synthesis](outputs/presentation/13_scientific_findings.md) · [Plain-language findings](outputs/presentation/13_plain_english_findings.md) |
| Scientific poster archive | [Six-page poster, December 17 (PDF)](publications/CAS590_Scientific_Poster_2026-12-17.pdf) · [Original Notebook 13 poster](outputs/presentation/13_agu_scientific_poster.pdf) |
| Full investigation report | [Experiment Analysis, December 14 (DOCX)](publications/CAS590_Experiment_Analysis_2026-12-14.docx) |
| Complete figure archive | [All 17 original project figures](outputs/figures/) · [Figure index](docs/figure-index.md) |
| Numerical outputs | [Tables](outputs/tables/) · [Supporting presentation tables](outputs/presentation/) |
| Computational notebooks | [Notebooks 01–13](notebooks/) |
| Source code and tests | [Python modules](src/cas590_atmosphere/) · [Verification tests](tests/) |
| Data inventories and provenance | [Data access guide](data/README.md) · [Dataset catalog](docs/dataset_catalog.md) · [Manifest](outputs/tables/07_dataset_manifest.csv) |
| Methodology | [Modeling assumptions](docs/modeling_assumptions.md) · [Final analysis workflow](docs/notes/final_analysis.md) · [Research log](docs/research_log.md) · [External source credit](docs/external_credit_log.md) |
| References and citation | [References](docs/references.md) · [Citation metadata](CITATION.cff) |

The poster and full report are dated archival versions; the six-page poster predates subsequent Canva terminology and layout refinements. The Notebook 13 poster is the original computational output. The original notebooks, tables and figures preserve the historical computational record, including legacy diagnostics; corrected diagnostics are identified in Notebook 11. The current abstract uses the terminology and citation revisions.

## Reproduce the analysis

Requires Python 3.11 or later and the upstream data described in the data access guide. From the repository root:

```bash
conda env create -f environment.yml
conda activate cas590-atmosphere
pip install -e ".[dev]"
python -m ipykernel install --user --name cas590-atmosphere --display-name "CAS 590 Atmosphere"
pytest
```

Set `CAS590_DATASETS_DIR` to the historical inventory directory (default: repository `data/`); set `CAS590_COMPLETION_DATASETS_DIR` to your final-input source directory (default: sibling `Datasets/`). Obtain data from the original providers, preserving the filenames expected by the loaders. Run Notebook 07 to generate the prepared inputs, then 08–13, or run `python scripts/run_completion.py --start 7`. Notebook 11 accesses the published WACCM6 archive; it does not rerun the climate model. The saved tables and figures can be inspected without external data. The archived research log records that 33 tests passed on December 12, 2026; this public transfer does not constitute a fresh end-to-end execution. Full reruns require source inventories and compatible network/data access. See [data access and provenance](data/README.md).

## Citation

Tangap, D. F. (2026). *Scaling Rocket Launch Activity and Middle-Atmospheric Response*. CAS 590 Independent Study, Arizona State University. Research materials and reproducibility repository. https://github.com/NebulaResearchLab-RepoData/rocket-emissions-atmospheric-response

## Acknowledgements and licensing

Academic guidance from Professor Manfred Laubichler is gratefully acknowledged. The investigation draws upon the atmospheric science community, including NOAA's Chemical Sciences Laboratory, NASA, NOAA and EPA data resources, and published rocket-emission and chemistry–climate research. The Montreal Protocol and its Multilateral Fund provide important historical context. This is an independent student research record; it does not imply institutional endorsement or collaboration by cited researchers.

The existing MIT license covers original software; external datasets, publications and model archives retain their respective source terms. Bulk upstream files are not mirrored. Archived computational outputs are provided with provenance and their documented scope.
