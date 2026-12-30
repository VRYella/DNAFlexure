# DNAflexure

Sequence-based analysis of B-DNA mechanical and curvature-associated descriptors, with comparative analysis and sequence-logo visualisation.

## Run locally

```bash
python -m venv .venv
# Activate the environment, then:
pip install -r requirements.txt
streamlit run app.py
```

## Core modules

| File | Responsibility |
|---|---|
| `app.py` | Application interface and workflow orchestration |
| `dnaflex_analysis.py` | Sequence parsing, descriptor calculations, statistics and window analysis |
| `dnaflex_visuals.py` | Scientific plots and publication exports |
| `weblogo_analysis.py` | Sequence-logo parsing, information/frequency matrices and rendering |
| `ui_config.py` | Central configuration for typography, colours, layout and interface components |
| `descriptors.yaml` | Descriptor definitions, provenance and lookup configuration |
| `DNAflexure_Documentation.md` | Scientific methods, descriptor interpretation and user documentation |
| `references.bib` | Bibliographic references |

## Data layout

`datasets/` contains only compact examples and the lookup assets required by the application. Large source datasets, validation-prediction dumps and local analysis outputs are intentionally excluded. The two WebLogo examples are deterministic 50-record demonstration subsets; they are not the complete *Saccharomyces cerevisiae* collections.

The Loop-seq cyclizability lookup and model metadata required for the deployed descriptor are retained under `datasets/tables/`. Original source libraries and large validation exports should be stored outside the application repository and retrieved from their original publication or institutional storage when model retraining is required.

## Analysis capabilities

- Sequence-level Bending, Twisting and Stretching descriptor profiles.
- Multi-sequence descriptor heatmaps, hierarchical clustering and PCA.
- One sequence logo from one aligned dataset, or two independent logos from two aligned datasets.
- Two-group comparisons and sliding-window profiles.
- CSV and publication-figure exports.

For sequence logos, input records must be aligned and equal in length. The two-dataset view calculates each logo independently using the same selected region and representation; it is a descriptive comparison, not a statistical test.

For comparative descriptor analysis, native descriptor values are retained separately from dataset-standardised values. Z scores are relative to the submitted sequence set and are not physical units or a composite flexibility score. PCA and hierarchical clustering use complete cases without silent imputation.

## Tests

```bash
python -m unittest discover -s tests -v
```

Deploy the repository root with `app.py`, the four core Python modules, `descriptors.yaml`, `requirements.txt`, and `datasets/` in their current relative locations.
