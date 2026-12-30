# DNAflexure documentation

## 1. Purpose and scope

DNAflexure analyses sequence-encoded B-DNA structural and mechanical descriptors. It supports single-sequence profiling, multi-sequence comparison, two-group analysis, sliding-window analysis and nucleotide sequence logos. Descriptor values retain their original definitions, units and provenance as specified in `descriptors.yaml`.

DNAflexure is a sequence-based computational analysis platform. Its outputs should be interpreted according to the evidence and physical meaning of each descriptor; they are not interchangeable measurements of a single universal mechanical property.

## 2. Installation and launch

```bash
python -m venv .venv
# Activate the environment, then:
pip install -r requirements.txt
streamlit run app.py
```

Run commands from the repository root. Keep `app.py`, the Python modules, `descriptors.yaml` and `datasets/` in their supplied relative locations.

## 3. Project structure

| Path | Purpose |
|---|---|
| `app.py` | User interface and workflow orchestration |
| `dnaflex_analysis.py` | Sequence parsing, descriptor profiles, statistics and sliding-window calculations |
| `dnaflex_visuals.py` | Scientific plotting and publication export functions |
| `weblogo_analysis.py` | Sequence-logo parsing, matrices and rendering |
| `ui_config.py` | Central visual configuration: fonts, sizes, colours, spacing, radii and motion |
| `descriptors.yaml` | Descriptor registry, definitions, units, provenance and lookup configuration |
| `datasets/` | Compact example sequences and runtime lookup assets |
| `tests/` | Automated software and scientific-output checks |
| `references.bib` | Bibliographic records |

The repository intentionally excludes large source libraries, bulky intermediate prediction tables and generated analysis outputs. The two WebLogo example files are compact 50-record demonstration subsets, not the complete original *Saccharomyces cerevisiae* datasets.

## 4. Analysis workflows

### 4.1 Sequence-level descriptor analysis

Upload FASTA or plain-text sequence data and select the descriptors to calculate. DNAflexure reports descriptor profiles and sequence-level summaries. Records shorter than the k-mer length required by a descriptor cannot contribute to that descriptor's profile and are reported as excluded where applicable.

### 4.2 Multi-sequence comparative analysis

The comparative workflow provides:

- Native sequence-by-descriptor values.
- Descriptor-wise heatmaps and a coordinated Bending, Twisting and Stretching overview.
- Hierarchical clustering using Euclidean distance and average linkage.
- Principal component analysis (PCA) with explained-variance information, scores and loadings.
- Exportable matrices, tables and publication figures.

For heatmap display and multivariate comparison, descriptor values are standardised within the submitted sequence set. Native values are retained separately and are not overwritten. Standardised values are relative to the input collection; they are not physical units and must not be interpreted as a composite flexibility score. PCA and clustering use complete cases and do not silently impute missing values. Zero-variance descriptors are omitted from analyses where they cannot contribute. Sequence records are observational units; they are not automatically independent biological replicates.

### 4.3 Two-group analysis

Two groups can be compared using sequence-level summaries and positional profiles where sequence lengths and alignment support the requested comparison. The interpretation of statistical tests depends on the sampling design and biological independence of the records. Overlapping k-mers within a sequence are not independent biological replicates.

### 4.4 Sliding-window profiles

Sliding-window analysis summarises local descriptor behaviour along sequences. Window size and step determine the spatial resolution and degree of overlap. Across-sequence variation is descriptive and should not be interpreted as a confidence interval unless a suitable inferential design has been applied.

### 4.5 Sequence logos

The Sequence Logo Analysis workflow accepts one aligned multi-sequence dataset or two aligned datasets. One dataset produces one logo; two datasets produce two independently calculated logos using the same selected region and representation. Available representations include information content and nucleotide frequency, with PNG and SVG export.

Input sequences must be aligned and equal in length. The default example region is 1-based positions 2951–3011, matching the supplied demonstration data and original notebook region. Change the interval when analysing other sequence sets. Ambiguous bases are handled by the logo calculation and are not treated as A, C, G or T observations.

Two independently calculated logos support descriptive position-wise comparison. They do not, by themselves, constitute a statistical test of differential nucleotide enrichment. A differential frequency logo, if used in a separate analysis, must be labelled explicitly as a signed difference and not presented as a standard sample logo.

## 5. Descriptor registry and lookup data

`descriptors.yaml` is the authoritative registry for descriptor metadata and lookup configuration. It records descriptor names, mode assignments, k-mer requirements, units and provenance. CSV-backed lookups are resolved relative to the repository root and loaded when required.

The Loop-seq-derived hexamer cyclizability lookup and its model metadata are retained under `datasets/tables/` because they are required by the deployed Bending descriptor. The fitted C0 contribution is an empirical, sequence-dependent cyclizability proxy. It is not a direct bending modulus, persistence length or universal physical bendability constant. Individual hexamer coefficients are conditional model contributions, not independent mechanical measurements. The model's validated sequence-design constraints must be respected; in particular, predictions should not be extrapolated to arbitrary sequence lengths or construct architectures.

Optional external lookup files referenced in the descriptor registry may be unavailable in a compact distribution. The application should identify unavailable descriptors rather than silently substituting values.

## 6. Interface customisation

`ui_config.py` is the single source for the visual theme. Edit this file to change page backgrounds, accent colours, font families, typography sizes, spacing, component radii and transition settings. Avoid duplicating style values in individual page code. Keep scientific plot encodings distinct from page-interface colours so that visual theming does not change the interpretation of Bending, Twisting or Stretching data.

## 7. Exports and reproducibility

Exports include underlying data tables and figures where supported by the selected workflow. Preserve the input sequence collection, descriptor registry version, selected region/window settings and analysis parameters alongside exported results when preparing a reproducible analysis. Dataset-relative z scores depend on the composition of the submitted collection and should not be compared across unrelated runs without a common reference framework.

## 8. Testing

Run the test suite from the repository root:

```bash
python -m unittest discover -s tests -v
```

The tests cover sequence parsing, descriptor profile calculations, comparative visualisations, multivariate analysis safeguards, sequence-logo matrices and export contents. A passing software test suite does not replace biological validation or review of the assumptions underlying a particular descriptor.

## 9. Repository and data-management policy

Keep the Git repository limited to source code, the authoritative descriptor registry, required compact lookup assets, small reproducible examples, tests and canonical documentation. Do not commit full genome files, large source libraries, intermediate prediction dumps, local caches, generated figures or duplicate documentation. Store large research datasets separately and record their source, version, checksum and retrieval instructions in a concise manifest when they are needed for reproducibility.
