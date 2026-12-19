# DNAflexure

A compact sequence-based platform for profiling B-DNA mechanical and curvature-associated descriptors.

## Run the web application

```bash
pip install -r requirements.txt
streamlit run app.py
```

Upload FASTA/text files up to 5 MB per file. The interface provides an explicit **Run Analysis** button; Ctrl+Enter is not required.

## Run the standalone analysis

For larger genomes, extensive sequence batches, or local high-memory analyses, use the standalone notebook:

```bash
pip install -r requirements.txt
jupyter lab DNAflexure_Standalone_Analysis.ipynb
```

The notebook runs locally and does not require Streamlit.

## Compact package layout

- `app.py` — Streamlit interface and workflow orchestration.
- `dnaflex_analysis.py` — parsing, k-mer lookup, statistics and efficient window calculations.
- `dnaflex_visuals.py` — sequence logos and scientific/publication plotting.
- `ui_config.py` — annotated, editable UI and plotting parameters.
- `DNAflexure_Standalone_Analysis.ipynb` — standalone local analysis.
- `descriptors.yaml` — descriptor registry and lookup tables.
- `datasets/` — all example and literature sequence datasets in one directory.
- `DNAflexure_Documentation.md` — consolidated user and scientific documentation.

The five code artefacts are the four Python files and the standalone notebook.


## Descriptor registry v1.1.0 and optional external tables

The analysis engine accepts inline `values` dictionaries and CSV-backed `lookup_file` entries. CSV files are loaded lazily from the project root. A CSV must contain one k-mer column (`kmer`, `k-mer`, `sequence`, `word`, `mer`, or `oligo`; otherwise the first column is used) and one numeric value column (`value`, `score`, `mean`, `mgw`, `rise`, `cleavage`, or `relative_rate`; otherwise the first numeric non-k-mer column is used).

The supplied archive did not contain the three external tables referenced by the v1.1.0 YAML (`mgw_4mer.csv`, `helical_rise_4mer.csv`, `dnase1_6mer.csv`). The software supports them, but those three descriptors remain unavailable until their CSV files are added at the paths specified in `descriptors.yaml`. The Streamlit selector hides missing optional tables rather than crashing the application.

## Provenance corrections made during this upgrade

- The TRX scale DOI is `10.1093/nar/gkp962` (not `gkp1047`).
- Gorin, Zhurkin and Olson (1995), *B-DNA twisting correlates with base-pair morphology*, is in *Journal of Molecular Biology* 247(1):34–48, DOI `10.1006/jmbi.1994.0120`; it is not the cited PNAS 92(10):3724–3728 item.
- Beno et al. (2011), DOI `10.1093/nar/gkq1044`, concerns sequence-dependent p53 cooperative binding and cyclization-derived torsional flexibility. It does not establish the complete 16-entry twist-dispersion SD table.
- The CAP position-6 primary-kink dataset is supported by Napoli et al. (2006), *J Mol Biol* 357(1):173–183, DOI `10.1016/j.jmb.2005.12.051`. The DOI previously listed in the manifest (`10.1016/j.jmb.2005.11.059`) resolves to an unrelated MHC-peptide modelling paper.
- The local axial-stiffness lookup remains provisional because the supplied files do not document the derivation of its 16 numerical entries from the cited sources.

## Streamlit Cloud deployment (important)

Deploy the **contents of this folder** as the repository root, with `app.py`,
`dnaflex_analysis.py`, `dnaflex_visuals.py`, `ui_config.py`, `descriptors.yaml`,
`flexibility_modes.webp`, and the `datasets/` directory at the same level.
Set the Streamlit entry point to `app.py`. Do not deploy only `app.py`: the full
`datasets/` directory is needed for the complete example collection and literature
constructs. The application now includes embedded synthetic fallbacks for the
seven Home → Example data choices if the datasets directory is accidentally omitted.
The three-mode schematic is bundled as `flexibility_modes.webp` and `.png` and is
shown on the Home tab. Run `python -m pytest -q tests/test_deployment_smoke.py`
before deployment to check the packaged assets and descriptor-mode registry.

### Streamlit Cloud deployment note

Deploy the contents of the `DNAflexure_JCIM_upgrade` directory as the repository root (the directory containing `app.py`, `dnaflex_analysis.py`, `dnaflex_visuals.py`, `ui_config.py`, `descriptors.yaml`, and `requirements.txt`). Keep the `datasets/` directory and `flexibility_modes.webp` alongside `app.py`. The app now includes embedded synthetic fallback examples if the datasets directory is omitted, but retaining the bundled datasets is recommended. The Home page uses `flexibility_modes.webp` (with a PNG fallback) to illustrate bending, twisting, and axial stretching.
