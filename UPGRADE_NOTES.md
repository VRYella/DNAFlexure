# DNAflexure JCIM upgrade notes

## Implemented
- Adopted the uploaded `descriptors.yaml` v1.1.0 registry and added `deformation_mode` to all 14 descriptors.
- Normalized the v1.1.0 metadata fields for analysis and UI use.
- Added lazy inline/external CSV lookup support, including 4-mer MGW, 4-mer helical rise and 6-mer DNase I tables.
- Replaced the per-k-mer Python loop with vectorized base-4 encoding for chromosome-scale profiling; ambiguous/missing k-mers remain NaN.
- Added three-mode descriptor selection and a provenance/interpretation panel in Streamlit.
- Added the 3-panel Matplotlib `plot_multimode_profile` generator and dual-y-axis `plot_stretching_dual_regime` generator.
- Added notebook runtime/peak-memory benchmarking with `tracemalloc` for short, 1,000 x 1-kb, 1-Mb and 10-Mb FASTA cases.
- Added 94-nt motif analysis for local axial stiffness and Kilchherr blunt-end stacking energy.
- Added a 600-dpi schematic, revised manuscript and manuscript insertion pack.

## Scientific/provenance corrections
- TRX DOI corrected to `10.1093/nar/gkp962`.
- Gorin et al. (1995) mean-twist citation corrected to J Mol Biol 247(1):34–48, DOI `10.1006/jmbi.1994.0120`.
- Beno et al. (2011) is retained as p53 cooperativity/cyclization torsional context, not proof of the exact 16-entry twist-dispersion table.
- CAP primary-kink variants are attributed to Napoli et al. (2006), J Mol Biol 357(1):173–183, DOI `10.1016/j.jmb.2005.12.051`; the old manifest DOI was unrelated.
- The axial-stiffness table remains `provisional_local_scale`; the source files do not show the exact derivation of its 16 values.

## Not included in the uploaded archive
The v1.1.0 YAML references three external CSVs that were not present in the ZIP:
- `datasets/tables/mgw_4mer.csv`
- `datasets/tables/helical_rise_4mer.csv`
- `datasets/tables/dnase1_6mer.csv`

The software supports these files and reports a clear missing-file error if selected. The Streamlit interface hides these optional descriptors until the corresponding CSVs are installed. See `datasets/tables/README.md` for the expected CSV schema.

## Validation performed
- Python syntax compilation passed for `app.py`, `dnaflex_analysis.py`, `dnaflex_visuals.py` and `ui_config.py`.
- YAML audit confirmed `deformation_mode` on all 14 descriptors and the corrected `persistence_length` CC value of 41.7 nm.
- Vectorized k-mer lookup matched a naive reference implementation for all inline descriptors, including ambiguous-base handling.
- Matplotlib smoke tests generated the three-panel and dual-regime figures.
- Notebook code cells passed syntax compilation.
- Runtime benchmark values are intentionally left to the notebook run on the target release machine; no performance numbers are invented.

## Deployment hotfix (19 December 2026)

- Fixed the Streamlit example-data loader to resolve datasets from the application
  directory and common deployment layouts, and added embedded synthetic fallbacks
  for all seven example choices if the dataset folder is missing.
- Replaced the Home-tab schematic with a clearer three-panel illustration of
  B-DNA bending, twisting and axial stretching; the image is bundled in both
  WEBP and PNG formats.
- Added deployment smoke tests for example assets, the Home schematic and the
  three-mode descriptor registry. All four pytest checks passed; all seven
  bundled example reads and all seven missing-folder fallback reads passed.
- Python compilation checks passed for the Streamlit app and core modules. A
  full Streamlit server launch was not performed in this build environment
  because Streamlit is not installed here; deploy using requirements.txt.

## Deployment reliability patch (December 2026)

- Hardened the example-data reader to search the application-relative `datasets/` directory and common deployment layouts before using embedded synthetic fallback examples. This prevents the Upload & Analyse tab from failing when a Streamlit deployment omits bundled example files.
- Added a deployment smoke test for the example assets, fallback reader, Home-page schematic, and descriptor-mode registry.
- Replaced the Home-page schematic with a newly rendered scientific illustration that distinguishes B-DNA bending, twisting, and axial stretching. The image is packaged as both WebP and PNG.
- Verified Python compilation and the deployment smoke tests (`4 passed`).
