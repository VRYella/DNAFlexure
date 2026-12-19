# DNAflexure v3 deployment update

## Fixes
- Example loading now resolves paths relative to `app.py` and checks common deployment layouts.
- Missing optional examples no longer raise `FileNotFoundError` or crash a Streamlit page.
- Basic tutorial examples have explicitly synthetic fallbacks.
- Literature-derived sequence examples are **not** replaced with synthetic data. If one is absent, the Advanced page displays a warning and leaves the sequence fields empty.
- The Home page uses the supplied `flexibility_modes.webp` illustration and a simplified three-mode layout.
- UI and plot typography use a consistent modern system-font stack (Inter when available, with platform fallbacks).

## Streamlit Cloud deployment
1. Extract the complete `DNAflexure_JCIM_upgrade` directory into the GitHub repository.
2. Keep `app.py`, the analysis modules, `ui_config.py`, `descriptors.yaml`, `flexibility_modes.webp`, and the complete `datasets/` directory together.
3. Commit and push the full directory, including the literature FASTA files under `datasets/`.
4. In Streamlit Cloud, select **Manage app → Reboot** after the new commit is deployed.

The app remains usable if optional examples are absent. However, literature example buttons require the corresponding original FASTA files in `datasets/`; this is intentional to avoid silently substituting synthetic sequences for published constructs.
