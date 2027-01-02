# Changelog

## v1.1.0
Added
- `analysis_stiffness/`: layer-resolved comparison of the density-linked stiffness model with Jiang et al. (2024) (digitized figure estimates, comparison scripts, sensitivity over eight layer-position mappings, density-stiffness and attribution diagnostics, generated figures, frozen result files).
- `tests/test_stiffness_analysis.py`; `CHANGELOG.md`.
Modified (documentation and labels only; no numerical result changes)
- `README.md`: describes the new analysis, value types, the whole-strip label discrepancy, limitations; licence section now states MIT.
- `figures.py`, `make_validation_figure.py`: equation labels in figure text aligned with the manuscript numbering (original connection equations are Eqs. S1-S2).
- `buckling_specimens.py`: docstring (verification note for the Hong 2021 per-specimen data).
- `data/hong2021_per_specimen.csv`: provenance note column only (numeric columns unchanged).
- `data/connection_params.json`, `reference_results/results/connection_validation.json`: stored file hash of the Hong csv updated accordingly.
Unchanged: `ebframework.py`, `connection_model.py`, `validation_suite.py`, all model parameters, `run_all.py`, `LICENSE`, and all numerical reference results.

## v1.0.0
Initial release (Zenodo DOI 10.5281/zenodo.25653242).
