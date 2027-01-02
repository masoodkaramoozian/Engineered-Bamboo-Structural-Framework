# Engineered-bamboo structural assessment framework: code and data

Python code that accompanies the manuscript *A density-linked multi-scale framework for engineered bamboo members: stiffness, stability, fire and carbon* (submitted to Engineering Structures; final version v5). **Release v1.1.0** adds the layer-resolved stiffness investigation against Jiang et al. (2024) in `analysis_stiffness/`; all v1.0.0 models, parameters, validation scripts and numerical results are unchanged (see `CHANGELOG.md`).

**What this repository is.** It regenerates the computed results, tables and figures of the manuscript from **transcribed published data** and from the model inputs in `ebframework.py` (Table A1 of the paper). It is **not** a reproduction of laboratory tests: it contains no raw test records (load-displacement curves, photographs, specimen-level data beyond the values printed in the cited papers), and it does not make the experiments reproducible. The framework is partially validated and is not a validated design tool; read the limitations in the paper before using any number.

## Quick start
    pip install -r requirements.txt     # numpy >= 2.0, scipy, matplotlib
    python3 run_all.py                  # about 3 minutes; prints ALL STEPS OK
`run_all.py` (unchanged from v1.0.0) creates `results/` and `out/`, runs the steps below in order and finishes with two tests. The added stiffness analysis is run separately (see `analysis_stiffness/README.md`):

    python3 analysis_stiffness/run_stiffness_analysis.py    # after run_all.py; about 1 minute
    python3 tests/test_stiffness_analysis.py               # regenerated results equal the committed ones

 Tested with Python 3.11-3.13, numpy 2.5, scipy 1.18 and matplotlib 3.11. No other software is needed.

## Contents
| Path | Purpose |
|---|---|
| `ebframework.py` | framework (Eqs. 1-16), case studies (truss, portal frame, grid shell), fire, moisture, LCA, Monte Carlo (seeds 1 and 7) |
| `connection_model.py` | original and revised bolted-connection models; calibration on set C, evaluation on the hold-out sets |
| `validation_suite.py` | fire (Xu 2020, Chen 2019), wall-gradient and original connection comparisons; the Xu and Chen values are typed inline |
| `buckling_validation.py`, `buckling_specimens.py` | column comparison with Hong 2021 (group means; 14 specimens) |
| `stiffness_sensitivity.py` | case studies with measured moduli substituted for the calculated modulus (Table V9) |
| `density_link_effects.py`, `carbon_checks.py` | linked-versus-reported density comparison (Table 6); carbon checks |
| `source_verification.py`, `source_verification_xch.py` | published tables of Tang 2019, Wang 2022, Xu 2020, Chen 2019 and Hong 2021 typed with page and table references and compared with the input data; they stop on any mismatch |
| `make_validation_figure.py`, `figures.py` | figures |
| `data/` | transcribed experimental inputs (see provenance) and `connection_params.json` (rewritten by `connection_model.py`) |
| `analysis_stiffness/` | **new in v1.1.0 (not in Zenodo v1.0.0):** digitization of Figs 4a, 4c and 5f of Jiang et al. (2024) (estimates, labelled as such), layer-resolved comparison with the model, mapping envelope, density-stiffness and attribution diagnostics, updated Fig. 3 and Fig. S4; see its README |
| `tests/test_stiffness_analysis.py` | **new:** re-runs the stiffness analysis and compares with the committed `analysis_stiffness/results/` (relative tolerance 1e-9) |
| `tests/test_regression.py` | with the first-version settings (reported densities, original connection model) the code reproduces the first-version results in `legacy_v1/`; calibration split integrity; stored parameters equal a fresh calibration |
| `tests/test_reference_results.py` | every regenerated result file equals the corresponding file in `reference_results/` (relative tolerance 1e-9) |
| `reference_results/` | the result files (json, csv) from which the manuscript numbers were generated |
| `legacy_v1/` | only the first-version result files used by the regression test (the first-version scripts are not included) |

Run order matters (see `run_all.py`). Output locations: `results/*.csv|json` (comparisons and tables), `out/results*.json` (case studies), `out/Fig*.png|pdf` and `results/Fig10.*` (figures).

## Mapping to the manuscript
Tables: connections (V2r) `results/connections_V2r.csv`; fire V1a/V1b `results/fire_xu2020.csv`, `fire_chen2019.csv`; wall gradient (V4) `results/gradient_validation.csv`; columns (V7) `results/buckling_validation.*`, `buckling_specimens.json`; stiffness sensitivity (V9) `results/stiffness_sensitivity.*`; linked versus reported density (Table 6) `results/density_link_effects.*`; carbon `results/carbon_checks.json`; case studies (Tables 1-5) `out/results.json`. Figures 1-12: Fig. 1 `out/Fig1`, 2 `Fig2`, 3 `Fig7`, 4 `Fig3`, 5 `Fig4`, 6 `Fig9`, 7 `Fig5`, 8 `Fig6`, 9 `Fig8`, 10 `results/Fig10`, 11 `Fig11`, 12 `Fig12`.
The manuscript text itself and its build scripts are not part of this repository.

## Settings
`ebframework.settings(density=..., connection=...)`: density `"linked"` (modulus and density of glued laminated and laminated veneer bamboo from the radial gradation) or `"reported"` (Table A1 product values); connection `"revised"` or `"original"`. `"reported"` with `"original"` reproduces the first version of the study (tested).

## Data provenance
| Data | Source | Status |
|---|---|---|
| `tang2019_single_bolt.csv`, `tang2019_two_bolt.csv` | Tang et al. 2019, Structures 20:324-339 (Tables 6, 7, 9, 10) | compared value by value with the original PDF |
| `wang2022_groups.csv` | S. Wang et al. 2022, Constr. Build. Mater. 345:128302 (Tables 1, 4, 5) | compared with the original PDF; density not reported |
| `hong2021_*` | Hong et al. 2021, Structures 33:678-692 | compared with the author manuscript (Tables 1, 3, 5), not with typeset pages; section area derived (I = 7.9e6 mm4 is printed) |
| Xu and Chen fire data (inline in `validation_suite.py`) | M. Xu et al. 2020 (typeset PDF); Chen et al. 2019 (author manuscript) | compared with the PDFs; Chen depths are equivalent-rectangle depths; the scrimber rate 0.47 mm/min is quoted in Xu 2020 from Xu et al. 2018, which was not opened |
| Wall-gradient data | Dixon and Gibson 2014; Jiang et al. 2024 | Dixon: values from tables and text. Jiang: printed values plus **digitized estimates** read from Figs 4a, 4c and 5f (+-0.1 GPa, +-5 kg/m3, +-0.3 percentage points) in `analysis_stiffness/`; the article and its figure images are not redistributed |
The values are numerical facts transcribed from the papers with citations; the papers themselves are not redistributed. Please cite the original papers when reusing the data files.

## Known limitations (stated in the manuscript)
The connection model is calibrated on one test programme and its hold-out sets are not independent; the bolt grade of those tests is not reported (results hold only for a bolt strength of at least 565 MPa); the truss connection result is an extrapolation. The calculated modulus of glued laminated and laminated veneer bamboo (12.9 GPa) exceeds measured moduli of laminated bamboo lumber by 42-59%. The elastic range of the column model is not validated. Fire-resistance time rests on two beams and scrimber charring is underpredicted. Carbon and moisture modules have no experimental validation.

**Stiffness (v1.1.0).** 12.9 GPa is a model-derived reference value, not a validated product modulus. Against the digitized layer data of Jiang et al. (2024) the model underpredicts outer-wall stiffness and density, overpredicts inner-wall stiffness and does not reproduce the gradient amplitude (manuscript Section 3.2). This does not validate finished products. Layer positions in the source are unknown (primary mapping plus seven alternatives), and the whole-strip moduli are labelled differently in the text and in Fig. 5f of the source; both assignments are reported. The repository reproduces the computations, not the experiments.

## Licence
MIT License (see `LICENSE`). The cited papers and their figures remain under their own licences and are not redistributed; please cite them when reusing the data files.
