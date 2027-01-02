# analysis_stiffness: layer-resolved comparison with Jiang et al. (2024)

**Added in v1.1.0. Not part of the archived Zenodo release v1.0.0.** Nothing in the v1.0.0 model, parameters or validation scripts is used differently here; `ebframework.py` is imported unmodified.

## Purpose
Tests the density-linked stiffness formulation (Eqs. 1-5) against the layer-resolved density, vascular-bundle fraction and bending modulus of the Moso bamboo wall reported by Jiang et al. (2024), and examines the mismatch. The comparison concerns natural wall tissue; it is **not** a validation of finished engineered-bamboo products, and it is not a recalibration: no model parameter is changed.

## Value types (never mixed)
| Type | Meaning |
|---|---|
| published | number printed in the paper (L1 and L7 moduli, pooled density, bundle fractions of Fig. 4b, step percentages) |
| digitized | estimate read from Figs 4a, 4c and 5f by pixel analysis; uncertainty +-0.1 GPa, +-5 kg/m3, +-0.3 percentage points; error bars are as plotted (their meaning is not stated in the paper) |
| derived | calculated from published values (L2-L6 moduli from the printed step percentages, read as successive decreases; confirmed against Fig. 5f within 0.17 GPa) |
| model | unmodified model prediction |

## Assumptions and open issues
- The position of the seven slivers and of the 8 mm strip in the wall is not reported. Primary mapping P1 (10 mm wall, strip at xi 0.1-0.9, slivers centred) was fixed before the comparison; S2-S8 are alternatives.
- **Label discrepancy.** The text gives whole-strip moduli B_QB 9.6 and B_HB 10.5 GPa; Fig. 5f shows about 10.6 (B_QB) and 9.6 GPa (B_HB). The source does not settle this; both assignments are reported and neither is preferred.
- Bundle area fraction is used as an upper-bound proxy of the fibre fraction.
- Attribution diagnostics are descriptive; no parameter is fitted.

## Contents
| Path | Purpose |
|---|---|
| `run_stiffness_analysis.py` | driver: digitization (only if images are supplied), audit, Jiang comparisons, updated Fig. 3 |
| `digitize/` | pixel-analysis scripts and their raw outputs (`fig4a_raw.json`, `fig4c_raw.json`, `fig5f_raw.json`) |
| `stiffness_audit.py`, `stiffness_audit_v2.py` | audit of the linked stiffness against wall and laminated-bamboo-lumber moduli |
| `jiang_comparison.py` | text-value comparison (published and derived values) |
| `jiang_figures_comparison.py` | digitized layer comparison, mapping envelope, density-stiffness and attribution diagnostics |
| `make_fig3_updated.py` | Fig. 3 with the layer-resolved panel (d) |
| `results/` | committed outputs: `Jiang_2024_Digitized_Figure_Data.csv`, `Jiang_layer_comparison_digitized.csv`, `jiang_figure_comparison.json`, audit files, etc. (frozen copy for the test) |
| `figures/` | Fig3_updated, Fig_Jiang_digitized_comparison, Fig_Jiang_radial_comparison (png, pdf) |
| `figure_sources/` | empty; see its README |

## Reproduce
    python3 run_all.py                              # repository root, creates results/ needed by Fig. 3a-c
    python3 analysis_stiffness/run_stiffness_analysis.py
    python3 tests/test_stiffness_analysis.py        # regenerated results equal the committed ones (rel. tol. 1e-9)
Digitization needs Pillow only if the article images are supplied (`pip install pillow`).

## Mapping to the manuscript
Tables S18-S21 and Figure S4 of the Supplementary Information; Fig. 3(d) and Section 3.2 of the manuscript.
