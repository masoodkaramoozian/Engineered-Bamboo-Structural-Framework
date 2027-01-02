"""Model vs Jiang 2024 using DIGITIZED values of Figs 4a, 4c, 5f (estimates from pixel analysis, not exact measurements).
Model is imported unmodified and no parameter is changed. Reuses the position scenarios of jiang_comparison.py."""
import os, io, json, csv, runpy, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "results"); FIG = os.path.join(HERE, "figures")
with contextlib.redirect_stdout(io.StringIO()): G = runpy.run_path(os.path.join(HERE, "jiang_comparison.py"))
SC, model, eb = G["SC"], G["model"], G["eb"]; Ef, Em = eb.INPUTS["Ef"] / 1000, eb.INPUTS["Em"] / 1000
D = os.path.join(HERE, "digitize")
f5 = json.load(open(os.path.join(D, "fig5f_raw.json"))); f4a = json.load(open(os.path.join(D, "fig4a_raw.json"))); f4c = json.load(open(os.path.join(D, "fig4c_raw.json")))["rows"]
names = ["L1","L2","L3","L4","L5","L6","L7","LZ"]
# ---------------- digitized arrays (index 0..6 = L1..L7, 7 = LZ strip)
E = {k: np.array([r["value"] for r in f5[k]]) for k in f5}
SD = {k: np.array([(r["caps_val"][0] - r["caps_val"][1]) / 2 for r in f5[k]]) for k in f5}
rho = np.array([r["density"] * 1000 for r in f4a]); rho_sd = np.array([(r["sd_up"] + r["sd_dn"]) / 2 * 1000 for r in f4a])
VB = np.array([r["value_pct"] for r in f4c]) / 100.0
VB_printed = np.array([0.567, 0.482, 0.364, 0.331, 0.281, 0.273, 0.184])
U_E, U_RHO, U_VB = 0.10, 5.0, 0.003     # digitization uncertainty (GPa, kg/m3, fraction)
# ---------------- verification of printed and reconstructed values
rec = G["exp"]; ver = {}
for k in ("B_QB", "B_HB"):
    ver[k] = dict(printed_L1=G["E_L1"][k], dig_L1=float(E[k][0]), printed_L7=G["E_L7"][k], dig_L7=float(E[k][6]),
        derived_L2_L6=[float(x) for x in rec[k]["adjusted"][1:6]], digitized_L2_L6=[float(x) for x in E[k][1:6]],
        diff_L2_L6=[float(E[k][i] - rec[k]["adjusted"][i]) for i in range(1, 6)],
        max_abs_diff=float(max(abs(E[k][i] - rec[k]["adjusted"][i]) for i in range(1, 6))),
        max_rel_diff_pct=float(max(100 * abs(E[k][i] - rec[k]["adjusted"][i]) / E[k][i] for i in range(1, 6))),
        literal_reading_L7=float(rec[k]["literal"][6]))
ver["strip_swap"] = dict(text_QB=9.6, text_HB=10.5, fig_QB=float(E["B_QB"][7]), fig_HB=float(E["B_HB"][7]))
ver["density_checks"] = dict(dig_min=float(rho[:7].min()), dig_max=float(rho[:7].max()), dig_mean_L1_L7=float(rho[:7].mean()), printed_min=680, printed_max=1020, printed_mean=770)
ver["VB_check_max_abs_pp"] = float(100 * np.max(np.abs(VB[:7] - VB_printed)))
# ---------------- statistics helpers
def st(m, e, sd=None):
    d = m - e; r = dict(MAE=float(np.mean(np.abs(d))), RMSE=float(np.sqrt(np.mean(d**2))), bias=float(np.mean(d)), MAPE_pct=float(np.mean(100 * np.abs(d) / e)), mean_signed_pct=float(np.mean(100 * d / e)))
    if sd is not None: r["mean_abs_z"] = float(np.mean(np.abs(d) / sd))
    return r
R = {"verification": ver}
# ---------------- per-scenario comparisons
Vf_layers = {}
R["scenarios"] = {}
for n, s in SC.items():
    cen = np.array([(b[0] + b[1]) / 2 for b in s["bands"]])
    Vf_band = np.array([np.mean(eb.Vf(np.linspace(b[0], b[1], 401))) for b in s["bands"]]); Vf_layers[n] = Vf_band
    m = model[n]; r = dict(desc=s["desc"], Vf=Vf_band.tolist(), rho=m["rho"].tolist(), E=m["E_flex"].tolist())
    r["density"] = st(m["rho"], rho[:7], rho_sd[:7]); r["bundle_vs_Vf"] = st(Vf_band, VB[:7])
    for k in ("B_QB", "B_HB"): r["E_" + k] = st(m["E_flex"], E[k][:7], SD[k][:7])
    r["strip"] = dict(E_model=m["strip_flex"], rho_model=m["strip_rho"], Vf_model=float(np.mean(eb.Vf(np.linspace(*s["strip"], 801)))),
                      E_err_pct_figQB=100 * (m["strip_flex"] - E["B_QB"][7]) / E["B_QB"][7], E_err_pct_figHB=100 * (m["strip_flex"] - E["B_HB"][7]) / E["B_HB"][7],
                      rho_err_pct=100 * (m["strip_rho"] - rho[7]) / rho[7], Vf_vs_VB_pct=100 * (np.mean(eb.Vf(np.linspace(*s["strip"], 801))) - VB[7]) / VB[7])
    R["scenarios"][n] = r
# ---------------- density-stiffness relationship
slope_model = (Ef - Em) / ((eb.INPUTS["rho_f"] - eb.INPUTS["rho_m"]))   # GPa per kg/m3 = 0.0475
def ols(x, y):
    X = np.column_stack([np.ones_like(x), x]); b, *_ = np.linalg.lstsq(X, y, rcond=None); res = y - X @ b; n = len(x)
    s2 = res @ res / (n - 2); cov = s2 * np.linalg.inv(X.T @ X); r2 = 1 - (res @ res) / np.sum((y - y.mean())**2)
    return dict(intercept=float(b[0]), slope=float(b[1]), slope_se=float(np.sqrt(cov[1, 1])), r2=float(r2), n=n)
from scipy.stats import spearmanr, pearsonr
rel = {"model_law_slope_GPa_per_kgm3": slope_model}
for k in ("B_QB", "B_HB"):
    x7, y7 = rho[:7], E[k][:7]; d = {}
    d["OLS_L1_L7"] = ols(x7, y7); d["OLS_L1_L6"] = ols(rho[:6], E[k][:6]); d["OLS_L2_L7"] = ols(rho[1:7], E[k][1:7])
    d["pearson_L1_L7"] = float(pearsonr(x7, y7)[0]); d["spearman_L1_L7"] = float(spearmanr(x7, y7)[0])
    d["leave_one_out_slope_range"] = [float(min(ols(np.delete(x7, i), np.delete(y7, i))["slope"] for i in range(7))), float(max(ols(np.delete(x7, i), np.delete(y7, i))["slope"] for i in range(7)))]
    law = Em + slope_model * (rho[:7] - eb.INPUTS["rho_m"]); d["law_E_at_measured_rho"] = law.tolist()
    d["law_err_pct"] = (100 * (law - y7) / y7).tolist(); d["law_stats"] = st(law, y7, SD[k][:7])
    d["E_per_layer_vs_rho_pairs"] = [[float(a), float(b)] for a, b in zip(x7, y7)]
    rel[k] = d
# model's own layer relation (P1)
rel["model_layer_OLS_P1"] = ols(model["P1"]["rho"], model["P1"]["E_flex"])
R["density_stiffness"] = rel
# ---------------- fibre fraction vs constituent modulus diagnostics (descriptive; nothing fitted)
diag = {}
for k in ("B_QB", "B_HB"):
    e = E[k][:7]; vb = VB[:7]
    Ub = vb * Ef + (1 - vb) * Em                              # Voigt with model constituents if Vf = bundle fraction (upper bound on fibre fraction)
    Vf_imp = (e - Em) / (Ef - Em)                              # fibre fraction implied by Ef=40, Em=2
    Ef_lb = (e - (1 - vb) * Em) / vb                           # lower bound of effective fibre modulus if Vf <= bundle fraction
    diag[k] = dict(E_bound_GPa=Ub.tolist(), E_over_bound=(e / Ub).tolist(), Vf_implied=Vf_imp.tolist(), fibre_share_of_bundle_needed=(Vf_imp / vb).tolist(),
        Ef_eff_lower_bound_GPa=Ef_lb.tolist(), E_per_VB_GPa=(e / vb).tolist(), cf_E_with_Vf_equal_VB=Ub.tolist(), cf_err_pct=(100 * (Ub - e) / e).tolist(),
        ratioL1_L7_E=float(e[0] / e[6]), ratioL1_L7_VB=float(vb[0] / vb[6]), ratioL1_L7_Ef_lb=float(Ef_lb[0] / Ef_lb[6]),
        VB_vs_E_OLS=ols(vb, e))
# Vf needed vs model per layer (P1) and cf: model Vf with model constituents but *measured* VB shows that Vf alone cannot fix inner
diag["model_Vf_P1"] = Vf_layers["P1"].tolist(); diag["model_Vf_over_VB_P1"] = (Vf_layers["P1"] / VB[:7]).tolist()
diag["VB_shape"] = dict(VB=VB[:7].tolist(), lin_slope_per_layer=float(np.polyfit(np.arange(7), VB[:7], 1)[0]), model_Vf_P1_step=np.diff(Vf_layers["P1"]).tolist(), VB_step=np.diff(VB[:7]).tolist())
R["attribution"] = diag
json.dump(R, open(os.path.join(OUT, "jiang_figure_comparison.json"), "w"), indent=1)
# ---------------- CSVs
rows = []
FIGSRC = {"E": "Fig. 5f", "rho": "Fig. 4a", "VB": "Fig. 4c"}
for i, nm in enumerate(names):
    for k in ("B_QB", "B_HB"):
        rows.append(dict(quantity="bending MOE", loading=k, layer=nm, value=round(float(E[k][i]), 2), unit="GPa", error_bar_half_width_as_plotted=round(float(SD[k][i]), 2),
            digitization_uncertainty="+/-%.2f GPa" % U_E, data_class="DIGITIZED_ESTIMATE", source_figure="Fig. 5f (axis 0-32 GPa, ticks every 8)", note="error bar meaning (SD?) not stated in the text"))
    rows.append(dict(quantity="air-dry density", loading="-", layer=nm, value=round(float(rho[i]), 1), unit="kg/m3", error_bar_half_width_as_plotted=round(float(rho_sd[i]), 1),
        digitization_uncertainty="+/-%.0f kg/m3" % U_RHO, data_class="DIGITIZED_ESTIMATE", source_figure="Fig. 4a (axis in g/cm3, ticks 0.60-1.05; converted x1000)", note="likely rounded to 0.01 g/cm3 in the source plot"))
    rows.append(dict(quantity="vascular-bundle area fraction", loading="-", layer=nm, value=round(float(VB[i]), 4), unit="fraction", error_bar_half_width_as_plotted="not extracted (inset images overlap caps)",
        digitization_uncertainty="+/-%.3f" % U_VB, data_class="DIGITIZED_ESTIMATE" if nm == "LZ" else "DIGITIZED_ESTIMATE (printed in Fig. 4b: %.1f%%)" % (100 * VB_printed[i]), source_figure="Fig. 4c (axis 0-60 %)", note="L1-L7 agree with the values printed in Fig. 4b within 0.3 percentage points" if nm != "LZ" else "LZ = whole strip; no printed value"))
with open(os.path.join(OUT, "Jiang_2024_Digitized_Figure_Data.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0].keys())); w.writeheader(); w.writerows(rows)
# merge with v1 text-based CSV: replace NOT AVAILABLE placeholders
v1 = list(csv.DictReader(open(os.path.join(OUT, "Jiang_2024_Extracted_Data.csv")))); keep = [r for r in v1 if r["data_class"] != "figure_only_not_digitized" and "source_figure" not in r]
for r in keep: r.setdefault("error_bar_half_width_as_plotted", ""); r.setdefault("source_figure", "text")
merged = keep + [dict(quantity=r["quantity"], loading=r["loading"], layer=r["layer"], value=r["value"], unit=r["unit"], data_class=r["data_class"], uncertainty=r["digitization_uncertainty"],
                 locator=r["source_figure"], source="Jiang et al. 2024, Materials 17(9):2069, doi:10.3390/ma17092069", error_bar_half_width_as_plotted=r["error_bar_half_width_as_plotted"], source_figure=r["source_figure"]) for r in rows]
ks = ["quantity","loading","layer","value","unit","data_class","uncertainty","error_bar_half_width_as_plotted","locator","source_figure","source"]
with open(os.path.join(OUT, "Jiang_2024_Extracted_Data_v2.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, ks, extrasaction="ignore"); w.writeheader(); w.writerows(merged)
# layer table
lt = []
for i in range(7):
    for k in ("B_QB", "B_HB"):
        lt.append(dict(loading=k, layer=names[i], rho_exp=round(float(rho[i]), 1), rho_model_P1=round(float(model["P1"]["rho"][i]), 1), rho_err_pct=round(100 * (model["P1"]["rho"][i] - rho[i]) / rho[i], 1),
            VB_exp=round(float(VB[i]), 3), Vf_model_P1=round(float(Vf_layers["P1"][i]), 3), E_exp=round(float(E[k][i]), 2), E_sd=round(float(SD[k][i]), 2), E_model_P1=round(float(model["P1"]["E_flex"][i]), 2),
            E_err_pct=round(100 * (model["P1"]["E_flex"][i] - E[k][i]) / E[k][i], 1), E_err_in_SD=round(float((model["P1"]["E_flex"][i] - E[k][i]) / SD[k][i]), 2),
            E_law_at_exp_rho=round(float(rel[k]["law_E_at_measured_rho"][i]), 2), law_err_pct=round(float(rel[k]["law_err_pct"][i]), 1),
            E_bound_Vf_eq_VB=round(float(diag[k]["E_bound_GPa"][i]), 2), E_over_bound=round(float(diag[k]["E_over_bound"][i]), 2), Ef_eff_lower_bound=round(float(diag[k]["Ef_eff_lower_bound_GPa"][i]), 1),
            fibre_share_of_bundle_needed=round(float(diag[k]["fibre_share_of_bundle_needed"][i]), 2)))
with open(os.path.join(OUT, "Jiang_layer_comparison_digitized.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, list(lt[0].keys())); w.writeheader(); w.writerows(lt)
# ---------------- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
L = np.arange(1, 8); fig, ax = plt.subplots(2, 3, figsize=(15, 8.6)); A = ax.ravel()
envE = np.array([model[n]["E_flex"] for n in SC]); envr = np.array([model[n]["rho"] for n in SC]); envV = np.array([Vf_layers[n] for n in SC])
cols = {"B_QB": "#1b6ca8", "B_HB": "#c05a00"}
for k in cols: A[0].errorbar(L, E[k][:7], yerr=SD[k][:7], fmt="o--", color=cols[k], capsize=3, label=k + " digitized (Fig. 5f)")
A[0].fill_between(L, envE.min(0), envE.max(0), color="0.82", label="model, 8 position scenarios"); A[0].plot(L, model["P1"]["E_flex"], "k-", lw=2, label="model P1")
A[0].set_title("(a) Layer bending modulus"); A[0].set_ylabel("GPa"); A[0].legend(fontsize=7)
A[1].errorbar(L, rho[:7], yerr=rho_sd[:7], fmt="o--", color="crimson", capsize=3, label="digitized (Fig. 4a)"); A[1].fill_between(L, envr.min(0), envr.max(0), color="0.82", label="model envelope"); A[1].plot(L, model["P1"]["rho"], "k-", lw=2, label="model P1")
A[1].set_title("(b) Layer air-dry density"); A[1].set_ylabel("kg/m3"); A[1].legend(fontsize=7)
A[2].plot(L, VB[:7], "o--", color="green", label="vascular-bundle area fraction (Fig. 4c)"); A[2].fill_between(L, envV.min(0), envV.max(0), color="0.82", label="model Vf envelope"); A[2].plot(L, Vf_layers["P1"], "k-", lw=2, label="model Vf, P1")
A[2].set_title("(c) Bundle fraction vs model fibre fraction"); A[2].legend(fontsize=7)
for k in cols:
    A[3].plot(rho[:7], E[k][:7], "o", color=cols[k], label=k + " layers")
    for i in range(7): A[3].annotate(names[i], (rho[i], E[k][i]), fontsize=7, xytext=(3, 3), textcoords="offset points")
xx = np.linspace(650, 1050, 50); A[3].plot(xx, Em + slope_model * (xx - eb.INPUTS["rho_m"]), "k-", label="model law (47.5 MPa per kg/m3)"); A[3].plot(model["P1"]["rho"], model["P1"]["E_flex"], "ks", mfc="none", label="model layers P1")
A[3].set_xlabel("density (kg/m3)"); A[3].set_ylabel("E (GPa)"); A[3].set_title("(d) Density-stiffness relation"); A[3].legend(fontsize=7)
for k in cols: A[4].plot(L, diag[k]["E_bound_GPa"], "^:", color=cols[k], mfc="none", label=k + ": Voigt bound, Vf = bundle fraction"); A[4].plot(L, E[k][:7], "o-", color=cols[k], label=k + " measured")
A[4].set_title("(e) Measured E vs Voigt bound (Ef 40, Em 2)"); A[4].set_ylabel("GPa"); A[4].legend(fontsize=7)
for k in cols: A[5].plot(L, diag[k]["Ef_eff_lower_bound_GPa"], "o-", color=cols[k], label=k)
A[5].axhline(Ef, color="k", ls="--", label="model Ef = 40 GPa"); A[5].set_title("(f) Effective fibre modulus needed (lower bound)"); A[5].set_ylabel("GPa"); A[5].legend(fontsize=7)
for a_ in A: a_.grid(alpha=.3); a_.set_xlabel(a_.get_xlabel() or "layer (L1 outer ... L7 inner)")
fig.suptitle("Jiang et al. 2024 vs unmodified model. Experimental values are DIGITIZED ESTIMATES from Figs 4a, 4c, 5f (uncertainty: 0.1 GPa, 5 kg/m3, 0.3 pp)", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "Fig_Jiang_digitized_comparison.png"), dpi=190); fig.savefig(os.path.join(FIG, "Fig_Jiang_digitized_comparison.pdf"))
print(json.dumps({"ver": ver, "P1": {k: R["scenarios"]["P1"][k] for k in ("density", "bundle_vs_Vf", "E_B_QB", "E_B_HB", "strip")}, "env_density_MAE": [min(R["scenarios"][n]["density"]["MAE"] for n in SC), max(R["scenarios"][n]["density"]["MAE"] for n in SC)],
   "env_E_RMSE": {k: [min(R["scenarios"][n]["E_" + k]["RMSE"] for n in SC), max(R["scenarios"][n]["E_" + k]["RMSE"] for n in SC)] for k in ("B_QB", "B_HB")}, "rel": {k: {x: rel[k][x] for x in ("OLS_L1_L7", "OLS_L1_L6", "pearson_L1_L7", "spearman_L1_L7", "leave_one_out_slope_range", "law_err_pct", "law_stats")} for k in ("B_QB", "B_HB")}, "model_layer_OLS": rel["model_layer_OLS_P1"],
   "diag": {k: {x: diag[k][x] for x in diag[k] if x not in ("cf_E_with_Vf_equal_VB",)} for k in ("B_QB", "B_HB")}, "VBshape": diag["VB_shape"], "Vf_over_VB": diag["model_Vf_over_VB_P1"]}, indent=1, default=float))
