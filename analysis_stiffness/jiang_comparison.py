"""Jiang et al. 2024 (Materials 17(9):2069) vs the UNMODIFIED stiffness model. No parameter is changed or fitted.
Writes: results/Jiang_2024_Extracted_Data.csv, results/jiang_comparison.json, results/Radial_Stiffness_Comparison tables, figures/*.png"""
import sys, os, json, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
import ebframework as eb
I = eb.INPUTS; Ef, Em = I["Ef"], I["Em"]
OUT = os.path.join(HERE, "results"); FIG = os.path.join(HERE, "figures"); os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)

# ------------------------------------------------------------------ experimental data (text of the paper only)
# step percentages as printed: "decreased by x% ... compared to L1"  (literal reading) -- see reconstruction note
PCT = {"B_QB": [23, 21, 20, 11, 37, 42], "B_HB": [19, 19, 24, 20, 26, 36]}
E_L1 = {"B_QB": 25.6, "B_HB": 23.3}; E_L7 = {"B_QB": 3.8, "B_HB": 4.2}; E_STRIP = {"B_QB": 9.6, "B_HB": 10.5}
def stepwise(L1, pct, delta=0.0):
    v = [L1]
    for p in pct: v.append(v[-1] * (1 - (p + delta) / 100.0))
    return np.array(v)
def literal(L1, pct): return np.array([L1] + [L1 * (1 - p / 100.0) for p in pct])
exp = {}
for k in PCT:
    f = stepwise(E_L1[k], PCT[k]); lo = stepwise(E_L1[k], PCT[k], +0.5); hi = stepwise(E_L1[k], PCT[k], -0.5)
    r = np.log(E_L7[k] / f[-1]) ; adj = np.array([E_L1[k] * np.exp(np.log(f[i] / E_L1[k]) + r * i / 6.0) for i in range(7)])
    unc = np.maximum(np.maximum(np.abs(hi - f), np.abs(lo - f)), np.abs(adj - f))
    exp[k] = dict(forward=f, adjusted=adj, literal=literal(E_L1[k], PCT[k]), unc=unc, closure_pct=100 * (f[-1] - E_L7[k]) / E_L7[k])

# ------------------------------------------------------------------ position scenarios (xi: 0 inner, 1 outer; L1 outer)
def stack(T, strip_mm, lo_mm_inner_of_stack):   # returns strip band and sliver bands (L1..L7)
    pass
SC = {}
def mk(name, T, strip_lo_mm, stack_start_mm, desc, primary=False):
    s_lo, s_hi = strip_lo_mm / T, (strip_lo_mm + 8.0) / T
    bands = []
    for k in range(7):      # k=0 -> L1 outer
        hi = (stack_start_mm + 7 - k) / T; lo = hi - 1.0 / T; bands.append((lo, hi))
    SC[name] = dict(T=T, strip=(s_lo, s_hi), bands=bands, desc=desc, primary=primary)
mk("P1", 10, 1.0, 1.5, "PRIMARY (fixed before comparison): T=10 mm; 8 mm strip centred (xi 0.1-0.9); 7x1 mm slivers centred in strip", True)
mk("S2", 10, 1.0, 2.0, "T=10; strip 0.1-0.9; sliver stack flush with outer end of strip")
mk("S3", 10, 1.0, 1.0, "T=10; strip 0.1-0.9; sliver stack flush with inner end of strip")
mk("S4", 10, 2.0, 2.5, "T=10; strip 0.2-1.0 (green skin retained); slivers centred in strip")
mk("S5", 10, 0.0, 0.5, "T=10; strip 0-0.8 (yellow skin retained); slivers centred in strip")
mk("S6", 8, 0.0, 0.5, "T=8 mm (lower wall bound): strip = whole wall; slivers centred")
mk("S7", 12, 2.0, 2.5, "T=12 mm (upper wall bound): strip centred (xi 0.167-0.833); slivers centred")
SC["S8"] = dict(T=None, strip=(0.0, 1.0), bands=[(1 - (k + 1) / 7, 1 - k / 7) for k in range(7)], desc="Earlier audit mapping: 7 equal bands over the whole wall; strip = whole wall", primary=False)

def flex(lo, hi, nl=40):
    x = np.linspace(lo, hi, nl + 1); xm = (x[1:] + x[:-1]) / 2
    return eb.laminate_EL(eb.E_local(xm), np.full(nl, (hi - lo) / nl)) / 1000.0
def axial(lo, hi): return eb.strip_modulus(lo, hi) / 1000.0
def rho(lo, hi): return eb.strip_density(lo, hi)

model = {}
for n, s in SC.items():
    model[n] = dict(E_flex=np.array([flex(*b) for b in s["bands"]]), E_axial=np.array([axial(*b) for b in s["bands"]]),
                    E_centre=np.array([eb.E_local(np.array([(b[0]+b[1])/2]))[0]/1000 for b in s["bands"]]),
                    rho=np.array([rho(*b) for b in s["bands"]]), centre=np.array([(b[0]+b[1])/2 for b in s["bands"]]),
                    strip_flex=flex(*s["strip"]), strip_axial=axial(*s["strip"]), strip_rho=rho(*s["strip"]))
# ------------------------------------------------------------------ statistics
def stats(m, e):
    d = m - e; pe = 100 * d / e
    return dict(MAE_GPa=float(np.mean(np.abs(d))), RMSE_GPa=float(np.sqrt(np.mean(d**2))), bias_GPa=float(np.mean(d)),
                MAPE_pct=float(np.mean(np.abs(pe))), mean_signed_pct=float(np.mean(pe)))
res = {"scenarios": {}}
for n, s in SC.items():
    r = dict(desc=s["desc"], primary=s["primary"], model_E_layers=model[n]["E_flex"].tolist(), model_rho_layers=model[n]["rho"].tolist(),
             model_strip_flex=model[n]["strip_flex"], model_strip_rho=model[n]["strip_rho"], model_mean_layer_rho=float(model[n]["rho"].mean()))
    for k in PCT:
        e = exp[k]["adjusted"]; m = model[n]["E_flex"]
        r[k] = dict(all7=stats(m, e), endpoints_exact=stats(np.array([m[0], m[-1]]), np.array([E_L1[k], E_L7[k]])),
                    strip_err_pct=100 * (model[n]["strip_flex"] - E_STRIP[k]) / E_STRIP[k],
                    ratio_L1_L7_model=float(m[0] / m[-1]), ratio_L1_L7_meas=E_L1[k] / E_L7[k],
                    step_drop_model_pct=(100 * (1 - m[1:] / m[:-1])).tolist(), step_drop_meas_pct=(100 * (1 - e[1:] / e[:-1])).tolist(),
                    L1_err_pct=100 * (m[0] - E_L1[k]) / E_L1[k], L7_err_pct=100 * (m[-1] - E_L7[k]) / E_L7[k],
                    all7_sens_forward=stats(m, exp[k]["forward"]), all7_sens_literal=stats(m, exp[k]["literal"]))
        # gradient shape: ln E vs layer index slope & linearity of E vs position
        xs = np.arange(7); sl_m = np.polyfit(xs, np.log(m), 1)[0]; sl_e = np.polyfit(xs, np.log(e), 1)[0]
        r[k]["lnE_slope_per_layer_model"] = float(sl_m); r[k]["lnE_slope_per_layer_meas"] = float(sl_e)
        # curvature of E vs position (second difference mean), GPa/layer^2
        r[k]["E_curv_model"] = float(np.mean(np.diff(m, 2))); r[k]["E_curv_meas"] = float(np.mean(np.diff(e, 2)))
    res["scenarios"][n] = r
envE = np.array([model[n]["E_flex"] for n in SC]); res["envelope_E_layers"] = dict(min=envE.min(0).tolist(), max=envE.max(0).tolist())
res["envelope_stats"] = {k: dict(endpoint_L1_err_pct=[min(res["scenarios"][n][k]["L1_err_pct"] for n in SC), max(res["scenarios"][n][k]["L1_err_pct"] for n in SC)],
                               endpoint_L7_err_pct=[min(res["scenarios"][n][k]["L7_err_pct"] for n in SC), max(res["scenarios"][n][k]["L7_err_pct"] for n in SC)],
                               strip_err_pct=[min(res["scenarios"][n][k]["strip_err_pct"] for n in SC), max(res["scenarios"][n][k]["strip_err_pct"] for n in SC)],
                               RMSE_all7=[min(res["scenarios"][n][k]["all7"]["RMSE_GPa"] for n in SC), max(res["scenarios"][n][k]["all7"]["RMSE_GPa"] for n in SC)],
                               MAE_all7=[min(res["scenarios"][n][k]["all7"]["MAE_GPa"] for n in SC), max(res["scenarios"][n][k]["all7"]["MAE_GPa"] for n in SC)])
                         for k in PCT}
# ------------------------------------------------------------------ density (only aggregate values are in the text)
res["density"] = dict(exp_mean_kgm3=770.0, exp_range_kgm3=[680.0, 1020.0], exp_note="air-dry, L1-L7 pooled; per-layer values only in Fig. 4a (not extractable here); text says density first decreased then increased from BGL to BYL",
    model_mean_layer_rho_by_scenario={n: float(model[n]["rho"].mean()) for n in SC},
    model_err_mean_pct_by_scenario={n: float(100 * (model[n]["rho"].mean() - 770) / 770) for n in SC},
    model_profile_monotonic=all(bool(np.all(np.diff(model[n]["rho"]) < 0)) for n in SC),
    model_layer_range_P1=[float(model["P1"]["rho"].min()), float(model["P1"]["rho"].max())],
    E_rho_law_at_770_GPa=(Em + 47.5 * (770 - 450)) / 1000, strip_E_meas_GPa=[9.6, 10.5],
    law_err_at_770_pct=[100 * ((Em + 47.5 * 320) / 1000 - e) / e for e in (9.6, 10.5)])
# ------------------------------------------------------------------ diagnostics for attribution (descriptive, nothing fitted)
diag = {}
for k in PCT:
    e = exp[k]["adjusted"]; c = model["P1"]["centre"]
    Vf_imp = (e * 1000 - Em) / (Ef - Em); Vf_mod = eb.Vf(c)
    Ef_eff = (e * 1000 - (1 - Vf_mod) * Em) / Vf_mod / 1000.0
    diag[k] = dict(layer_centre_xi_P1=c.tolist(), Vf_implied_if_Ef40_Em2=Vf_imp.tolist(), Vf_model_P1=Vf_mod.tolist(), Ef_eff_needed_if_model_Vf_GPa=Ef_eff.tolist())
# band-averaging, definition effects (model-internal)
d2 = {}
for n in ("P1", "S8"):
    d2[n] = dict(sliver_band_mean_vs_centre_pct=(100 * (model[n]["E_axial"] / model[n]["E_centre"] - 1)).tolist(),
                 sliver_flex_vs_axial_pct=(100 * (model[n]["E_flex"] / model[n]["E_axial"] - 1)).tolist(),
                 strip_flex_vs_axial_pct=100 * (model[n]["strip_flex"] / model[n]["strip_axial"] - 1))
res["diagnostics"] = dict(identifiability=diag, averaging_and_definition=d2,
    Voigt_floor_inner=dict(note="With Vf=0.15 and Ef=40 GPa the fibre term alone is 6.0 GPa; no Em>=0 reaches 3.8 GPa", fibre_term_GPa=0.15 * 40.0),
    Vf_for_3p8_GPa=(3800 - Em) / (Ef - Em), Vf_for_25p6_GPa=(25600 - Em) / (Ef - Em))
res["reconstruction"] = {k: dict(forward=exp[k]["forward"].tolist(), adjusted=exp[k]["adjusted"].tolist(), literal=exp[k]["literal"].tolist(),
                                 unc=exp[k]["unc"].tolist(), closure_pct=exp[k]["closure_pct"]) for k in PCT}
json.dump(res, open(os.path.join(OUT, "jiang_comparison.json"), "w"), indent=1)

# ------------------------------------------------------------------ extracted-data CSV (original text values kept separate from derived)
rows = []
SRC = "Jiang et al. 2024, Materials 17(9):2069, doi:10.3390/ma17092069"
for k, lab in (("B_QB", "bending, loaded on green layer (BGL)"), ("B_HB", "bending, loaded on yellow layer (BYL)")):
    rows += [dict(quantity="bending MOE", loading=k, layer="L1", value=E_L1[k], unit="GPa", data_class="text_exact", uncertainty="as printed (3 s.f.)", locator="Sec. 3.2 text"),
             dict(quantity="bending MOE", loading=k, layer="L7", value=E_L7[k], unit="GPa", data_class="text_exact", uncertainty="as printed", locator="Sec. 3.2 text"),
             dict(quantity="bending MOE", loading=k, layer="strip", value=E_STRIP[k], unit="GPa", data_class="text_exact", uncertainty="as printed", locator="Sec. 3.2 text")]
    for i in range(6):
        rows.append(dict(quantity="bending MOE step % decrease as printed", loading=k, layer=f"L{i+2}", value=PCT[k][i], unit="%", data_class="text_exact", uncertainty="integer % as printed",
                         locator="Sec. 3.2 text: 'decreased by ... compared to L1' (wording says relative to L1; numbers reproduce L7 only if successive)"))
    for i in range(1, 6):
        rows.append(dict(quantity="bending MOE", loading=k, layer=f"L{i+1}", value=round(float(exp[k]["adjusted"][i]), 3), unit="GPa", data_class="derived_from_text_stepwise_closure_adjusted",
                         uncertainty=f"+/-{exp[k]['unc'][i]:.2f} GPa (rounding interval and closure adjustment)", locator="derived; NOT a measurement; assumes successive-step reading"))
    for i in range(1, 6):
        rows.append(dict(quantity="bending MOE (alt: literal 'relative to L1' reading, inconsistent with stated L7)", loading=k, layer=f"L{i+1}", value=round(float(exp[k]["literal"][i]), 3), unit="GPa",
                         data_class="derived_from_text_literal_reading_REJECTED", uncertainty="n/a", locator="derived; would give L7=%.1f GPa vs printed %.1f" % (exp[k]["literal"][6], E_L7[k])))
rows += [dict(quantity="air-dry density", loading="-", layer="L1-L7 pooled", value=770, unit="kg/m3", data_class="text_exact", uncertainty="mean as printed (0.77 g/cm3)", locator="Sec. 3.1"),
         dict(quantity="air-dry density", loading="-", layer="L1-L7 range", value="680-1020", unit="kg/m3", data_class="text_exact", uncertainty="range of pooled specimens", locator="Sec. 3.1"),
         dict(quantity="air-dry density per layer", loading="-", layer="L1-L7", value="NOT AVAILABLE", unit="kg/m3", data_class="figure_only_not_digitized", uncertainty="n/a", locator="Fig. 4a; image not accessible in this environment; text: density decreased then increased from BGL to BYL"),
         dict(quantity="bending MOE", loading="both", layer="L2-L6 figure values", value="NOT DIGITIZED", unit="GPa", data_class="figure_only_not_digitized", uncertainty="n/a", locator="Fig. 5f")]
for lay, v in zip(range(1, 8), [330.18, 267.28, 181.28, 139.92, 104.32, 85.68, 32.90]):
    rows.append(dict(quantity="tensile strength", loading="tension", layer=f"L{lay}", value=v, unit="MPa", data_class="text_exact", uncertainty="as printed", locator="Sec. 3.3 text (context only; not used)"))
rows.append(dict(quantity="tensile strength", loading="tension", layer="strip", value=148.39, unit="MPa", data_class="text_exact", uncertainty="as printed", locator="Sec. 3.3 text (context only)"))
for lay, v in zip(range(1, 8), [41.77, 42.22, 41.1, 41.16, 38.97, 34.63, 33.54]):
    rows.append(dict(quantity="relative crystallinity", loading="-", layer=f"L{lay}", value=v, unit="%", data_class="text_exact", uncertainty="Table 1 (SD in paper)", locator="Table 1 (context only)"))
for r in rows: r["source"] = SRC
ks = ["quantity", "loading", "layer", "value", "unit", "data_class", "uncertainty", "locator", "source"]
with open(os.path.join(OUT, "Jiang_2024_Extracted_Data.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, ks); w.writeheader(); w.writerows(rows)
# comparison table csv (primary scenario + envelope)
cmp_rows = []
for k in PCT:
    for i in range(7):
        envs = [model[n]["E_flex"][i] for n in SC]
        cmp_rows.append(dict(loading=k, layer=f"L{i+1}", E_exp_GPa=round(float(exp[k]["adjusted"][i]), 3), E_exp_unc_GPa=round(float(exp[k]["unc"][i]), 3),
            exp_class="text_exact" if i in (0, 6) else "derived_from_text", E_model_P1_GPa=round(float(model["P1"]["E_flex"][i]), 3),
            err_P1_pct=round(100 * (float(model["P1"]["E_flex"][i]) - float(exp[k]["adjusted"][i])) / float(exp[k]["adjusted"][i]), 1),
            E_model_min_GPa=round(float(min(envs)), 3), E_model_max_GPa=round(float(max(envs)), 3), rho_model_P1=round(float(model["P1"]["rho"][i]), 1), rho_exp="not available (Fig. 4a)"))
    cmp_rows.append(dict(loading=k, layer="strip", E_exp_GPa=E_STRIP[k], E_exp_unc_GPa=0.0, exp_class="text_exact", E_model_P1_GPa=round(model["P1"]["strip_flex"], 3),
        err_P1_pct=round(res["scenarios"]["P1"][k]["strip_err_pct"], 1), E_model_min_GPa=round(min(model[n]["strip_flex"] for n in SC), 3),
        E_model_max_GPa=round(max(model[n]["strip_flex"] for n in SC), 3), rho_model_P1=round(model["P1"]["strip_rho"], 1), rho_exp="770 (pooled mean)"))
with open(os.path.join(OUT, "Jiang_model_vs_experiment.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, list(cmp_rows[0].keys())); w.writeheader(); w.writerows(cmp_rows)
with open(os.path.join(OUT, "Jiang_error_statistics.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["scenario", "loading", "set", "MAE_GPa", "RMSE_GPa", "bias_GPa", "MAPE_pct", "mean_signed_pct", "strip_err_pct", "L1_L7_ratio_model", "L1_L7_ratio_meas"])
    for n in SC:
        for k in PCT:
            for st in ("all7", "endpoints_exact"):
                s = res["scenarios"][n][k][st]; w.writerow([n, k, st, *(round(s[x], 3) for x in ("MAE_GPa", "RMSE_GPa", "bias_GPa", "MAPE_pct", "mean_signed_pct")),
                    round(res["scenarios"][n][k]["strip_err_pct"], 1), round(res["scenarios"][n][k]["ratio_L1_L7_model"], 2), round(res["scenarios"][n][k]["ratio_L1_L7_meas"], 2)])
# ------------------------------------------------------------------ figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6)); L = np.arange(1, 8)
for k, c, mk_ in (("B_QB", "#1b6ca8", "o"), ("B_HB", "#c05a00", "s")):
    ax[0].errorbar(L, exp[k]["adjusted"], yerr=exp[k]["unc"], fmt=mk_ + "--", color=c, mfc="white", capsize=3, label=f"{k} experiment (L2-L6 derived from text)")
    ax[0].plot([1, 7], [E_L1[k], E_L7[k]], mk_, color=c, ms=8, mfc=c)
ax[0].fill_between(L, envE.min(0), envE.max(0), color="0.8", label="model envelope, 8 position scenarios")
ax[0].plot(L, model["P1"]["E_flex"], "k-", lw=2, label="model, primary scenario P1")
ax[0].set_xlabel("layer (L1 outer/green ... L7 inner/yellow)"); ax[0].set_ylabel("bending modulus (GPa)"); ax[0].set_title("(a) Layer modulus"); ax[0].legend(fontsize=7); ax[0].grid(alpha=.3)
for k, c, mk_ in (("B_QB", "#1b6ca8", "o"), ("B_HB", "#c05a00", "s")):
    ax[1].semilogy(L, exp[k]["adjusted"] / exp[k]["adjusted"][0], mk_ + "--", color=c, mfc="white", label=k + " exp")
for n, ls in (("P1", "-"), ("S8", ":"), ("S2", "--")):
    ax[1].semilogy(L, model[n]["E_flex"] / model[n]["E_flex"][0], "k" + ls, label=f"model {n}")
ax[1].set_xlabel("layer"); ax[1].set_ylabel("E / E(L1)"); ax[1].set_title("(b) Gradient shape (normalised)"); ax[1].legend(fontsize=7); ax[1].grid(alpha=.3, which="both")
w_ = 0.38
for j, (k, c) in enumerate((("B_QB", "#1b6ca8"), ("B_HB", "#c05a00"))):
    ax[2].bar(np.arange(6) + 2 + (j - .5) * w_ * .9, res["scenarios"]["P1"][k]["step_drop_meas_pct"], w_ * .9, color=c, alpha=.7, label=k + " exp")
ax[2].plot(np.arange(6) + 2, res["scenarios"]["P1"]["B_QB"]["step_drop_model_pct"], "ks-", label="model P1")
ax[2].set_xlabel("layer reached"); ax[2].set_ylabel("drop vs previous layer (%)"); ax[2].set_title("(c) Layer-to-layer stiffness drop"); ax[2].legend(fontsize=7); ax[2].grid(alpha=.3)
fig.suptitle("Jiang et al. 2024 (Materials 17:2069) vs unmodified model; filled markers = printed values, open = derived from printed step percentages; no figure data digitized", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "Fig_Jiang_radial_comparison.png"), dpi=200); fig.savefig(os.path.join(FIG, "Fig_Jiang_radial_comparison.pdf"))
print(json.dumps({"recon": res["reconstruction"], "P1": res["scenarios"]["P1"], "env": res["envelope_stats"], "density": res["density"], "diag": res["diagnostics"]}, indent=1)[:9000])
