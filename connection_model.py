"""
connection_model.py -- revised connection model (Eqs. 9r-10r) with a frozen calibration / test split.

PURPOSE
  The original splitting index (Eq. 9) underpredicted all 72 tested connections by a factor of 3-10.
  This module implements a revised model, calibrates it on a declared subset of the data of Tang et al.
  (2019), and evaluates it on data that were not used for calibration.

MODEL (all forces in N, lengths in mm, stresses in MPa; rho in kg/m3)
  Limit state S, end shear-out / splitting (parallel to grain, load towards the end of the member):
      F_S  = 2 f_v b e                                   (Eq. 9r)   two shear planes of length e, thickness b
  Limit state B, bearing (embedment) of the bamboo under the bolt, double shear with thick steel plates:
      f_h  = k_h rho (d/8)^(-alpha)                      (Eq. 10r)   embedment strength
      F_B  = n_ef f_h b d
  Optional Johansen bolt-yield limit (EN 1995-1-1 Eq. 8.13 h), used for the truss joint where the bolt grade is known:
      F_Y  = n_ef * 2 * 2.3 sqrt(M_y f_h d),  M_y = 0.3 f_u d^2.6
  Capacity: F = min(F_S, F_B[, F_Y]);   n_ef = min(n, n^0.9 (a1/13d)^0.25)  (EN 1995-1-1 Eq. 8.34, no calibration).
  Calibrated parameters: f_v, k_h, alpha (three).  Everything else is fixed by mechanics or taken from EN 1995-1-1.

DATA PARTITION (declared BEFORE any fit; groups, never single replicates, are split, so replicates cannot leak)
  Tang et al. (2019) single bolt, Table 7, 14 groups:
      calibration  C : groups 1, 2, 4, 5, 7, 9, 11, 12, 14   (27 specimens)
      hold-out     H : groups 3, 6, 8, 10, 13                (15 specimens)  -> never used in the fit
      The hold-out groups interpolate in e (3, 6), plateau (8), extrapolate in thickness (10: b = 20 mm,
      the only group with b != 30 mm) and interpolate in bolt diameter (13).
  Tang et al. (2019) two bolts, Table 10, groups 15-21 (21 specimens)  X : configuration extrapolation, no parameter fitted
  Wang et al. (2022), 9 group means: external programme, different material batch and loading direction (perpendicular to grain)
      (i)  E : transfer of the Tang parameters (no fitting)
      (ii) Wc/Wt : internal split of the Wang programme: thickness series fitted (Wc), edge-distance series tested (Wt)
  Additionally: leave-one-group-out cross validation (LOGO) over the 14 single-bolt groups.

HONEST LIMITS OF THIS PARTITION (also stated in the manuscript)
  * The model structure (minimum of a shear-out and a bearing limit state) was chosen from the failure modes reported for
    the complete Tang data set in the earlier validation; the hold-out therefore tests parameter generalisation, not
    structure selection.  Wang et al. (2022) trends were also known to the authors before this revision, but no parameter was
    tuned on the Wang specimens except in the explicitly labelled internal split Wc/Wt.
  * H and X come from the same test programme (same laboratory, material batch, specimen type) as C.  Only E is external.
  * The calibration material has one density (617 kg/m3); the density scaling of f_h is an assumption, not a result.
Usage: python connection_model.py   -> results/connection_*.csv/json, data/connection_params.json
"""
import csv, hashlib, json, math, os
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data"); RES = os.path.join(HERE, "results")
os.makedirs(RES, exist_ok=True)

RHO_TANG = 617.0         # kg/m3, Tang et al. (2019) Sect. 2
D_REF = 8.0              # mm
SPLIT_SINGLE = {"C": [1, 2, 4, 5, 7, 9, 11, 12, 14], "H": [3, 6, 8, 10, 13]}   # FROZEN
WANG_CAL = ["ZCBSBT30", "ZCBSBT40", "ZCBSBS", "ZCBSBT60", "ZCBSBT70"]          # thickness series (e = 48 mm)
WANG_TEST = ["ZCBSBE2D", "ZCBSBE3D", "ZCBSBE5D", "ZCBSBE6D"]                    # edge-distance series (b = 50 mm)
BOOT_B, BOOT_SEED = 2000, 20261220

# ------------------------------------------------------------------------------------------ model
def n_ef(n, a1, d):
    return 1.0 if n == 1 else min(float(n), n ** 0.9 * (a1 / (13.0 * d)) ** 0.25)

def f_h_rev(rho, d, k_h, alpha):                       # MPa
    return k_h * rho * (d / D_REF) ** (-alpha)

def capacities(par, b, e, d, rho, n=1, a1=None, fu=None):
    """Returns dict of limit-state capacities in N and the governing one (revised model)."""
    nef = n_ef(n, a1, d)
    fh = f_h_rev(rho, d, par["k_h"], par["alpha"])
    FS = nef * 2.0 * par["f_v"] * b * e
    FB = nef * fh * b * d
    out = {"F_S": FS, "F_B": FB, "f_h": fh, "n_ef": nef}
    F = min(FS, FB); gov = "S" if FS < FB else "B"
    if fu is not None:
        My = 0.3 * fu * d ** 2.6
        FY = nef * 2.0 * 2.3 * math.sqrt(My * fh * d)
        out["F_Y"] = FY
        if FY < F: F, gov = FY, "Y"
    out["F"] = F; out["gov"] = gov
    return out

def capacity_wang(f_s, b, e):                          # perpendicular-to-grain splitting branch, one parameter
    return f_s * b * e

# ------------------------------------------------------------------------------------------ data
def load_single():
    rows = []
    for r in csv.DictReader(open(os.path.join(DATA, "tang2019_single_bolt.csv"))):
        g = int(r["group"])
        rows.append(dict(source="Tang 2019", specimen=f'{r["name"]}-{r["rep"]}', group=g, config="single bolt",
                         d=float(r["d_mm"]), b=float(r["b_mm"]), e=float(r["e_mm"]), a1=None, n=1, meas=float(r["capacity_kN"]),
                         obs_code=r["mode_code"], obs_mode={"I": "shear-out", "II": "longitudinal splitting", "III": "crushing + splitting"}[r["mode_code"]],
                         set="C" if g in SPLIT_SINGLE["C"] else "H"))
    return rows

def load_double():
    rows = []
    for r in csv.DictReader(open(os.path.join(DATA, "tang2019_two_bolt.csv"))):
        rows.append(dict(source="Tang 2019", specimen=f'{r["name"]}-{r["rep"]}', group=int(r["group"]), config="two bolts, one row",
                         d=float(r["d_mm"]), b=float(r["b_mm"]), e=float(r["e_mm"]), a1=float(r["a1_mm"]), n=2,
                         meas=float(r["capacity_kN"]), obs_code="", obs_mode=r["observed_mode_text"], set="X"))
    return rows

def load_wang():
    rows = []
    for r in csv.DictReader(open(os.path.join(DATA, "wang2022_groups.csv"))):
        rows.append(dict(source="Wang 2022 (group mean, n=5)", specimen=r["group"], group=r["group"], config="single bolt, perpendicular to grain",
                         d=12.0, b=float(r["b_mm"]), e=float(r["e_mm"]), a1=None, n=1, meas=float(r["group_mean_kN"]),
                         obs_code="", obs_mode=r["observed_mode_text"],
                         set="E"))
    return rows

def data_hashes():
    h = {}
    for f in sorted(os.listdir(DATA)):
        if f.endswith(".csv"): h[f] = hashlib.sha256(open(os.path.join(DATA, f), "rb").read()).hexdigest()[:16]
    h["split_single"] = hashlib.sha256(json.dumps(SPLIT_SINGLE, sort_keys=True).encode()).hexdigest()[:16]
    return h

# ------------------------------------------------------------------------------------------ original model (Eqs. 9-10, unchanged)
def original_pred(row, ft90=3.0, ks=0.8, fu=800.0, rho=RHO_TANG):
    """Eq. (9) and Eq. (10) exactly as in the submitted manuscript; returns kN and governing label."""
    if row["source"].startswith("Wang"):
        FS = ks * 3.62 * row["b"] * row["e"]
        return FS / 1e3, "Eq. 9", FS / 1e3, None
    d, b = row["d"], row["b"]
    FS = ks * ft90 * b * row["e"]
    fh = 0.082 * (1 - 0.01 * d) * rho; My = 0.3 * fu * d ** 2.6
    Fv = min(0.5 * fh * b * d, 2.3 * math.sqrt(My * fh * d))
    nef = 1.0 if row["n"] == 1 else min(row["n"], row["n"] ** 0.9 * (row["a1"] / (13 * d)) ** 0.25)
    FE = 2 * nef * Fv
    return min(FS, FE) / 1e3, ("Eq. 9" if FS < FE else "Eq. 10"), FS / 1e3, FE / 1e3

# ------------------------------------------------------------------------------------------ fitting
def _pred_arrays(par, rows, rho=RHO_TANG):
    return np.array([capacities(par, r["b"], r["e"], r["d"], rho)["F"] / 1e3 for r in rows])

def fit_single(rows, rho=RHO_TANG, starts=None):
    """Least squares on log(pred/meas) over the specimens passed in (calibration rows only)."""
    meas = np.array([r["meas"] for r in rows])
    def loss(p):
        if p[0] <= 0 or p[1] <= 0 or p[2] < -0.5 or p[2] > 2.0: return 1e9
        par = dict(f_v=p[0], k_h=p[1], alpha=p[2])
        return float(np.sum(np.log(_pred_arrays(par, rows, rho) / meas) ** 2))
    starts = starts or [(fv, kh, a) for fv in (6, 10, 14) for kh in (0.12, 0.18, 0.25) for a in (0.1, 0.5, 1.0)]
    best = None
    for s in starts:
        r = minimize(loss, s, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-13, maxiter=8000))
        if best is None or r.fun < best.fun: best = r
    return dict(f_v=float(best.x[0]), k_h=float(best.x[1]), alpha=float(best.x[2])), float(best.fun)

def fit_wang(rows):
    meas = np.array([r["meas"] for r in rows]); be = np.array([r["b"] * r["e"] for r in rows])
    # one-parameter log-least-squares: ln f = mean(ln(meas/(b e)))
    return float(np.exp(np.mean(np.log(meas * 1e3 / be))))

# ------------------------------------------------------------------------------------------ statistics
def stats(meas, pred):
    meas, pred = np.asarray(meas, float), np.asarray(pred, float)
    pct = 100 * (pred - meas) / meas; err = pred - meas
    ss_res = np.sum((meas - pred) ** 2); ss_tot = np.sum((meas - meas.mean()) ** 2)
    return dict(n=int(len(meas)), mean_pct=float(pct.mean()), mape=float(np.abs(pct).mean()), max_abs_pct=float(np.abs(pct).max()),
                min_pct=float(pct.min()), max_pct=float(pct.max()), mae_kN=float(np.abs(err).mean()), rmse_kN=float(np.sqrt((err ** 2).mean())),
                gm_ratio=float(np.exp(np.mean(np.log(pred / meas)))), cov_ratio=float(np.std(pred / meas) / np.mean(pred / meas)),
                within20=int(np.sum(np.abs(pct) <= 20)), within30=int(np.sum(np.abs(pct) <= 30)),
                unconservative=int(np.sum(pred > meas)), unconservative_gt20=int(np.sum(pct > 20)),
                r2_1to1=float(1 - ss_res / ss_tot) if ss_tot > 0 else float("nan"))

def mode_agreement(pred_family, row):
    """pred_family: 'S' (shear-out/splitting), 'B' (bearing/crushing), 'Y' (bolt yield, counted with B).
    Same convention as the original Table V2: combined crushing + splitting counts as partial for a splitting prediction."""
    fam = "B" if pred_family in ("B", "Y") else "S"
    if row["source"].startswith("Tang") and row["config"] == "single bolt":
        c = row["obs_code"]
        return {"S": {"I": "match", "II": "match", "III": "partial"}, "B": {"I": "mismatch", "II": "mismatch", "III": "match"}}[fam][c]
    txt = row["obs_mode"].lower()
    if row["config"].startswith("two"):
        if fam == "S": return "match" if txt.startswith(("shear-out", "splitting between bolts and")) else "partial"
        return "mismatch" if txt.startswith(("shear-out", "splitting between bolts and")) else "partial"
    # Wang
    obs = "B" if txt.startswith("bearing") else "S"
    return "match" if obs == fam else "mismatch"

def orig_family(label): return "S" if label == "Eq. 9" else "B"

# ------------------------------------------------------------------------------------------ main
def main():
    single, double, wang = load_single(), load_double(), load_wang()
    cal = [r for r in single if r["set"] == "C"]; hold = [r for r in single if r["set"] == "H"]
    assert len(cal) == 27 and len(hold) == 15 and len(double) == 21 and len(wang) == 9
    assert not ({r["group"] for r in cal} & {r["group"] for r in hold}), "leakage: a group is in both sets"
    out = {"data_hashes": data_hashes(), "split_single": SPLIT_SINGLE}

    # ---- calibration on C only
    par, fun = fit_single(cal)
    out["parameters"] = par
    out["calibration_rmse_log"] = math.sqrt(fun / len(cal))
    # group bootstrap of the calibration groups -> parameter intervals
    rng = np.random.default_rng(BOOT_SEED)
    groups = SPLIT_SINGLE["C"]; bypg = {g: [r for r in cal if r["group"] == g] for g in groups}
    boots = []
    for _ in range(BOOT_B):
        pick = rng.choice(groups, size=len(groups), replace=True)
        rows = [r for g in pick for r in bypg[g]]
        p, _f = fit_single(rows, starts=[(par["f_v"], par["k_h"], par["alpha"]), (par["f_v"] * 0.8, par["k_h"] * 1.2, par["alpha"] + 0.2)])
        boots.append([p["f_v"], p["k_h"], p["alpha"]])
    boots = np.array(boots)
    out["parameter_ci90"] = {k: [float(np.percentile(boots[:, i], 5)), float(np.percentile(boots[:, i], 95))] for i, k in enumerate(("f_v", "k_h", "alpha"))}
    out["f_h_at_d8_617_MPa"] = f_h_rev(RHO_TANG, 8.0, par["k_h"], par["alpha"])
    json.dump(dict(parameters=par, rho_calibration=RHO_TANG, d_ref=D_REF, split=SPLIT_SINGLE, data_hashes=out["data_hashes"],
                   note="calibrated on Tang et al. (2019) single-bolt groups 1,2,4,5,7,9,11,12,14 only"),
              open(os.path.join(DATA, "connection_params.json"), "w"), indent=1)

    # ---- predictions for every row (original and revised)
    allrows = []
    wang_f_transfer = par["f_v"] * 2.0                     # Tang parameter transferred: F = 2 f_v b e
    f_s_wang = fit_wang([r for r in wang if r["group"] in WANG_CAL])
    out["wang_internal_f_s_MPa"] = f_s_wang; out["wang_transfer_f_MPa"] = wang_f_transfer
    for r in single + double + wang:
        o_pred, o_gov, o_FS, o_FE = original_pred(r)
        rr = dict(r)
        rr.update(orig_pred=o_pred, orig_gov=o_gov, orig_err_pct=100 * (o_pred - r["meas"]) / r["meas"])
        rr["orig_agree"] = mode_agreement(orig_family(o_gov), r) if not r["source"].startswith("Wang") else mode_agreement("S", r)
        if r["source"].startswith("Wang"):
            Fp = capacity_wang(wang_f_transfer, r["b"], r["e"]) / 1e3
            rr.update(rev_pred=Fp, rev_gov="S", F_S=Fp, F_B=float("nan"))
            Fi = capacity_wang(f_s_wang, r["b"], r["e"]) / 1e3
            rr["rev_pred_internal"] = Fi
            rr["set_internal"] = "Wc" if r["group"] in WANG_CAL else "Wt"
        else:
            c = capacities(par, r["b"], r["e"], r["d"], RHO_TANG, r["n"], r["a1"])
            rr.update(rev_pred=c["F"] / 1e3, rev_gov=c["gov"], F_S=c["F_S"] / 1e3, F_B=c["F_B"] / 1e3)
        rr["rev_err_pct"] = 100 * (rr["rev_pred"] - r["meas"]) / r["meas"]
        rr["rev_agree"] = mode_agreement(rr["rev_gov"], r)
        allrows.append(rr)

    # ---- statistics per set
    def sel(**kw): return [r for r in allrows if all(r.get(k) == v for k, v in kw.items())]
    sets = {"C": sel(set="C"), "H": sel(set="H"), "X": sel(set="X"), "E": sel(set="E")}
    out["stats"] = {}
    for k, rows in sets.items():
        out["stats"][k] = dict(revised=stats([r["meas"] for r in rows], [r["rev_pred"] for r in rows]),
                               original=stats([r["meas"] for r in rows], [r["orig_pred"] for r in rows]),
                               n_groups=len({r["group"] for r in rows}))
        for key in ("orig_agree", "rev_agree"):
            out["stats"][k][key] = {a: sum(1 for r in rows if r[key] == a) for a in ("match", "partial", "mismatch")}
    # Wang internal split
    wc = [r for r in allrows if r.get("set_internal") == "Wc"]; wt = [r for r in allrows if r.get("set_internal") == "Wt"]
    out["stats"]["Wc_in_sample"] = stats([r["meas"] for r in wc], [r["rev_pred_internal"] for r in wc])
    out["stats"]["Wt_internal_test"] = stats([r["meas"] for r in wt], [r["rev_pred_internal"] for r in wt])
    out["stats"]["Wt_original"] = stats([r["meas"] for r in wt], [r["orig_pred"] for r in wt])
    out["stats"]["Wt_transfer"] = stats([r["meas"] for r in wt], [r["rev_pred"] for r in wt])
    # Wang internal-split mode agreement
    out["wang_internal_agree"] = {a: sum(1 for r in wt if mode_agreement("S", r) == a) for a in ("match", "partial", "mismatch")}
    # per-group tables
    gt = []
    for g in sorted({r["group"] for r in single + double}):
        rows = [r for r in allrows if r["group"] == g and r["source"] == "Tang 2019"]
        if g in {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14} and rows[0]["config"] != "single bolt": continue
        gt.append(dict(group=g, config=rows[0]["config"], set=rows[0]["set"], d=rows[0]["d"], b=rows[0]["b"], e=rows[0]["e"], a1=rows[0]["a1"],
                       meas_mean=float(np.mean([r["meas"] for r in rows])), orig_pred=rows[0]["orig_pred"], rev_pred=rows[0]["rev_pred"],
                       rev_gov=rows[0]["rev_gov"], F_S=rows[0]["F_S"], F_B=rows[0]["F_B"],
                       orig_err_pct=100 * (rows[0]["orig_pred"] / np.mean([r["meas"] for r in rows]) - 1),
                       rev_err_pct=100 * (rows[0]["rev_pred"] / np.mean([r["meas"] for r in rows]) - 1)))
    out["group_table"] = gt
    # group-level stats (replicates are not independent): hold-out and all
    def gstats(setname):
        rows = [g for g in gt if g["set"] == setname]
        return dict(revised=stats([g["meas_mean"] for g in rows], [g["rev_pred"] for g in rows]),
                    original=stats([g["meas_mean"] for g in rows], [g["orig_pred"] for g in rows]))
    out["group_stats"] = {k: gstats(k) for k in ("C", "H", "X")}

    # ---- leave-one-group-out cross validation over the 14 single-bolt groups
    logo = []
    for g in range(1, 15):
        train = [r for r in single if r["group"] != g]; test = [r for r in single if r["group"] == g]
        p, _f = fit_single(train, starts=[(par["f_v"], par["k_h"], par["alpha"]), (8, 0.15, 0.3), (12, 0.2, 0.6)])
        for r in test:
            logo.append(dict(group=g, specimen=r["specimen"], meas=r["meas"], pred=capacities(p, r["b"], r["e"], r["d"], RHO_TANG)["F"] / 1e3, **{"p_" + k: v for k, v in p.items()}))
    out["logo"] = stats([r["meas"] for r in logo], [r["pred"] for r in logo])
    out["logo_params_range"] = {k: [min(r["p_" + k] for r in logo), max(r["p_" + k] for r in logo)] for k in ("f_v", "k_h", "alpha")}
    out["logo_by_group"] = {g: float(np.mean([100 * (r["pred"] - r["meas"]) / r["meas"] for r in logo if r["group"] == g])) for g in range(1, 15)}

    # ---- sensitivity (reported, not used for tuning)
    sens = {}
    for fu in (400.0, 800.0, 1000.0):
        pr = [capacities(par, r["b"], r["e"], r["d"], RHO_TANG, r["n"], r["a1"], fu=fu) for r in single + double]
        sens[f"bolt_yield_cap_fu={fu:.0f}"] = dict(n_governed_by_bolt_yield=int(sum(1 for c in pr if c["gov"] == "Y")),
                                                     mean_pct_all_tang=float(np.mean([100 * (c["F"] / 1e3 - r["meas"]) / r["meas"] for c, r in zip(pr, single + double)])))
    # alpha fixed to EC5 form (1-0.01 d)/(1-0.08) is not a power law; report alpha = 0 variant fitted on C
    sens["note"] = "bolt-yield limit switched on with an assumed f_u; Tang's bolt grade is not known to the authors"
    out["sensitivity"] = sens

    # ---- trends of the revised model vs measured (hold-out + all Tang single bolt, group means)
    trends = {}
    def gm(sel_fn, key):
        rows = [g for g in gt if sel_fn(g)]
        return rows
    e_series = [g for g in gt if g["config"] == "single bolt" and g["d"] == 8 and g["b"] == 30]
    trends["end_distance_30_to_100"] = dict(meas_rise_pct=100 * (e_series[-1]["meas_mean"] / e_series[0]["meas_mean"] - 1), orig_rise_pct=100 * (e_series[-1]["orig_pred"] / e_series[0]["orig_pred"] - 1), rev_rise_pct=100 * (e_series[-1]["rev_pred"] / e_series[0]["rev_pred"] - 1))
    d_series = [g for g in gt if g["config"] == "single bolt" and g["e"] == 100 and g["b"] == 30]
    trends["diameter_8_to_16"] = dict(meas_rise_pct=100 * (d_series[-1]["meas_mean"] / d_series[0]["meas_mean"] - 1), orig_rise_pct=100 * (d_series[-1]["orig_pred"] / d_series[0]["orig_pred"] - 1), rev_rise_pct=100 * (d_series[-1]["rev_pred"] / d_series[0]["rev_pred"] - 1))
    g8 = [g for g in gt if g["group"] == 8][0]; g10 = [g for g in gt if g["group"] == 10][0]
    trends["thickness_20_to_30_e80"] = dict(meas_rise_pct=100 * (g8["meas_mean"] / g10["meas_mean"] - 1), orig_rise_pct=100 * (g8["orig_pred"] / g10["orig_pred"] - 1), rev_rise_pct=100 * (g8["rev_pred"] / g10["rev_pred"] - 1))
    sp = [g for g in gt if g["config"].startswith("two")]
    trends["spacing_28_to_80"] = dict(meas_rise_pct=100 * (sp[-1]["meas_mean"] / sp[0]["meas_mean"] - 1), orig_rise_pct=100 * (sp[-1]["orig_pred"] / sp[0]["orig_pred"] - 1), rev_rise_pct=100 * (sp[-1]["rev_pred"] / sp[0]["rev_pred"] - 1))
    out["trends"] = trends
    # transition end distance of the revised model at d = 8, b = 30 (S = B)
    c8 = capacities(par, 30.0, 100.0, 8.0, RHO_TANG)
    out["transition_e_mm_d8"] = c8["F_B"] / (2 * par["f_v"] * 30.0); out["transition_e_over_d"] = out["transition_e_mm_d8"] / 8.0

    # ---- write csv
    cols = ["source", "specimen", "group", "set", "config", "d", "b", "e", "a1", "meas", "orig_pred", "orig_err_pct", "orig_gov", "F_S", "F_B", "rev_pred", "rev_err_pct", "rev_gov", "obs_mode", "orig_agree", "rev_agree", "rev_pred_internal", "set_internal"]
    with open(os.path.join(RES, "connections_V2r.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore", restval=""); w.writeheader(); w.writerows(allrows)
    json.dump(out, open(os.path.join(RES, "connection_validation.json"), "w"), indent=1, default=float)
    return out

if __name__ == "__main__":
    o = main()
    p = o["parameters"]
    print("parameters (calibration groups only):", {k: round(v, 4) for k, v in p.items()}, " f_h(d=8, 617) =", round(o["f_h_at_d8_617_MPa"], 1), "MPa")
    print("90% group-bootstrap CI:", {k: [round(x, 3) for x in v] for k, v in o["parameter_ci90"].items()})
    for k in ("C", "H", "X", "E"):
        s = o["stats"][k]
        print(k, "n", s["revised"]["n"], "revised: mean%", round(s["revised"]["mean_pct"], 1), "MAPE", round(s["revised"]["mape"], 1), "| original: mean%", round(s["original"]["mean_pct"], 1), "MAPE", round(s["original"]["mape"], 1))
    print("LOGO", {k: round(v, 2) if isinstance(v, float) else v for k, v in o["logo"].items() if k in ("n", "mean_pct", "mape", "max_abs_pct")})
