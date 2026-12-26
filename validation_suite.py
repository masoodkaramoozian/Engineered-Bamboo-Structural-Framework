"""
validation_suite.py -- member-level and material-level validation of the framework against
published experimental results.  Runs against the UNMODIFIED supplied ebframework.py.

Experimental data transcribed (nothing estimated, nothing digitised from figures):
  Chen et al. (2019)  Fire Saf. J. 106:52-60          Tables 1-3   (3-sided ISO 834, 7 beams)
  Xu M. et al. (2020) BioResources 15(1):1445-62       Tables 3-5   (1-sided ISO 834, 12 specimens)
  Tang G. et al. (2019) Structures 20:324-339          Tables 2,4,5,7,10 (bolted laminated bamboo-steel)
       [listed in the manuscript reference list as "Yin et al. 2019"; first author is G. Tang]
  Wang S. et al. (2022) Constr. Build. Mater. 345:128302 Tables 1,2,3,4,5 (perpendicular-to-grain bolts)
  Dixon & Gibson (2014) J. R. Soc. Interface 11:20140321 (values stated in the text)
  Jiang T. et al. (2024) Materials 17(9):2069          (values stated in the text)
Error convention: error = predicted - measured ; percent error = error / measured.
Usage:  python validation_suite.py   -> writes ./results/*.csv and results/validation_results.json
"""
import csv, json, math, os, statistics as st
import numpy as np
import ebframework as fw

I = fw.INPUTS
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"); os.makedirs(OUT, exist_ok=True)

def stats(pairs):
    ae = [p - m for m, p in pairs]; pe = [100 * (p - m) / m for m, p in pairs]
    return dict(n=len(pairs), mean_err=st.mean(ae), mae=st.mean(abs(x) for x in ae),
                max_err=max(ae, key=abs), mean_pct=st.mean(pe), mape=st.mean(abs(x) for x in pe),
                max_pct=max(pe, key=abs), min_pct=min(pe), max_pct_signed=max(pe))

def write(name, rows):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        keys = []
        for r in rows:
            for k in r:
                if k not in keys: keys.append(k)
        w = csv.DictWriter(f, fieldnames=keys, restval=""); w.writeheader(); w.writerows(rows)

RES = {}
# =============================================================================================
# A1. Fire -- Xu et al. (2020): 12 one-sided specimens, laminated bamboo, mean density 609 kg/m3
#     NOTE: Eq.(12) was constructed from this dataset's 0.98 mm/min, so this is an in-sample check.
# =============================================================================================
XU2020 = [("F20-1",20,19.0),("F20-2",20,19.0),("F40-1",40,40.0),("F40-2",40,36.0),("F60-1",60,58.8),("F60-2",60,64.8),
          ("E20-1",20,19.0),("E20-2",20,20.2),("E40-1",40,37.2),("E40-2",40,34.8),("E60-1",60,61.2),("E60-2",60,64.8)]
b609 = fw.beta_of_rho(609.0)[0]
rows = []
for sid, t, x in XU2020:
    rows.append(dict(specimen=sid, t_min=t, rho_mean=609, measured_mm=x, predicted_mm=b609 * t,
                     error_mm=b609 * t - x, pct_error=100 * (b609 * t - x) / x))
write("fire_xu2020.csv", rows)
RES["fire_xu2020"] = stats([(r["measured_mm"], r["predicted_mm"]) for r in rows])
RES["fire_xu2020"]["beta609"] = b609

# =============================================================================================
# A2. Fire -- Chen et al. (2019): 7 beams (3-sided).  Equations (11),(12) and the 3-sided residual
#     moment ratio of Section 3.6 applied unchanged; capacity = ratio x measured control capacity.
# =============================================================================================
RHO = {"L": 663.0, "S": 984.0}                   # Chen Table 1 (material means)
CONTROL = {"L": 190.0, "S": 68.1}; CONTROL_B = {"L": 100.0, "S": 100.0}
CH = [  # id, mat, b0, h0, t_furnace, t_equiv, b_res, h_res, betaD_eq, Pult, Papplied, t_fail
 ("LGBA-1","L",100,225,10,15, 84,213,0.89,100.3,None,None),
 ("LGBA-2","L",100,225,25,30, 56,194,0.98, 43.3,None,None),
 ("LGB-3", "L", 98,223,None,27, 63,199,0.82,None,66.5,22),
 ("LGB-4", "L", 98,222,None,15, 83,212,0.95,None,95.0,10),
 ("SGBA-1","S",100,140,10,15, 94,128,0.61, 45.5,None,None),
 ("SGBA-2","S",100,140,25,30, 70,117,0.83, 16.4,None,None),
 ("SGBA-3","S", 70,140,10,15, 54,130,0.67, 22.5,None,None)]
def d_ef(beta, t): return beta * t + min(t / 20.0, 1.0) * I["d0"]
def ratio3(b, h, beta, t):
    de = d_ef(beta, t); return max(b - 2 * de, 0) * max(h - de, 0) ** 2 / (b * h * h)
def t_at(b, h, beta, target):
    lo, hi = 0.0, 300.0
    for _ in range(80):
        m = 0.5 * (lo + hi)
        if ratio3(b, h, beta, m) > target: lo = m
        else: hi = m
    return 0.5 * (lo + hi)
rows = []
for (sid, mat, b, h, tf, te, bc, dc, bd, Pu, Pa, tfail) in CH:
    beta = fw.beta_of_rho(RHO[mat])[0]
    r = dict(specimen=sid, material=mat, b_mm=b, h_mm=h, rho=RHO[mat], t_equiv=te, beta_model=beta,
             depth_meas_equiv=bd * te, depth_meas_actual=h - dc, depth_pred=beta * te)
    r["depth_err"] = r["depth_pred"] - r["depth_meas_equiv"]; r["depth_pct"] = 100 * r["depth_err"] / r["depth_meas_equiv"]
    R = ratio3(b, h, beta, te); r["R_pred"] = R
    if Pu is not None:
        ctrl = CONTROL[mat] * b / CONTROL_B[mat]; r.update(P_ctrl=ctrl, P_meas=Pu, P_pred=R * ctrl,
                    P_err=R * ctrl - Pu, P_pct=100 * (R * ctrl - Pu) / Pu)
    if tfail is not None:
        tp = t_at(b, h, beta, Pa / CONTROL[mat]); r.update(load_ratio=Pa / CONTROL[mat], t_meas=tfail, t_pred=tp,
                    t_err=tp - tfail, t_pct=100 * (tp - tfail) / tfail)
    rows.append(r)
write("fire_chen2019.csv", rows)
RES["fire_chen_depth"] = stats([(r["depth_meas_equiv"], r["depth_pred"]) for r in rows])
RES["fire_chen_depth_LB"] = stats([(r["depth_meas_equiv"], r["depth_pred"]) for r in rows if r["material"] == "L"])
RES["fire_chen_depth_SB"] = stats([(r["depth_meas_equiv"], r["depth_pred"]) for r in rows if r["material"] == "S"])
RES["fire_chen_load"] = stats([(r["P_meas"], r["P_pred"]) for r in rows if "P_meas" in r])
RES["fire_chen_time"] = stats([(r["t_meas"], r["t_pred"]) for r in rows if "t_meas" in r])

# =============================================================================================
# B. Connections -- Eq.(9) and Eq.(10), unchanged
# =============================================================================================
def F_split(ft90, b, e, ks=I["ks"]): return ks * ft90 * b * e                       # Eq. 9
def F_embed(rho, b, d, n=1, a1=None, fu=I["bolt_fu"]):                              # Eq. 10 (double shear, thick outer plates)
    fh = fw.f_h0(rho, d); My = 0.3 * fu * d ** 2.6
    Fv = min(0.5 * fh * b * d, 2.3 * math.sqrt(My * fh * d))
    nef = 1.0 if n == 1 else min(n, n ** 0.9 * (a1 / (13 * d)) ** 0.25)
    return 2 * nef * Fv, fh, Fv
# --- regression test: the generalised functions reproduce ebframework.connection for the truss joint
c = fw.connection("PSB", 100.0, model="original")   # original Eqs. 9-10 preserved for the V2 table
fs = F_split(I["PSB"]["ft90"], 100.0, 7 * 12.0); fe, _, _ = F_embed(I["PSB"]["rho"], 100.0, 12.0, n=2, a1=7 * 12.0)
assert abs(fs - c["F_split"]) < 1e-6 and abs(fe - c["F_emb"]) < 1e-3, (fs, c["F_split"], fe, c["F_emb"])
RES["regression_test"] = dict(F_split=fs, F_emb=fe, code_F_split=c["F_split"], code_F_emb=c["F_emb"], passed=True)

# --- Tang et al. (2019), Table 7 (single bolt) -----------------------------------------------
RHO_T = 0.617e3   # kg/m3 (Sect. 2)
FT90_DEFAULT = I["GLB"]["ft90"]
TANG1 = [  # group, name, e, d, b, [(capacity, mode)] x3
 (1,"DJ30",30,8,30,[(19.38,"II"),(16.70,"I"),(17.60,"I")]),
 (2,"DJ34",34,8,30,[(22.00,"II"),(17.87,"I"),(23.88,"II")]),
 (3,"DJ38",38,8,30,[(26.00,"II"),(22.00,"II"),(25.57,"II")]),
 (4,"DJ40",40,8,30,[(23.42,"II"),(26.60,"II"),(27.23,"II")]),
 (5,"DJ44",44,8,30,[(24.96,"II"),(25.09,"III"),(27.41,"III")]),
 (6,"DJ46",46,8,30,[(23.65,"II"),(27.71,"III"),(26.41,"III")]),
 (7,"DJ50",50,8,30,[(25.80,"III"),(26.79,"III"),(26.79,"III")]),
 (8,"DJ80",80,8,30,[(24.08,"III"),(27.84,"III"),(29.08,"III")]),
 (9,"DJ100",100,8,30,[(26.88,"III"),(30.00,"III"),(27.60,"III")]),
 (10,"DJ80-B20",80,8,20,[(23.46,"III"),(23.03,"III"),(21.33,"III")]),
 (11,"DJ100-M10",100,10,30,[(29.18,"III"),(29.92,"III"),(29.49,"III")]),
 (12,"DJ100-M12",100,12,30,[(34.42,"III"),(34.38,"III"),(34.15,"III")]),
 (13,"DJ100-M14",100,14,30,[(35.60,"III"),(36.62,"III"),(34.99,"III")]),
 (14,"DJ100-M16",100,16,30,[(38.52,"III"),(42.08,"III"),(40.52,"III")])]
MODE_NAME = {"I": "shear-out", "II": "longitudinal splitting", "III": "crushing + splitting"}
def mode_match(pred_family, obs):
    if pred_family == "splitting/shear-out": return {"I": "match", "II": "match", "III": "partial"}[obs]
    return {"I": "mismatch", "II": "mismatch", "III": "match"}[obs]
rows = []
for g, name, e, d, b, specs in TANG1:
    fs = F_split(FT90_DEFAULT, b, e); fe, fh, Fv = F_embed(RHO_T, b, d, n=1)
    pred = min(fs, fe); fam = "splitting/shear-out" if fs < fe else "embedment/crushing"
    for k, (cap, md) in enumerate(specs, 1):
        rows.append(dict(source="Tang 2019", specimen=f"{name}-{k}", group=g, config="single bolt", d_mm=d, b_mm=b, e_mm=e,
                         a1_mm="", F_split_kN=fs/1e3, F_emb_kN=fe/1e3, pred_kN=pred/1e3, meas_kN=cap,
                         err_kN=pred/1e3 - cap, pct_err=100 * (pred/1e3 - cap) / cap, gov_eq="Eq. 9" if fs < fe else "Eq. 10",
                         pred_mode=fam, obs_mode=MODE_NAME[md], mode_agreement=mode_match(fam, md)))
# --- Tang et al. (2019), Table 10 groups 15-21 (single row, two bolts, e = 80 mm, d = 8, b = 30)
TANG2 = [(15,"ZJ28",28,[35.96,35.35,39.79],"shear-out between bolts"),(16,"ZJ32",32,[35.92,37.81,41.95],"shear-out between bolts"),
         (17,"ZJ36",36,[42.61,37.50,42.69],"shear-out between bolts"),(18,"ZJ40",40,[47.18,42.34,43.92],"splitting between bolts + some crushing"),
         (19,"ZJ44",44,[48.37,41.33,43.35],"splitting between bolts + some crushing"),(20,"ZJ60",60,[42.52,41.99,47.18],"splitting between bolts and at edge end"),
         (21,"ZJ80",80,[47.71,50.52,44.45],"splitting between bolts and at edge end")]
for g, name, a1, caps, mode in TANG2:
    fs = F_split(FT90_DEFAULT, 30, 80); fe, fh, Fv = F_embed(RHO_T, 30, 8, n=2, a1=a1)
    pred = min(fs, fe); fam = "splitting/shear-out" if fs < fe else "embedment/crushing"
    agree = "match" if mode.startswith(("shear-out", "splitting between bolts and")) else "partial"
    for k, cap in enumerate(caps, 1):
        rows.append(dict(source="Tang 2019", specimen=f"{name}-{k}", group=g, config="two bolts, one row", d_mm=8, b_mm=30, e_mm=80,
                         a1_mm=a1, F_split_kN=fs/1e3, F_emb_kN=fe/1e3, pred_kN=pred/1e3, meas_kN=cap,
                         err_kN=pred/1e3 - cap, pct_err=100 * (pred/1e3 - cap) / cap, gov_eq="Eq. 9" if fs < fe else "Eq. 10",
                         pred_mode=fam, obs_mode=mode, mode_agreement=agree))
# --- Wang et al. (2022): loaded perpendicular to grain, group means only (individual values are in figures)
WANG_FT = 3.62   # MPa, measured tensile strength perpendicular to grain, Table 2
WANG = [("ZCBSBT30",30,48,16.32,"splitting"),("ZCBSBT40",40,48,23.87,"splitting"),("ZCBSBS",50,48,27.05,"splitting"),
        ("ZCBSBT60",60,48,31.11,"splitting (bolts slightly bent)"),("ZCBSBT70",70,48,35.47,"splitting (bolts slightly bent)"),
        ("ZCBSBE2D",50,24,9.87,"splitting"),("ZCBSBE3D",50,36,18.13,"splitting"),("ZCBSBE5D",50,60,36.24,"splitting"),
        ("ZCBSBE6D",50,72,48.64,"bearing (pin-groove crushing)")]
for name, t, de, Pcr, mode in WANG:
    fs = F_split(WANG_FT, t, de)
    rows.append(dict(source="Wang 2022 (group mean, n=5)", specimen=name, group=name, config="single bolt, perpendicular to grain", d_mm=12, b_mm=t, e_mm=de,
                     a1_mm="", F_split_kN=fs/1e3, F_emb_kN="n/e", pred_kN=fs/1e3, meas_kN=Pcr, err_kN=fs/1e3 - Pcr,
                     pct_err=100 * (fs/1e3 - Pcr) / Pcr, gov_eq="Eq. 9 only", pred_mode="splitting/shear-out (Eq. 10 not evaluable)",
                     obs_mode=mode, mode_agreement="match" if mode.startswith("splitting") else "mismatch"))
write("connections_V2.csv", rows)
def sub(src=None, cfg=None, group=None):
    return [r for r in rows if (src is None or r["source"].startswith(src)) and (cfg is None or r["config"].startswith(cfg))]
for lab, sel in {"tang_single": sub("Tang", "single"), "tang_double": sub("Tang", "two"), "tang_all": sub("Tang"), "wang": sub("Wang")}.items():
    RES["conn_" + lab] = stats([(r["meas_kN"], r["pred_kN"]) for r in sel])
RES["conn_all"] = stats([(r["meas_kN"], r["pred_kN"]) for r in rows])
RES["conn_tang_embedment_only"] = stats([(r["meas_kN"], r["F_emb_kN"]) for r in rows if r["source"] == "Tang 2019"])
# sensitivities (reported, not used for tuning)
sens = {}
for ft in (FT90_DEFAULT, WANG_FT, 4.0):
    pr = [(r["meas_kN"], min(F_split(ft, r["b_mm"], r["e_mm"]) / 1e3, r["F_emb_kN"])) for r in rows if r["source"] == "Tang 2019"]
    sens[f"ft90={ft}"] = stats(pr)
fe400 = [F_embed(RHO_T, r["b_mm"], r["d_mm"], n=1 if r["config"] == "single bolt" else 2, a1=r["a1_mm"] or None, fu=400.0)[0] / 1e3
         for r in rows if r["source"] == "Tang 2019"]
sens["fu=400 (embedment capacity max change %)"] = max(abs(a / r["F_emb_kN"] - 1) * 100 for a, r in zip(fe400, [r for r in rows if r["source"] == "Tang 2019"]))
RES["conn_sensitivity"] = sens
# trends (group means)
def spearman(x, y):
    from scipy.stats import spearmanr; return float(spearmanr(x, y)[0])
g_s = [(r["e_mm"], r["meas_kN"], r["pred_kN"]) for r in rows if r["source"] == "Tang 2019" and r["config"] == "single bolt" and r["d_mm"] == 8 and r["b_mm"] == 30]
RES["trend_tang_edge"] = dict(spearman=spearman([a for a, _, _ in g_s], [c for _, _, c in g_s]),
                              spearman_meas=spearman([a for a, _, _ in g_s], [b for _, b, _ in g_s]))
d_trend = [(r["d_mm"], r["meas_kN"], r["pred_kN"]) for r in rows if r["source"] == "Tang 2019" and r["config"] == "single bolt" and r["e_mm"] == 100 and r["b_mm"] == 30]
RES["trend_tang_diameter"] = dict(meas_slope_kN_per_mm=float(np.polyfit([a for a,_,_ in d_trend],[b for _,b,_ in d_trend],1)[0]),
                                   pred_slope_kN_per_mm=float(np.polyfit([a for a,_,_ in d_trend],[c for _,_,c in d_trend],1)[0]))
w_e = [(r["e_mm"], r["meas_kN"], r["pred_kN"]) for r in rows if r["source"].startswith("Wang") and r["b_mm"] == 50 and r["specimen"] != "ZCBSBE6D" or r["specimen"] == "ZCBSBS"]
w_t = [(r["b_mm"], r["meas_kN"], r["pred_kN"]) for r in rows if r["source"].startswith("Wang") and r["e_mm"] == 48]
RES["trend_wang_edge_slope"] = dict(meas=float(np.polyfit([a for a,_,_ in w_e],[b for _,b,_ in w_e],1)[0]), pred=float(np.polyfit([a for a,_,_ in w_e],[c for _,_,c in w_e],1)[0]))
RES["trend_wang_thick_slope"] = dict(meas=float(np.polyfit([a for a,_,_ in w_t],[b for _,b,_ in w_t],1)[0]), pred=float(np.polyfit([a for a,_,_ in w_t],[c for _,_,c in w_t],1)[0]))
RES["tang_thickness_ratio_20_30"] = dict(meas=(22.61/27.00), pred=20/30)

# =============================================================================================
# C. Material gradient / stiffness model
# =============================================================================================
Cg = []
def add(src, quantity, measured, predicted, note=""):
    Cg.append(dict(source=src, quantity=quantity, measured=measured, predicted=predicted,
                   err=predicted - measured, pct=100 * (predicted - measured) / measured, note=note))
# Jiang et al. (2024): Moso, ~100 mm outer diameter, wall 10 +/- 2 mm, 7 slivers L1 (outer) ... L7 (inner), bending moduli
nl = 7
for mapping, (a, b) in {"retained band 0.1-0.9": I["xi_keep"], "full wall 0-1": (0.0, 1.0)}.items():
    edges = np.linspace(b, a, nl + 1)                 # L1 = outermost
    E_layers = [fw.strip_modulus(edges[k + 1], edges[k]) / 1e3 for k in range(nl)]
    add("Jiang 2024 (B_QB)", f"E_b L1 outer sliver [{mapping}]", 25.6, E_layers[0])
    add("Jiang 2024 (B_QB)", f"E_b L7 inner sliver [{mapping}]", 3.8, E_layers[-1])
    add("Jiang 2024 (B_HB)", f"E_b L1 outer sliver [{mapping}]", 23.3, E_layers[0])
    add("Jiang 2024 (B_HB)", f"E_b L7 inner sliver [{mapping}]", 4.2, E_layers[-1])
    RES[f"jiang_layers_{mapping}"] = dict(E_layers_GPa=E_layers, ratio_L1_L7_model=E_layers[0] / E_layers[-1],
                                           ratio_L1_L7_meas_QB=25.6 / 3.8, ratio_L1_L7_meas_HB=23.3 / 4.2)
Es = fw.strip_modulus() / 1e3
add("Jiang 2024 (B_QB)", "E_b of whole 8 mm strip [model: strip 0.1-0.9]", 9.6, Es)
add("Jiang 2024 (B_HB)", "E_b of whole 8 mm strip [model: strip 0.1-0.9]", 10.5, Es)
add("Jiang 2024", "air-dry density, mean of L1-L7 (kg/m3) [model: strip 0.1-0.9]", 770.0, fw.strip_density())
# Dixon & Gibson (2014): r/a measured from the inner surface (same orientation as xi)
add("Dixon&Gibson 2014", "E*, innermost r/a<0.15 (GPa) [model: xi 0-0.15]", 5.13, fw.strip_modulus(0.0, 0.15) / 1e3)
add("Dixon&Gibson 2014", "E*, mean of flexure specimens r/a>0.15 (GPa) [model: xi 0.15-1]", 10.56, fw.strip_modulus(0.15, 1.0) / 1e3)
add("Dixon&Gibson 2014", "density, mean of flexure specimens r/a>0.15 (kg/m3) [model: xi 0.15-1]", 630.0, fw.strip_density(0.15, 1.0))
add("Dixon&Gibson 2014", "density, innermost r/a<0.15, mid of 500-650 (kg/m3) [model: xi 0-0.15]", 575.0, fw.strip_density(0.0, 0.15), "measured is range 500-650")
add("Dixon&Gibson 2014", "E* of the densest specimens (GPa) [model: E(xi=1)]", 20.0, float(fw.E_local(1.0)) / 1e3)
# E-rho slope: Dixon line through centroid (630 kg/m3, 10.56 GPa) and extrapolated solid wall (1500 kg/m3, 39.8 GPa)
slope_D = (39.8 - 10.56) / (1500 - 630)
slope_M = (I["Ef"] - I["Em"]) / (I["rho_f"] - I["rho_m"]) / 1e3   # GPa per kg/m3, identical for every gradation
add("Dixon&Gibson 2014", "dE/drho (GPa per kg/m3) [derived line through centroid and solid-wall extrapolation]", slope_D, slope_M, "slope is independent of Vf,i, Vf,o, n in the model")
RES["slopes"] = dict(dixon=slope_D, model=slope_M)
for rho_ in (450.0, 570.0, 617.0, 630.0, 930.0):
    RES.setdefault("E_rho_line", {})[str(rho_)] = dict(model=(I["Em"] + (rho_ - I["rho_m"]) * (I["Ef"] - I["Em"]) / (I["rho_f"] - I["rho_m"])) / 1e3,
                                                         dixon=10.56 + slope_D * (rho_ - 630))
# product-level stiffness cross-check (laminated bamboo lumber): Tang Table 2 (E1 = 8.115 GPa, rho = 617), Wang Table 2 (E = 9.096 GPa)
add("Tang 2019 (E1, rho=617)", "LBL modulus parallel to grain (GPa) [model: strip 0.1-0.9]", 8.115, Es)
add("Tang 2019 (E1, rho=617)", "LBL modulus (GPa) [model: Eq.2-3 line at rho = 617]", 8.115, RES["E_rho_line"]["617.0"]["model"])
add("Wang 2022 (E, density not reported)", "LBL modulus parallel to grain (GPa) [model: strip 0.1-0.9]", 9.096, Es)
# culm density
add("Dixon&Gibson 2014", "average density of flexure specimens (kg/m3) vs model culm area-weighted density", 630.0,
    float(np.trapezoid(fw.rho_local((np.linspace(40, 50, 4001) - 40) / 10.0) * np.linspace(40, 50, 4001), np.linspace(40, 50, 4001)) / np.trapezoid(np.linspace(40, 50, 4001), np.linspace(40, 50, 4001))),
    "whole-culm average includes the inner layer, so not like-for-like")
write("gradient_validation.csv", Cg)
RES["gradient_rows"] = Cg

# --- fire sensitivity (diagnostics, not used for tuning) ---------------------------------------
def chen_variant(duration="equiv", rates=None):
    out = []
    for (sid, mat, b, h, tf, te, bc, dc, bd, Pu, Pa, tfail) in CH:
        beta = fw.beta_of_rho(RHO[mat])[0] if rates is None else rates[mat]
        t = te if duration == "equiv" else (tf if tf is not None else tfail)
        r = dict(depth=(bd * te, beta * t))
        if Pu is not None: r["load"] = (Pu, ratio3(b, h, beta, t) * CONTROL[mat] * b / CONTROL_B[mat])
        if tfail is not None: r["time"] = (tfail, t_at(b, h, beta, Pa / CONTROL[mat]))
        out.append(r)
    return {k: stats([r[k] for r in out if k in r]) for k in ("depth", "load", "time")}
RES["fire_sens_furnace_duration"] = chen_variant("furnace")
RES["fire_sens_chen_design_rates"] = chen_variant("equiv", {"L": 0.90, "S": 0.70})
json.dump(RES, open(os.path.join(OUT, "validation_results.json"), "w"), indent=1, default=float)
print("done; results in", OUT)
