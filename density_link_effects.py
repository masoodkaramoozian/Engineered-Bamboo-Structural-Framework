"""
density_link_effects.py -- quantifies what the density linkage changes, separating CALCULATED from REPORTED density.

Reads out/results_reported_original.json  (version 1: reported product values, original Eqs. 9-10)
      out/results_reported_revconn.json   (reported product values, revised connection model)
      out/results.json                    (primary: calculated GLB/LVB density and modulus, revised connection model)
Writes results/density_link_effects.json and results/density_link_effects.csv. Run after ebframework.py.
Also propagates a change of the outer fibre fraction V_f,o (replaces the former density_link_demo.py).
"""
import csv, json, os
import ebframework as fw
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "out"); RES = os.path.join(HERE, "results")
A = json.load(open(os.path.join(OUT, "results_reported_original.json")))
B = json.load(open(os.path.join(OUT, "results_reported_revconn.json")))
C = json.load(open(os.path.join(OUT, "results.json")))

def row(q, unit, a, b, c, note=""):
    ch = (100 * (c / a - 1)) if (a not in (0, None) and a == a and c == c) else float("nan")
    return dict(quantity=q, unit=unit, v1_reported_original=a, reported_revised_conn=b, linked_revised_conn=c, change_pct_vs_v1=ch, note=note)

T = []
for p in ("GLB", "LVB"):
    T.append(row(f"{p} density", "kg/m3", A["materials"][p]["rho"], B["materials"][p]["rho"], C["materials"][p]["rho"], "reported -> calculated (Eq. 3, strip band 0.1-0.9)"))
    T.append(row(f"{p} modulus E", "MPa", A["materials"][p]["E"], B["materials"][p]["E"], C["materials"][p]["E"], "reported -> calculated (Eq. 5a); measured laminated bamboo moduli in Table V4 are LOWER than both"))
for p in ("PSB", "GL24h"):
    T.append(row(f"{p} density", "kg/m3", A["materials"][p]["rho"], B["materials"][p]["rho"], C["materials"][p]["rho"], "reported in both (not derivable from the gradation)"))
# stiffness-governed
def trow(R, m): return [r for r in R["truss"]["rows"] if r["member"] == m][0]
T.append(row("Truss top chord TC6 buckling capacity", "kN", trow(A, "TC6")["Ncap"], trow(B, "TC6")["Ncap"], trow(C, "TC6")["Ncap"]))
T.append(row("Truss top chord TC6 reserve R", "-", trow(A, "TC6")["R_member"], trow(B, "TC6")["R_member"], trow(C, "TC6")["R_member"]))
for k in ("weak axis, braced (K=1.0)",):
    T.append(row("Portal column reserve R", "-", A["portal"]["column"][k]["R"], B["portal"]["column"][k]["R"], C["portal"]["column"][k]["R"]))
T.append(row("Portal ULS column axial force (self-weight from density)", "kN", A["portal"]["N_kN"], B["portal"]["N_kN"], C["portal"]["N_kN"]))
for n in ("floor beam 250x800", "roof beam 200x600"):
    T.append(row(f"Deflection span/ratio, {n}", "L/x", A["portal"]["beams"][n]["span_over"], B["portal"]["beams"][n]["span_over"], C["portal"]["beams"][n]["span_over"], "higher = stiffer = LESS conservative"))
for k in ("sigma_form", "My_kNm", "Mu_kNm", "reserve"):
    T.append(row(f"Grid shell {k}", "", A["gridshell"][k], B["gridshell"][k], C["gridshell"][k]))
# connections
for m in ("D2", "V2"):
    a, b, c = trow(A, m), trow(B, m), trow(C, m)
    T.append(row(f"Truss joint {m} capacity", "kN", a["F_conn"], b["F_conn"], c["F_conn"], f"governing: {a['conn_mode']} -> {c['conn_mode']}"))
    T.append(row(f"Truss joint {m} reserve R", "-", a["R_conn"], b["R_conn"], c["R_conn"], "PSB density is reported in both modes, so linking cannot change it"))
    T.append(row(f"Truss joint {m} reserve R, f_h frozen at calibration density", "-", a["R_conn"], b["R_conn_fixed_fh"], c["R_conn_fixed_fh"], "conservative bound: no density scaling of f_h"))
# GLB reference joint 120 mm, 2 x M12, tension end
def refjoint(mode):
    with fw.settings(density=mode, connection="revised"):
        c = fw.connection("GLB", 120.0)
    return c
rj_rep, rj_lnk = refjoint("reported"), refjoint("linked")
with fw.settings(density="reported", connection="original"): rj_o = fw.connection("GLB", 120.0)
T.append(row("GLB reference joint (120 mm, 2xM12, tension end) capacity", "kN", rj_o["F_conn"] / 1e3, rj_rep["F_conn"] / 1e3, rj_lnk["F_conn"] / 1e3, f"original {rj_o['governing']}; revised {rj_lnk['governing']}"))
# fire
T.append(row("GLB charring rate, central", "mm/min", A["fire"]["beta_GLB_central"], B["fire"]["beta_GLB_central"], C["fire"]["beta_GLB_central"]))
T.append(row("GLB charring rate, lower bound", "mm/min", A["fire"]["beta_GLB_range"][0], B["fire"]["beta_GLB_range"][0], C["fire"]["beta_GLB_range"][0], "range: assumed 650-850 -> calculated P5-P95 of strip density"))
T.append(row("GLB charring rate, upper bound", "mm/min", A["fire"]["beta_GLB_range"][1], B["fire"]["beta_GLB_range"][1], C["fire"]["beta_GLB_range"][1]))
def fr(R, sec, t, hi): return [r for r in R["fire"]["rows"] if r["section"] == sec and r["t"] == t][hi]["M1"]
for sec, t in (("120x200", 60), ("200x400", 60)):
    T.append(row(f"Residual moment ratio {sec}, {t} min, one-sided, upper beta", "-", fr(A, sec, t, 1), fr(B, sec, t, 1), fr(C, sec, t, 1)))
# carbon
for case in A["lca"]:
    T.append(row(f"Stored biogenic CO2, bamboo, {case}", "kg/m2", A["lca"][case]["stored"], B["lca"][case]["stored"], C["lca"][case]["stored"]))
    T.append(row(f"Stored biogenic CO2, equal-stiffness glulam, {case}", "kg/m2", A["lca"][case]["g_stored"], B["lca"][case]["g_stored"], C["lca"][case]["g_stored"], "glulam volume scales with E_bamboo/E_GL24h"))
    T.append(row(f"Fossil GWP A1-A4, glulam, {case}", "kg CO2e/m2", A["lca"][case]["g_fossil"]["central"], B["lca"][case]["g_fossil"]["central"], C["lca"][case]["g_fossil"]["central"]))
# Monte Carlo
for k in ("N_topchord", "rho_strip", "beta_1side", "F_bearing_refjoint", "stored_CO2_per_m3"):
    T.append(row(f"Monte Carlo mean of {k}", "", A["mc"]["summary"][k]["mean"], B["mc"]["summary"][k]["mean"], C["mc"]["summary"][k]["mean"]))
    T.append(row(f"Monte Carlo CoV of {k}", "", A["mc"]["summary"][k]["cov"], B["mc"]["summary"][k]["cov"], C["mc"]["summary"][k]["cov"]))

# propagation of the gradation parameter V_f,o through ALL density-linked outputs (GLB)
prop = {}
for Vo in (0.50, 0.60, 0.70):
    rho = fw.strip_density(Vo=Vo); E = fw.strip_modulus(Vo=Vo)
    prop[f"Vf_o={Vo}"] = dict(rho=rho, E_strip_MPa=E, beta=fw.beta_of_rho(rho)[0],
                              F_B_refjoint_kN=fw.cm.capacities(fw.CONN, 120.0, 84.0, 12.0, rho, 2, 84.0)["F_B"] / 1e3,
                              stored_kgCO2_m3=rho / (1 + fw.I["MC_density"]) * (1 - fw.I["resin"]["GLB"]) * fw.I["CF"] * 44 / 12)
adh = fw.I["resin"]["GLB"]
extra = dict(note_adhesive="Illustration only: adding the adhesive mass fraction to the calculated strip dry mass would give the density below; the framework does not model adhesive or pressing.",
             rho_strip=fw.strip_density(), rho_with_adhesive_uplift=fw.strip_density() / (1 - adh), resin_fraction=adh,
             rho_reported_GLB=fw.I["GLB"]["rho"], rho_reported_LVB=fw.I["LVB"]["rho"])
os.makedirs(RES, exist_ok=True)
json.dump(dict(table=T, vfo_propagation=prop, extra=extra), open(os.path.join(RES, "density_link_effects.json"), "w"), indent=1)
with open(os.path.join(RES, "density_link_effects.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(T[0])); w.writeheader(); w.writerows(T)
if __name__ == "__main__":
    for r in T: print(f"{r['quantity'][:68]:68s} v1 {r['v1_reported_original']:10.4g}  rep+rev {r['reported_revised_conn']:10.4g}  linked {r['linked_revised_conn']:10.4g}  {r['change_pct_vs_v1']:+7.1f}%")
    print(json.dumps(prop, indent=0)[:900]); print(extra)
