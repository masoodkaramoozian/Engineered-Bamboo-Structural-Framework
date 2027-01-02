"""buckling_specimens.py -- per-specimen version of the S-B comparison of buckling_validation.py (Hong et al. 2021, 14 columns).
Uses each column's own measured modulus and the prism strength (59.63 MPa); phi = 0.85, K = 1.0; nothing is fitted.
Data: data/hong2021_per_specimen.csv (Table 1 of the paper; all 14 Pmax and E values compared with the author-manuscript PDF, no discrepancy; group means agree with those used elsewhere).
Writes results/buckling_specimens.json."""
import csv, json, os
import buckling_validation as bv
HERE = os.path.dirname(os.path.abspath(__file__))
fc = bv.G["prism_Xc_MPa"]
L = {r["group"]: float(r["length_mm"]) for r in bv.ROWS}
rows = []
for r in csv.DictReader(open(os.path.join(HERE, "data", "hong2021_per_specimen.csv"))):
    Np, mode, lam, lc = bv.predict(float(r["E_column_MPa"]), fc, L[r["group"]], phi=0.85)
    rows.append(dict(specimen=r["specimen"], group=r["group"], N_meas_kN=float(r["Pmax_kN"]), N_pred_kN=Np, err_pct=100 * (Np / float(r["Pmax_kN"]) - 1), mode=mode))
def rng(gs):
    e = [x["err_pct"] for x in rows if x["group"] in gs]; return dict(min=min(e), max=max(e), n=len(e), n_over=sum(v > 0 for v in e))
out = dict(rows=rows, strength_groups=rng(("A600", "A1100")), slender_groups=rng(("A1700", "A2300", "A3000")), all=rng({x["group"] for x in rows}))
json.dump(out, open(os.path.join(HERE, "results", "buckling_specimens.json"), "w"), indent=1)
for x in rows: print(x["specimen"], round(x["err_pct"], 1))
print({k: v for k, v in out.items() if k != "rows"})
