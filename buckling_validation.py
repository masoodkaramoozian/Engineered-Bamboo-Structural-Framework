"""
buckling_validation.py -- independent check of the stability equations (Eqs. 6-8) against published column tests.

Data: Hong et al. (2021), Structures 33:678-692 -- laminated bamboo lumber (LBL) columns, 100 x 100 mm section with four 10 mm
chamfers, spherical hinges, five lengths (600-3000 mm), group means (data/hong2021_*). No parameter of Eqs. 6-8 is calibrated:
phi = 0.85 and the Euler/Johnson formulae are exactly those used for the case studies (ebframework.buckling).

Two input sets are declared in advance (neither is tuned):
  S-A  'design-practice' inputs : E = prism modulus E1 = 6323.7 MPa, f_c = prism strength 59.63 MPa
  S-B  'stability-equation' test: E = column-test modulus of each group (8609-8866 MPa), f_c = 59.63 MPa
Diagnostics (not fitted, reported only): phi = 1.0; effective-length factor K that would reproduce each measured load.
Usage: python buckling_validation.py -> results/buckling_validation.csv/json
"""
import csv, json, math, os
import numpy as np
import ebframework as fw

HERE = os.path.dirname(os.path.abspath(__file__))
G = json.load(open(os.path.join(HERE, "data", "hong2021_material_and_geometry.json")))
ROWS = list(csv.DictReader(open(os.path.join(HERE, "data", "hong2021_chamfered_LBL_columns.csv"))))

def section():
    """Chamfered square: 100 mm side, four 10 mm x 10 mm right-triangle corner cuts."""
    a, c = 100.0, 10.0
    A = a * a - 4 * c * c / 2
    cen = a / 2 - c / 3                                   # centroid of a corner triangle from the section centre
    I = a ** 4 / 12 - 4 * (c ** 4 / 36 + (c * c / 2) * cen ** 2)
    return A, I, math.sqrt(I / A)

def predict(E, fc, L, K=1.0, phi=None):
    A, I, rg = section()
    kw = {} if phi is None else {"phi": phi}
    N, mode, lam, lam_c = fw.buckling(E, fc, A, rg, K * L, **kw)
    return N / 1e3, mode, lam, lam_c

def implied_K(E, fc, L, N_meas):
    lo, hi = 0.2, 1.5
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if predict(E, fc, L, mid)[0] > N_meas: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def main():
    A, I, rg = section()
    assert abs(A - G["section_A_mm2"]) < 1e-9
    fc = G["prism_Xc_MPa"]; out = []
    for r in ROWS:
        L = float(r["length_mm"]); Nm = float(r["ultimate_load_mean_kN"]); Eb = float(r["E_column_mean_MPa"])
        lam_calc = L / rg
        rec = dict(group=r["group"], L_mm=L, lam_reported=float(r["slenderness_reported"]), lam_calc=lam_calc, N_meas_kN=Nm, n_spec=int(r["n_specimens_reported"]))
        for tag, E in (("SA", G["prism_E1_MPa"]), ("SB", Eb)):
            Np, mode, lam, lam_c = predict(E, fc, L)
            rec.update({f"N_pred_{tag}": Np, f"err_pct_{tag}": 100 * (Np / Nm - 1), f"mode_{tag}": mode, f"lam_c_{tag}": lam_c})
        Np1, *_ = predict(Eb, fc, L, phi=1.0); rec["N_pred_SB_phi1"] = Np1; rec["err_pct_SB_phi1"] = 100 * (Np1 / Nm - 1)
        rec["K_implied_SB"] = implied_K(Eb, fc, L, Nm)
        rec["N_Euler_pinned_phi1_kN"] = math.pi ** 2 * Eb * I / L ** 2 / 1e3          # same as the authors' Euler load
        rec["meas_over_Euler"] = Nm / rec["N_Euler_pinned_phi1_kN"]
        out.append(rec)
    def st(tag, idx=None):
        rows = [r for r in out if idx is None or r["group"] in idx]
        e = np.array([r[f"err_pct_{tag}"] for r in rows])
        return dict(n_groups=len(rows), mean_pct=float(e.mean()), mape=float(np.abs(e).mean()), max_abs_pct=float(np.abs(e).max()),
                    unconservative=int((e > 0).sum()))
    summ = {k: {"all": st(k), "strength_governed_A600_A1100": st(k, ("A600", "A1100")), "slender_A1700_A3000": st(k, ("A1700", "A2300", "A3000"))}
            for k in ("SA", "SB", "SB_phi1")}
    res = dict(source=G["source"], section=dict(A_mm2=A, I_mm4=I, r_g_mm=rg), inputs=dict(fc=fc, E1_prism=G["prism_E1_MPa"]), rows=out, summary=summ)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(res, open(os.path.join(HERE, "results", "buckling_validation.json"), "w"), indent=1)
    with open(os.path.join(HERE, "results", "buckling_validation.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), extrasaction="ignore"); w.writeheader(); w.writerows(out)
    return res

if __name__ == "__main__":
    r = main()
    print("section A=%.1f I=%.4g r_g=%.3f" % (r["section"]["A_mm2"], r["section"]["I_mm4"], r["section"]["r_g_mm"]))
    for x in r["rows"]:
        print(x["group"], "lam", round(x["lam_calc"], 2), "(rep %.2f)" % x["lam_reported"], "meas", x["N_meas_kN"], "SA %.0f (%+.1f%%)" % (x["N_pred_SA"], x["err_pct_SA"]), "SB %.0f (%+.1f%%) %s" % (x["N_pred_SB"], x["err_pct_SB"], x["mode_SB"][:8]), "phi1 %+.1f%%" % x["err_pct_SB_phi1"], "K_impl %.2f" % x["K_implied_SB"], "meas/Euler %.2f" % x["meas_over_Euler"])
    for k, v in r["summary"].items(): print(k, {a: {b: round(c, 1) for b, c in d.items()} for a, d in v.items()})
