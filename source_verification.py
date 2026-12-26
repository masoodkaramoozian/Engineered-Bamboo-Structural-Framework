"""source_verification.py -- compares the Tang et al. (2019) and S. Wang et al. (2022) data files with the published tables
(typed below from the original PDFs) and computes the bolt-strength threshold of the yield limit F_Y (Eq. 10r).
Published tables used: Tang et al. 2019, Structures 20:324-339: Table 6 (p.335), Table 7 (p.336), Table 9 (p.336), Table 10 (p.337),
Sect. 2 (p.325), Sect. 3.2.1-3.2.2, Sect. 4.2.1, Sect. 5.1 (p.335). Wang et al. 2022, Constr. Build. Mater. 345:128302: Table 1, Table 2, Table 3, Tables 4-5 (pp.3-9).
Usage: python3 source_verification.py -> results/source_verification.json (asserts every comparison)."""
import csv, json, math, os, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "data")
T7 = {1: ("DJ30", [(19.38, "II"), (16.70, "I"), (17.60, "I")], 17.89), 2: ("DJ34", [(22.00, "II"), (17.87, "I"), (23.88, "II")], 21.25),
      3: ("DJ38", [(26.00, "II"), (22.00, "II"), (25.57, "II")], 24.52), 4: ("DJ40", [(23.42, "II"), (26.60, "II"), (27.23, "II")], 25.75),
      5: ("DJ44", [(24.96, "II"), (25.09, "III"), (27.41, "III")], 25.82), 6: ("DJ46", [(23.65, "II"), (27.71, "III"), (26.41, "III")], 25.92),
      7: ("DJ50", [(25.80, "III"), (26.79, "III"), (26.79, "III")], 26.46), 8: ("DJ80", [(24.08, "III"), (27.84, "III"), (29.08, "III")], 27.00),
      9: ("DJ100", [(26.88, "III"), (30.00, "III"), (27.60, "III")], 28.16), 10: ("DJ80-B20", [(23.46, "III"), (23.03, "III"), (21.33, "III")], 22.61),
      11: ("DJ100-M10", [(29.18, "III"), (29.92, "III"), (29.49, "III")], 29.53), 12: ("DJ100-M12", [(34.42, "III"), (34.38, "III"), (34.15, "III")], 34.32),
      13: ("DJ100-M14", [(35.60, "III"), (36.62, "III"), (34.99, "III")], 35.74), 14: ("DJ100-M16", [(38.52, "III"), (42.08, "III"), (40.52, "III")], 40.37)}  # Table 7 prints '13' twice; the last row is group 14 (Tables 6, 8)
T6 = {1: (30, 8, 30), 2: (34, 8, 30), 3: (38, 8, 30), 4: (40, 8, 30), 5: (44, 8, 30), 6: (46, 8, 30), 7: (50, 8, 30), 8: (80, 8, 30), 9: (100, 8, 30),
      10: (80, 8, 20), 11: (100, 10, 30), 12: (100, 12, 30), 13: (100, 14, 30), 14: (100, 16, 30)}        # edge distance, bolt diameter, strip thickness (Table 6, Sect. 3.1)
T10 = {15: (28, [35.96, 35.35, 39.79], 37.03), 16: (32, [35.92, 37.81, 41.95], 38.56), 17: (36, [42.61, 37.50, 42.69], 40.93), 18: (40, [47.18, 42.34, 43.92], 44.48),
       19: (44, [48.37, 41.33, 43.35], 44.35), 20: (60, [42.52, 41.99, 47.18], 43.90), 21: (80, [47.71, 50.52, 44.45], 47.56)}   # spacing, capacities, mean (Tables 9, 10)
T2_MODE = {15: "shear", 16: "shear", 17: "shear", 18: "split+crush", 19: "split+crush", 20: "split-edge", 21: "split-edge"}      # Sect. 4.2.1
W = {"ZCBSBT30": (30, 48, 16.32), "ZCBSBT40": (40, 48, 23.87), "ZCBSBS": (50, 48, 27.05), "ZCBSBT60": (60, 48, 31.11), "ZCBSBT70": (70, 48, 35.47),
     "ZCBSBE2D": (50, 24, 9.87), "ZCBSBE3D": (50, 36, 18.13), "ZCBSBE5D": (50, 60, 36.24), "ZCBSBE6D": (50, 72, 48.64)}          # Tables 1, 4, 5: thickness, edge distance, mean ultimate load
W_N, W_D_BOLT, W_ET, W_FT = 5, 12.0, 9096.0, 3.62          # n per group, bolt diameter (Sect. 2.3), E (MPa) and f_t (MPa) (Table 2)
TANG = dict(rho=617.0, MC_pct=6.56, E1_GPa=8.115, bolt_yield_FE_MPa=360.0)   # Sect. 2, Table 2, Sect. 5.1 (bolt yield strength used in the authors' FE model; grade of tested bolts not stated)

def main():
    n = 0; bad = []
    for r in csv.DictReader(open(os.path.join(D, "tang2019_single_bolt.csv"))):
        g, i = int(r["group"]), int(r["rep"]) - 1; name, vals, _ = T7[g]; e, d, b = T6[g]
        ok = r["name"] == name and abs(float(r["capacity_kN"]) - vals[i][0]) < 1e-9 and r["mode_code"] == vals[i][1] and (float(r["e_mm"]), float(r["d_mm"]), float(r["b_mm"])) == (e, d, b)
        n += 1; bad += [] if ok else [r]
    for g, (name, vals, mean) in T7.items():
        assert abs(st.mean(v[0] for v in vals) - mean) < 0.006
    n1 = n
    for r in csv.DictReader(open(os.path.join(D, "tang2019_two_bolt.csv"))):
        g, i = int(r["group"]), int(r["rep"]) - 1; sp, vals, _ = T10[g]
        txt = r["observed_mode_text"]; m = "shear" if txt.startswith("shear-out") else ("split-edge" if "edge" in txt else "split+crush")
        ok = abs(float(r["capacity_kN"]) - vals[i]) < 1e-9 and float(r["a1_mm"]) == sp and (float(r["e_mm"]), float(r["d_mm"]), float(r["b_mm"])) == (80, 8, 30) and m == T2_MODE[g]
        n += 1; bad += [] if ok else [r]
    for g, (sp, vals, mean) in T10.items():
        assert abs(st.mean(vals) - mean) < 0.006
    nw = 0
    for r in csv.DictReader(open(os.path.join(D, "wang2022_groups.csv"))):
        b, e, m = W[r["group"]]
        ok = (float(r["b_mm"]), float(r["e_mm"])) == (b, e) and abs(float(r["group_mean_kN"]) - m) < 1e-9 and int(r["n_specimens"]) == W_N
        nw += 1; bad += [] if ok else [r]
    assert not bad, bad
    # bolt-strength threshold: smallest f_u for which the yield limit F_Y exceeds min(F_S, F_B) for every Tang specimen
    par = json.load(open(os.path.join(D, "connection_params.json")))["parameters"]
    def Fs(r, fu):
        n_b = r["n"]; d = r["d"]; nef = 1.0 if n_b == 1 else min(n_b, n_b ** 0.9 * (r["a1"] / (13 * d)) ** 0.25)
        fh = par["k_h"] * 617.0 * (d / 8.0) ** (-par["alpha"]); FS = nef * 2 * par["f_v"] * r["b"] * r["e"]; FB = nef * fh * r["b"] * d
        FY = nef * 2 * 2.3 * math.sqrt(0.3 * fu * d ** 2.6 * fh * d)
        return FS, FB, FY
    rows = []
    for f, nb in (("tang2019_single_bolt.csv", 1), ("tang2019_two_bolt.csv", 2)):
        for r in csv.DictReader(open(os.path.join(D, f))):
            rows.append(dict(n=nb, a1=float(r["a1_mm"]) if nb == 2 else None, b=float(r["b_mm"]), e=float(r["e_mm"]), d=float(r["d_mm"]), m=float(r["capacity_kN"]), g=int(r["group"])))
    thr = 0.0
    for r in rows:
        FS, FB, FY800 = Fs(r, 800.0); thr = max(thr, 800.0 * (min(FS, FB) / FY800) ** 2)       # F_Y is proportional to sqrt(f_u)
    sens = {}
    for fu in (360.0, 400.0, 800.0):
        g = [Fs(r, fu) for r in rows]; nY = sum(1 for x in g if x[2] < min(x[0], x[1]))
        err = {k: [100 * (min(Fs(r, fu)) / 1e3 / r["m"] - 1) for r in rows if sel(r)] for k, sel in
               (("C", lambda r: r["n"] == 1 and r["g"] in (1, 2, 4, 5, 7, 9, 11, 12, 14)), ("H", lambda r: r["n"] == 1 and r["g"] in (3, 6, 8, 10, 13)), ("X", lambda r: r["n"] == 2))}
        sens[str(int(fu))] = dict(n_yield_governs=nY, **{f"mean_{k}": st.mean(v) for k, v in err.items()}, **{f"mape_{k}": st.mean(abs(x) for x in v) for k, v in err.items()})
    out = dict(n_tang_single_compared=n1, n_tang_two_compared=n - n1, n_wang_groups_compared=nw, mismatches=0, tang_published=TANG, wang_E_MPa=W_ET, wang_ft_MPa=W_FT,
               fu_threshold_MPa=thr, sensitivity=sens)
    json.dump(out, open(os.path.join(HERE, "results", "source_verification.json"), "w"), indent=1)
    return out
if __name__ == "__main__":
    o = main(); print("compared: Tang single %d, Tang two-bolt %d, Wang groups %d -- all agree" % (o["n_tang_single_compared"], o["n_tang_two_compared"], o["n_wang_groups_compared"]))
    print("F_Y inactive for all 63 specimens if f_u >= %.0f MPa" % o["fu_threshold_MPa"]); print(json.dumps(o["sensitivity"], indent=1))
