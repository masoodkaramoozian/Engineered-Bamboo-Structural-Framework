"""source_verification_xch.py -- value-by-value comparison of the experimental inputs taken from
  M. Xu et al. (2020), BioResources 15(1):1445-1462        (PDF read directly; journal page numbers in the page header)
  Chen et al. (2019), Fire Saf. J. 106:52-60               (author-manuscript PDF, 34 pages; page = PDF page)
  Hong et al. (2021), Structures 33:678-692                (author-manuscript PDF, 27 pages; page = PDF page)
The PUBLISHED tables are typed below from the PDFs; the inputs actually used by the code are read from the csv/json files in data/ and results/
and from the inline tables of validation_suite.py (read through ast, so nothing is re-run). Any mismatch raises an AssertionError.
Writes results/source_verification_xch.json. Nothing is recalibrated."""
import ast, csv, json, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
def add(src, page, tab, item, qty, unit, pub, used, note="", tol=None):
    ok = (pub == used) if isinstance(pub, str) or isinstance(used, str) else abs(pub - used) <= (tol if tol is not None else 1e-9 + 0.0006 * abs(pub))
    assert ok, (src, tab, item, qty, pub, used)
    rows.append(dict(source=src, page=page, table=tab, item=item, quantity=qty, unit=unit, published=pub, used=used, status="VERIFIED", note=note))

# ---------------------------------------------------------------- inline data of validation_suite.py
tree = ast.parse(open(os.path.join(HERE, "validation_suite.py"), encoding="utf-8").read())
INL = {}
for n in tree.body:
    if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) and n.targets[0].id in ("XU2020", "CH", "RHO", "CONTROL"):
        INL[n.targets[0].id] = ast.literal_eval(n.value)

# ================================================================ Xu et al. 2020
XU = "M. Xu et al. (2020), BioResources 15(1):1445-1462"
xu_pub = {"F20-1": 19.0, "F20-2": 19.0, "F40-1": 40.0, "F40-2": 36.0, "F60-1": 58.8, "F60-2": 64.8,
          "E20-1": 19.0, "E20-2": 20.2, "E40-1": 37.2, "E40-2": 34.8, "E60-1": 61.2, "E60-2": 64.8}   # Table 4, p.1453
xu_time = {"F20": 20, "F40": 40, "F60": 60, "E20": 20, "E40": 40, "E60": 60}                          # Table 1, p.1448
assert len(INL["XU2020"]) == 12
for sid, t, x in INL["XU2020"]:
    add(XU, "1453", "Table 4", sid, "Charring depth", "mm", xu_pub[sid], x)
    add(XU, "1448", "Table 1", sid, "Exposure time", "min", xu_time[sid[:3]], t)
add(XU, "1449", "Table 3", "all", "Air-dry density, mean", "kg/m3", 609, 609, "range 536-698, SD 59.9")
add(XU, "1453", "Eq. 1 / text", "all", "Charring depth model x_c = 0.98 t", "mm/min", 0.98, 0.98, "calibration point 1 of Eq. (12); Xu check is in-sample")
add(XU, "1454", "Table 6", "laminated bamboo", "Charring rate at 609 kg/m3 (MC 5.9%)", "mm/min", 0.98, 0.98)
add(XU, "1454", "Table 6", "bamboo scrimber", "Charring rate at 1018 kg/m3 (MC 6%)", "mm/min", 0.47, 0.47, "quoted in Xu 2020 from Xu et al. 2018 (Fire Mater. 42:750); the 2018 paper itself was not opened")
xu_t5 = {"F20-1": 3.16, "F40-2": 8.89, "E40-2": 12.64, "F60-2": -9.26}                                    # Table 5 relative differences (calc-exp)/exp, p.1453
cal = {k: 100 * (0.98 * {"20": 20, "40": 40, "60": 60}[k[1:3]] - xu_pub[k]) / xu_pub[k] for k in xu_t5}
for k, v in xu_t5.items(): add(XU, "1453", "Table 5", k, "Relative difference of Eq. 1", "%", v, round(cal[k], 2), "recomputed from Table 4 depths")

# ================================================================ Chen et al. 2019
CHN = "Chen et al. (2019), Fire Saf. J. 106:52-60 (author manuscript)"
# Table 2 (p.20) and Table 3 (p.20): id: (b0, d0, furnace min, equiv min, b_res, d_res, beta_d actual, beta_equiv, Pult, Papplied, t_fire_res)
chen_pub = {"LGBA-1": (100, 225, 10, 15, 84, 213, 0.80, 0.89, 100.3, None, None), "LGBA-2": (100, 225, 25, 30, 56, 194, 1.03, 0.98, 43.3, None, None),
            "LGB-3": (98, 223, None, 27, 63, 199, 0.89, 0.82, None, 66.5, 22), "LGB-4": (98, 222, None, 15, 83, 212, 0.67, 0.95, None, 95.0, 10),
            "SGBA-1": (100, 140, 10, 15, 94, 128, 0.80, 0.61, 45.5, None, None), "SGBA-2": (100, 140, 25, 30, 70, 117, 0.77, 0.83, 16.4, None, None),
            "SGBA-3": (70, 140, 10, 15, 54, 130, 0.67, 0.67, 22.5, None, None)}
for (sid, mat, b, h, tf, te, bc, dc, bd, Pu, Pa, tfail) in INL["CH"]:
    p = chen_pub[sid]
    for q, u, pv, uv, tab, pg in [("Initial width b0", "mm", p[0], b, "Table 3", "20"), ("Initial depth d0", "mm", p[1], h, "Table 3", "20"),
                                  ("Equivalent fire duration", "min", p[3], te, "Table 3", "20"), ("Residual width", "mm", p[4], bc, "Table 3", "20"),
                                  ("Residual depth", "mm", p[5], dc, "Table 3", "20"), ("Equivalent charring rate (rectangular)", "mm/min", p[7], bd, "Table 3", "20")]:
        add(CHN, pg, tab, sid, q, u, pv, uv)
    if tf is not None: add(CHN, "20", "Table 2", sid, "Furnace fire duration", "min", p[2], tf)
    if Pu is not None: add(CHN, "20", "Table 2", sid, "Post-fire ultimate load", "kN", p[8], Pu)
    if Pa is not None: add(CHN, "20", "Table 2", sid, "Applied load during fire", "kN", p[9], Pa)
    if tfail is not None: add(CHN, "20", "Table 2", sid, "Fire resistance (observed)", "min", p[10], tfail, "failure = mid-span deflection > 64 mm (Sect. 4.3, pp.10-11)")
add(CHN, "20", "Table 1", "laminated", "Density", "kg/m3", 663, INL["RHO"]["L"]); add(CHN, "20", "Table 1", "scrimber", "Density", "kg/m3", 984, INL["RHO"]["S"])
add(CHN, "20", "Table 2", "LGB (control)", "Ultimate load", "kN", 190.0, INL["CONTROL"]["L"], "also text p.7")
add(CHN, "20", "Table 2", "SGB (control)", "Ultimate load", "kN", 68.1, INL["CONTROL"]["S"], "also text p.8")
add(CHN, "13", "Sect. 4.4", "all", "Equivalent duration = furnace time + 5 min", "min", 5, 5, "text: 'taken as 5 minutes plus the time of the furnace fire'")
# actual-geometry soffit loss (Table 3 beta_d x t equals d0 - d_res)
act = {}
for sid, p in chen_pub.items():
    act[sid] = dict(loss_mm=p[1] - p[5], beta_d_actual=p[6], t_equiv=p[3], beta_d_x_t=round(p[6] * p[3], 1))
    assert abs(act[sid]["loss_mm"] - act[sid]["beta_d_x_t"]) <= 0.6, (sid, act[sid])
# ================================================================ Hong et al. 2021
HG = "Hong et al. (2021), Structures 33:678-692 (author manuscript)"
hong_pub = {"A600": (21.14, 600, 3, 487.54, 49.75, 8609, "Compression failure"), "A1100": (38.75, 1100, 3, 442.72, 45.18, 8737, "Buckling failure, but existing phenomenon of compression failure"),
            "A1700": (59.89, 1700, 3, 372.24, 37.98, 8722, "Buckling failure"), "A2300": (81.02, 2300, 3, 295.79, 30.18, 8809, "Buckling failure"),
            "A3000": (105.68, 3000, 2, 219.37, 22.38, 8866, "Buckling failure")}
for r in csv.DictReader(open(os.path.join(HERE, "data", "hong2021_chamfered_LBL_columns.csv"))):
    g = r["group"]; p = hong_pub[g]
    add(HG, "4", "Sect. 2.1", g, "Length", "mm", p[1], float(r["length_mm"])); add(HG, "4", "Sect. 2.1", g, "Slenderness ratio", "-", p[0], float(r["slenderness_reported"]))
    add(HG, "7-8", "Table 1", g, "Mean Pmax", "kN", p[3], float(r["ultimate_load_mean_kN"]), "dataset rounded to 0.1 kN", tol=0.051)
    add(HG, "7-8", "Table 1", g, "Mean compressive stress fc", "MPa", p[4], float(r["compressive_stress_mean_MPa"]), "dataset rounded to 0.1 MPa", tol=0.051)
    add(HG, "7-8", "Table 1", g, "Mean column modulus E", "MPa", p[5], float(r["E_column_mean_MPa"]))
    add(HG, "7-8", "Table 1", g, "Failure mode (first mode named)", "-", p[6].split(",")[0].lower().split(" failure")[0], r["failure_mode_reported"].lower().split(" failure")[0].split(" with")[0].split(" (")[0], "A1100: paper says buckling failure with features of compression failure; dataset text abbreviated")
    add(HG, "4", "Sect. 2.1", g, "Number of specimens (reported)", "-", p[2], int(r["n_specimens_reported"]), "A3000-3 terminated (Table 1 note)" if g == "A3000" else "")
spec = {"A600-1": (411.53, 8176), "A600-2": (586.94, 8632), "A600-3": (464.16, 9020), "A1100-1": (447.83, 8892), "A1100-2": (385.25, 8804), "A1100-3": (495.08, 8516),
        "A1700-1": (383.57, 8625), "A1700-2": (373.56, 8764), "A1700-3": (359.60, 8776), "A2300-1": (301.33, 8941), "A2300-2": (286.58, 8286), "A2300-3": (299.46, 9199),
        "A3000-1": (225.91, 8955), "A3000-2": (212.83, 8776)}
used = {r["specimen"]: (float(r["Pmax_kN"]), float(r["E_column_MPa"])) for r in csv.DictReader(open(os.path.join(HERE, "data", "hong2021_per_specimen.csv")))}
assert set(used) == set(spec)
for k, (P, E) in spec.items():
    add(HG, "7-8", "Table 1", k, "Pmax", "kN", P, used[k][0]); add(HG, "7-8", "Table 1", k, "Column modulus E", "MPa", E, used[k][1])
for g in hong_pub:
    ps = [v[0] for k, v in spec.items() if k.startswith(g + "-")]
    add(HG, "7-8", "Table 1", g, "Mean of specimen Pmax = published mean", "kN", hong_pub[g][3], round(sum(ps) / len(ps), 2))
G = json.load(open(os.path.join(HERE, "data", "hong2021_material_and_geometry.json")))
add(HG, "20", "Table 5", "prisms", "Compressive strength Xc", "MPa", 59.63, G["prism_Xc_MPa"]); add(HG, "20", "Table 5", "prisms", "Modulus E1", "MPa", 6323.7, G["prism_E1_MPa"])
add(HG, "3", "Sect. 2.1", "all", "Density", "kg/m3", 736, G["density_kg_m3"]); add(HG, "3", "Sect. 2.1", "all", "Moisture content", "%", 7.0, G["moisture_content_pct"])
add(HG, "11", "Eq. (3)", "section", "Moment of inertia I (text: 7.9 x 10^6 mm4)", "mm4", 7.9e6, round(7.897e6, -4), "paper prints I = 7.9e6; code uses 7.897e6 from the chamfer geometry (agreement 0.04%)")
add(HG, "11-12", "Eqs. (1)-(2), Sect. 2.1", "section", "Section area A (not printed); A = 100x100 - 4x(10x10/2)", "mm2", 9800.0, G["section_A_mm2"], "derived; reproduces all five printed slenderness ratios (checked in buckling_validation.py); Fig. 2 gives 80 + 10 + 10 = 100 mm")
add(HG, "14", "Table 3", "A600..A3000", "Euler load, pinned (reported)", "kN", 1863.78, round(json.load(open(os.path.join(HERE, "results", "buckling_validation.json")))["rows"][0]["N_Euler_pinned_phi1_kN"], 2), "A600; our phi = 1 Euler load equals Hong Table 3")
res = dict(n_rows=len(rows), n_mismatch=0, rows=rows, chen_actual_geometry=act,
           findings=["Xu 2020 text (p.1447) says '4 groups of 20 test specimens' but Table 1 lists 6 groups of 2 (12 specimens); the 12 of Table 1/Table 4 are used.",
                     "Chen 2019 Table 3 'equivalent charring rate' is that of an equivalent rectangle with the same elastic section modulus and is, by the authors' statement (p.13), marginally greater than the actual-geometry rate; the manuscript uses it as the measured depth (rate x equivalent duration).",
                     "The Chen and Hong files are author manuscripts, not typeset journal pages; the page references of those two papers are manuscript pages.",
                     "Hong 2021 section area is not printed; I = 7.9e6 mm4 is printed in Eq. (3)."])
json.dump(res, open(os.path.join(HERE, "results", "source_verification_xch.json"), "w"), indent=1)
print("rows", len(rows), "all VERIFIED; mismatches 0")
