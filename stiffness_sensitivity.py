"""stiffness_sensitivity.py -- consequences of the overpredicted reference modulus (linked E = 12.89 GPa for GLB and LVB).
Uses the EXISTING model unchanged. Only the modulus of GLB and LVB is replaced by a measured value; density (679 kg/m3, linked), strengths and all
other inputs stay as they are; PSB and GL24h are reported inputs and are not changed. No parameter is recalibrated.
Assumptions: (1) one modulus for GLB and LVB; (2) strengths are not reduced with the modulus (a lower modulus may accompany lower strength, which would make
the capacities below less conservative than shown); (3) the glulam alternative is sized for equal stiffness (volume proportional to E).
Writes results/stiffness_sensitivity.json and .csv. Run after ebframework.py."""
import csv, json, os
import ebframework as fw
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "results")
CASES = [("linked reference (Eq. 5a)", None), ("reported GLB (Table A1)", 11500.0), ("Wang et al. 2022, Table 2", 9096.0),
         ("Hong et al. 2021, mean column E", 8749.0), ("Tang et al. 2019, Table 2", 8115.0)]
_orig = fw.material
def run(E):
    def mat(prod, mode=None):
        m = _orig(prod, mode)
        if E is not None and prod in ("GLB", "LVB"): m["E"] = E
        return m
    fw.material = mat
    try:
        with fw.settings(density="linked", connection="revised"): R = fw.build_results()
        I = fw.INPUTS; gl = I["EF_A13"]["GL24h"][1] + I["EF_A4"]["GL24h"]
        be = gl * mat("GLB")["E"] / mat("GL24h")["E"] - I["EF_A4"]["GLB"]
    finally: fw.material = _orig
    return R, be
out = []
for lab, E in CASES:
    R, be = run(E)
    tr = {r["member"]: r for r in R["truss"]["rows"]}; pc = R["portal"]["column"]["weak axis, braced (K=1.0)"]; b = R["portal"]["beams"]
    ratio = {c: v["stored"] / v["g_stored"] for c, v in R["lca"].items()}; fr = {c: v["fossil"]["central"] / v["g_fossil"]["central"] for c, v in R["lca"].items()}
    out.append(dict(case=lab, E_MPa=R["materials"]["GLB"]["E"], E_vs_linked_pct=100 * (R["materials"]["GLB"]["E"] / 12887.0 - 1) if False else None,
                    TC6_lam_c=tr["TC6"]["lam_c"], TC6_mode=tr["TC6"]["mode"], TC6_Ncap_kN=tr["TC6"]["Ncap"], TC6_R=tr["TC6"]["R_member"],
                    D2_R_conn=tr["D2"]["R_conn"], D2_Fconn_kN=tr["D2"]["F_conn"], PSB_V2_R=tr["V2"]["R_member"],
                    portal_column_R=pc["R"], floor_beam_L_over=b["floor beam 250x800"]["span_over"], roof_beam_L_over=b["roof beam 200x600"]["span_over"],
                    gridshell_sigma_form=R["gridshell"]["sigma_form"], gridshell_reserve=R["gridshell"]["reserve"],
                    stored_ratio_truss=ratio["12 m truss roof"], stored_ratio_gridshell=ratio["18 m grid shell"], stored_ratio_portal=ratio["Two-storey portal frame"],
                    fossil_ratio_truss=fr["12 m truss roof"], fossil_ratio_gridshell=fr["18 m grid shell"], fossil_ratio_portal=fr["Two-storey portal frame"],
                    breakeven_GLB_kgCO2e_m3=be))
E0 = out[0]["E_MPa"]
for r in out: r["E_vs_linked_pct"] = 100 * (r["E_MPa"] / E0 - 1)
json.dump(dict(assumptions=__doc__, rows=out), open(os.path.join(RES, "stiffness_sensitivity.json"), "w"), indent=1)
with open(os.path.join(RES, "stiffness_sensitivity.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
if __name__ == "__main__":
    for r in out: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
