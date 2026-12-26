"""Break-even factors and net-carbon views of the manuscript (Section 4.7, Table 5), computed from ebframework.py.
Run after ebframework.py (reads out/results.json for the case-study volumes via lca_case)."""
import json, os, ebframework as fw
I = fw.INPUTS
R = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "results.json")))
print("Break-even cradle-to-gate factor (density-linked moduli for GLB and LVB) EF_A1-3 [kg CO2e/m3] at which bamboo and glulam fossil emissions are equal")
gl = I["EF_A13"]["GL24h"][1] + I["EF_A4"]["GL24h"]
be = {}
for p in ("GLB", "LVB", "PSB"):
    Er = fw.material(p)["E"] / fw.material("GL24h")["E"]                       # volume ratio bamboo/glulam at equal stiffness: Vg = V*Er
    be[p] = gl * Er - I["EF_A4"][p]                        # (EF + A4_p) V = (EF_gl + A4_gl) Vg
    print(f"  {p}: {be[p]:.1f}")
print("\nTable 5 quantities (per m2 of plan or floor area)")
rows = {}
for case, v in R["lca"].items():
    f, g = v["fossil"]["central"], v["g_fossil"]["central"]
    rows[case] = dict(V=v["V"], g_V=v["g_V"], stored=v["stored"], g_stored=v["g_stored"], fossil=f, g_fossil=g,
                      fossil_low=v["fossil"]["low"], fossil_high=v["fossil"]["high"], net_i=f - v["stored"], g_net_i=g - v["g_stored"],
                      D=v["D"], g_D=v["g_D"], net_ii_D=f - v["D"], g_net_ii_D=g - v["g_D"], stored_ratio=v["stored"] / v["g_stored"])
    r = rows[case]
    print(f"  {case}: V {r['V']:.4f} (GL {r['g_V']:.4f}) m3; stored {r['stored']:.1f} vs {r['g_stored']:.1f}; fossil {r['fossil']:.2f} "
          f"({r['fossil_low']:.1f}-{r['fossil_high']:.1f}) vs {r['g_fossil']:.2f}; net(i) {r['net_i']:.1f} vs {r['g_net_i']:.1f}; "
          f"D {r['D']:.2f} vs {r['g_D']:.2f}; fossil-D {r['net_ii_D']:.2f} vs {r['g_net_ii_D']:.2f}; stored ratio {r['stored_ratio']:.2f}")
os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"), exist_ok=True)
json.dump(dict(break_even=be, table5=rows), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "carbon_checks.json"), "w"), indent=1)
