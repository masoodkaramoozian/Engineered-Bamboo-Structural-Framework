"""Regression / integrity tests. Run from package root: python3 tests/test_regression.py"""
import json, os, sys, csv, hashlib
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, root); os.chdir(root)
import connection_model as cm
ok = True
def chk(name, cond):
    global ok; print(("PASS " if cond else "FAIL ") + name); ok &= bool(cond)

def flat(d, p=""):
    if isinstance(d, dict):
        for k, v in d.items(): yield from flat(v, f"{p}/{k}")
    elif isinstance(d, list):
        for i, v in enumerate(d): yield from flat(v, f"{p}[{i}]")
    else: yield p, d
# 1. reported+original mode reproduces legacy v1 results exactly
a = dict(flat(json.load(open("legacy_v1/out/results.json"))))
b = dict(flat(json.load(open("out/results_reported_original.json"))))
skip = ("/settings", "/inputs")
diff = [k for k in a if not k.startswith(skip) and k in b and (abs(a[k]-b[k]) > 1e-9*max(1, abs(a[k])) if isinstance(a[k], (int, float)) and isinstance(b[k], (int, float)) else a[k] != b[k])]
missing = [k for k in a if not k.startswith(skip) and k not in b and not k.startswith(("/truss",))]
chk(f"v2(reported, original connection) == v1 results ({len(diff)} diffs)", not diff)
if diff: print(diff[:10])
# 3. split integrity
S = cm.SPLIT_SINGLE
chk("calibration/hold-out groups disjoint", not (set(S["C"]) & set(S["H"])))
chk("split covers groups 1-14", set(S["C"]) | set(S["H"]) == set(range(1, 15)))
chk("Wang cal/test series disjoint", not (set(cm.WANG_CAL) & set(cm.WANG_TEST)))
cal = [r for r in cm.load_single() if r["set"] == "C"]
chk("calibration set size 27", len(cal) == 27)
# 4. stored parameters == fresh calibration (calibration rows only)
par = json.load(open("data/connection_params.json"))["parameters"]
fp, _ = cm.fit_single(cal)
chk("stored parameters equal fresh calibration (1e-3)", all(abs(par[k]-fp[k]) < 1e-3*abs(par[k]) for k in ("f_v", "k_h", "alpha")))
# 5. results files present
for f in ("results/connection_validation.json", "results/buckling_validation.json", "results/density_link_effects.json", "results/connections_V2r.csv"):
    chk("exists " + f, os.path.exists(f))
# 6. v1 validation outputs unchanged (Table V2 original)
for f in ("connections_V2.csv", "fire_xu2020.csv", "fire_chen2019.csv", "gradient_validation.csv"):
    p1 = f"legacy_v1/results_v1/{f}"
    if os.path.exists(p1):
        chk("Table V2/validation unchanged: " + f, hashlib.sha256(open(p1,'rb').read()).digest() == hashlib.sha256(open("results/"+f,'rb').read()).digest())
sys.exit(0 if ok else 1)
