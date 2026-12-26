"""Compare the freshly regenerated results/*.json|csv and out/results*.json with reference_results/, the files produced when the
manuscript numbers were generated (submitted version). Run from the package root after run_all.py steps: python3 tests/test_reference_results.py
Numeric values must agree to a relative tolerance of 1e-9; text values must be identical. Keys that hold settings/paths are not compared."""
import csv, json, os, sys
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(root)
REF = "reference_results"; ok = True; nfiles = 0; nvals = 0
def flat(d, p=""):
    if isinstance(d, dict):
        for k, v in d.items(): yield from flat(v, f"{p}/{k}")
    elif isinstance(d, list):
        for i, v in enumerate(d): yield from flat(v, f"{p}[{i}]")
    else: yield p, d
def same(a, b):
    if a == b: return True   # identical values, including inf
    if isinstance(a, float) and isinstance(b, float) and a != a and b != b: return True   # NaN (not applicable) in both
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool): return abs(a - b) <= 1e-9 * max(1.0, abs(a))
    return a == b
def load(p):
    if p.endswith(".json"): return dict(flat(json.load(open(p))))
    return {f"{i}/{k}": v for i, r in enumerate(csv.DictReader(open(p))) for k, v in r.items()}
for sub in ("results", "out"):
    for f in sorted(os.listdir(f"{REF}/{sub}")):
        a, b = load(f"{REF}/{sub}/{f}"), load(f"{sub}/{f}") if os.path.exists(f"{sub}/{f}") else None
        nfiles += 1
        if b is None: print("FAIL missing", f"{sub}/{f}"); ok = False; continue
        def conv(x):
            try: return float(x)
            except (TypeError, ValueError): return x
        bad = [k for k in a if k not in b or not same(conv(a[k]), conv(b[k]))]
        nvals += len(a)
        if bad: ok = False; print("FAIL", f"{sub}/{f}", len(bad), "differences, e.g.", bad[:3])
print(("PASS" if ok else "FAIL"), f"regenerated results equal the reference results ({nfiles} files, {nvals} values)")
sys.exit(0 if ok else 1)
