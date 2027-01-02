"""Re-run analysis_stiffness/run_stiffness_analysis.py and compare the regenerated analysis_stiffness/results with a snapshot of the
committed files (numeric values rel. tol. 1e-9, text identical). Requires run_all.py to have been run. Run from anywhere:
python3 tests/test_stiffness_analysis.py. The committed results are restored afterwards."""
import csv, json, os, shutil, subprocess, sys, tempfile
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); A = os.path.join(root, "analysis_stiffness"); RES = os.path.join(A, "results")
snap = os.path.join(tempfile.mkdtemp(), "results"); shutil.copytree(RES, snap)
def flat(d, p=""):
    if isinstance(d, dict):
        for k, v in d.items(): yield from flat(v, f"{p}/{k}")
    elif isinstance(d, list):
        for i, v in enumerate(d): yield from flat(v, f"{p}[{i}]")
    else: yield p, d
def load(p):
    if p.endswith(".json"): return dict(flat(json.load(open(p))))
    return {f"{i}/{k}": v for i, r in enumerate(csv.DictReader(open(p))) for k, v in r.items()}
def conv(x):
    try: return float(x)
    except (TypeError, ValueError): return x
def same(a, b):
    if a == b or (isinstance(a, float) and isinstance(b, float) and a != a and b != b): return True
    if isinstance(a, float) and isinstance(b, float): return abs(a - b) <= 1e-9 * max(1.0, abs(a))
    return False
ok = True; n = 0
try:
    subprocess.run([sys.executable, os.path.join(A, "run_stiffness_analysis.py")], check=True, stdout=subprocess.DEVNULL, cwd=root)
    for f in sorted(os.listdir(snap)):
        a, b = load(os.path.join(snap, f)), load(os.path.join(RES, f)); n += len(a)
        bad = [k for k in a if k not in b or not same(conv(a[k]), conv(b[k]))]
        if bad or set(b) - set(a): print("FAIL", f, bad[:3]); ok = False
finally:
    shutil.rmtree(RES); shutil.copytree(snap, RES)
print(("PASS" if ok else "FAIL"), "analysis_stiffness results:", len(os.listdir(snap)), "files,", n, "values")
sys.exit(0 if ok else 1)
