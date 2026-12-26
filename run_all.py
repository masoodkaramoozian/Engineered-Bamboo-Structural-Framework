"""Regenerate every computed result and figure from the transcribed inputs in data/ (and the typed tables inside the scripts),
then run the tests. Run from any directory:  python3 run_all.py
Order matters: connection_model writes data/connection_params.json (read by ebframework); source_verification_xch reads results/buckling_validation.json."""
import subprocess, sys, os
here = os.path.dirname(os.path.abspath(__file__))
for d in ("results", "out"): os.makedirs(os.path.join(here, d), exist_ok=True)
STEPS = ["connection_model.py", "source_verification.py", "ebframework.py", "validation_suite.py", "buckling_validation.py", "source_verification_xch.py",
         "buckling_specimens.py", "stiffness_sensitivity.py", "density_link_effects.py", "carbon_checks.py", "make_validation_figure.py", "figures.py",
         "tests/test_regression.py", "tests/test_reference_results.py"]
for s in STEPS:
    print(f"=== {s}", flush=True)
    r = subprocess.run([sys.executable, os.path.join(here, s)], cwd=here, stdout=None if s.startswith("tests") else subprocess.DEVNULL)
    if r.returncode:
        sys.exit(f"FAILED: {s}")
print("ALL STEPS OK")
