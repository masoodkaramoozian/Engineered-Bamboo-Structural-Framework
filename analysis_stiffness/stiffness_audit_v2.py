"""Extended audit: runs the ORIGINAL stiffness_audit.py unchanged, then the Jiang 2024 natural-wall comparison."""
import runpy, os, io, contextlib
H = os.path.dirname(os.path.abspath(__file__))
with contextlib.redirect_stdout(io.StringIO()): runpy.run_path(os.path.join(H, "stiffness_audit.py"))
runpy.run_path(os.path.join(H, "jiang_comparison.py"))
