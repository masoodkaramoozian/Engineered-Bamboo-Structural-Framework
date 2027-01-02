"""Reproduces the stiffness audit and the Jiang et al. (2024) comparison (NOT part of archived release v1.0.0).
Order: digitize figures (only if the article figure images are supplied locally) -> original audit (unchanged) -> Jiang text-based comparison -> Jiang figure-based comparison -> updated Fig. 3.
Requires run_all.py to have been run once in the repository root (for results/*.csv used by Fig. 3a-c)."""
import subprocess, sys, os
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "digitize"); F5 = "../figure_sources/Jiang2024_Fig5_as_supplied.png"; F4 = "../figure_sources/Jiang2024_Fig4_as_supplied.png"
run = lambda args, cwd: subprocess.run([sys.executable, *args], cwd=cwd, check=True, stdout=subprocess.DEVNULL)
if os.path.exists(os.path.join(D, F5)) and os.path.exists(os.path.join(D, F4)):
    run(["digitize_fig5f.py", F5], D); run(["digitize_fig5f_errorbars.py", F5, "fig5f_raw.json"], D)
    run(["digitize_fig4a.py", F4], D); run(["digitize_fig4c.py", F4], D)
else:
    print("article figure images not present (see figure_sources/README.md): digitization skipped; using the committed raw pixel results in digitize/*.json")
for s in ("stiffness_audit_v2.py", "jiang_figures_comparison.py", "make_fig3_updated.py"): run([s], H)
print("stiffness analysis complete")
