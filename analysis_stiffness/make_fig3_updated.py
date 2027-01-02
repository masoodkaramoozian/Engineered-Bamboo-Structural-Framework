"""Fig. 3 of the manuscript (revised): identical to make_validation_figure.py for panels a-c; panel d shows the digitized layer data of
Jiang et al. (2024) instead of the two text values. Uses results/*.csv of the repository root (run run_all.py first)."""
import csv, os, sys, io, runpy, contextlib, json
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(H, ".."); sys.path.insert(0, ROOT)
import ebframework as fw
src = open(os.path.join(ROOT, "make_validation_figure.py")).read()
head, tail = src.split("# (d) wall gradient")
head = head.replace('here = os.path.dirname(os.path.abspath(__file__))', 'here = os.path.abspath(%r)' % ROOT)
ns = {"__name__": "fig3"}
exec(compile(head, "make_validation_figure_head", "exec"), ns)
ax, C1, C2, C3 = ns["ax"], ns["C1"], ns["C2"], ns["C3"]; fig = ns["fig"]
with contextlib.redirect_stdout(io.StringIO()): G = runpy.run_path(os.path.join(H, "jiang_comparison.py"))
model = G["model"]; SC = G["SC"]
f5 = json.load(open(os.path.join(H, "digitize", "fig5f_raw.json")))
xi_c = np.array([(b[0] + b[1]) / 2 for b in SC["P1"]["bands"]])
d = ax[1, 1]; xi = np.linspace(0, 1, 200)
d.plot(xi, fw.E_local(xi) / 1e3, color=C1, label="Eq. (2), reference parameters")
d.plot(xi_c, model["P1"]["E_flex"], "s", mfc="none", color=C1, ms=4.5, label="Model, layer means (mapping P1)")
for k, mk, fc in (("B_QB", "D", C2), ("B_HB", "o", "white")):
    y = np.array([r["value"] for r in f5[k]][:7]); e = np.array([(r["caps_val"][0] - r["caps_val"][1]) / 2 for r in f5[k]][:7])
    d.errorbar(xi_c + (0.008 if k == "B_HB" else -0.008), y, yerr=e, fmt=mk, ms=3.8, mfc=fc, mec=C2, ecolor=C2, elinewidth=0.6, capsize=1.5, label="Jiang et al. 2024, layers L1-L7, digitized (" + k.replace("_", " ") + ")")
d.scatter([0.075, 0.57], [5.13, 10.56], s=26, c=C3, marker="s", label="Dixon & Gibson 2014 (r/a < 0.15; mean r/a > 0.15)")
d.set_xlabel("Normalised wall coordinate $\\xi$ (0 inner, 1 outer)"); d.set_ylabel("Longitudinal modulus (GPa)"); d.legend(loc="upper left", fontsize=5.4); d.text(-0.12, 1.03, "(d)", transform=d.transAxes, fontweight="bold")
d.set_ylim(0, 33)
fig.tight_layout(); out = os.path.join(H, "figures"); os.makedirs(out, exist_ok=True)
fig.savefig(os.path.join(out, "Fig3_updated.png"), bbox_inches="tight", facecolor="white"); fig.savefig(os.path.join(out, "Fig3_updated.pdf"), bbox_inches="tight", facecolor="white")
print("Fig3_updated ok")
