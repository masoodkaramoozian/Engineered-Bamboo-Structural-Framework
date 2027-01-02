"""Fig. 10 of the manuscript: predicted versus measured, from results/*.csv (run validation_suite.py first)."""
import csv, os, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import ebframework as fw
here = os.path.dirname(os.path.abspath(__file__)); res = os.path.join(here, "results")
rd = lambda n: list(csv.DictReader(open(os.path.join(res, n))))
C1, C2, C3, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#1f1f1c", "#6b6b66", "#e1e0d9"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": "#c3c2b7", "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.fontsize": 7, "savefig.dpi": 600})
fig, ax = plt.subplots(2, 2, figsize=(7.48, 6.2))
# (a) charring depth
a = ax[0, 0]; x = rd("fire_xu2020.csv"); c = rd("fire_chen2019.csv")
a.scatter([float(r["measured_mm"]) for r in x], [float(r["predicted_mm"]) for r in x], s=14, c=C1, label="Xu et al. 2020, 1-sided (n = 12)")
lb = [r for r in c if r["material"] == "L"]; sb = [r for r in c if r["material"] == "S"]
a.scatter([float(r["depth_meas_equiv"]) for r in lb], [float(r["depth_pred"]) for r in lb], s=18, c=C3, marker="s", label="Chen et al. 2019, laminated, 3-sided (n = 4)")
a.scatter([float(r["depth_meas_equiv"]) for r in sb], [float(r["depth_pred"]) for r in sb], s=22, c=C2, marker="^", label="Chen et al. 2019, scrimber, 3-sided (n = 3)")
l = np.array([5, 70]); a.plot(l, l, color=INK, lw=0.8); a.fill_between(l, 0.85 * l, 1.15 * l, color="#999", alpha=0.15, lw=0)
a.set_xlim(5, 70); a.set_ylim(5, 70); a.set_xlabel("Measured charring depth (mm)"); a.set_ylabel("Predicted, Eqs. (11)-(12) (mm)"); a.legend(loc="upper left"); a.text(-0.12, 1.03, "(a)", transform=a.transAxes, fontweight="bold")
# (b) residual capacity
b = ax[0, 1]
for r in c:
    if r["P_meas"]:
        b.scatter(float(r["P_meas"]), float(r["P_pred"]), s=24, c=C3 if r["material"] == "L" else C2, marker="s" if r["material"] == "L" else "^")
        b.annotate(r["specimen"], (float(r["P_meas"]), float(r["P_pred"])), xytext=(3, -8), textcoords="offset points", fontsize=6)
l = np.array([10, 110]); b.plot(l, l, color=INK, lw=0.8); b.fill_between(l, 0.85 * l, 1.15 * l, color="#999", alpha=0.15, lw=0)
b.set_xlim(10, 110); b.set_ylim(10, 110); b.set_xlabel("Measured post-fire ultimate load (kN)"); b.set_ylabel("Predicted: R x control capacity (kN)"); b.text(-0.12, 1.03, "(b)", transform=b.transAxes, fontweight="bold")
# (c) connections
cc = ax[1, 0]; k = rd("connections_V2.csv")
for lab, col, mk, sel in (("Tang et al. 2019, single bolt (n = 42)", C1, "o", [r for r in k if r["config"] == "single bolt"]),
                          ("Tang et al. 2019, two bolts (n = 21)", C3, "s", [r for r in k if r["config"].startswith("two")]),
                          ("Wang et al. 2022, perpendicular (n = 9 groups)", C2, "^", [r for r in k if r["source"].startswith("Wang")])):
    cc.scatter([float(r["meas_kN"]) for r in sel], [float(r["pred_kN"]) for r in sel], s=12, c=col, marker=mk, label=lab)
emb = [r for r in k if r["source"] == "Tang 2019"]
cc.scatter([float(r["meas_kN"]) for r in emb], [float(r["F_emb_kN"]) for r in emb], s=10, facecolors="none", edgecolors="#555", linewidths=0.5, label="Eq. (S2) alone (Tang, n = 63)")
l = np.array([5, 70]); cc.plot(l, l, color=INK, lw=0.8); cc.plot(l, 0.5 * l, color=MUTED, lw=0.6, ls="--"); cc.plot(l, 2 * l, color=MUTED, lw=0.6, ls="--")
cc.set_xscale("log"); cc.set_yscale("log"); cc.set_xlim(8, 60); cc.set_ylim(1.5, 60); cc.set_xlabel("Measured capacity (kN)"); cc.set_ylabel("Predicted capacity (kN)")
cc.legend(loc="upper left", fontsize=6.2)
import matplotlib.ticker
from matplotlib.ticker import ScalarFormatter
for axx in (cc.xaxis, cc.yaxis):
    axx.set_major_formatter(ScalarFormatter()); axx.set_minor_formatter(matplotlib.ticker.NullFormatter())
cc.set_xticks([10, 20, 40, 60]); cc.set_yticks([2, 5, 10, 20, 40, 60]); cc.text(-0.12, 1.03, "(c)", transform=cc.transAxes, fontweight="bold")
# (d) wall gradient
d = ax[1, 1]; xi = np.linspace(0, 1, 200); d.plot(xi, fw.E_local(xi) / 1e3, color=C1, label="Eq. (2), reference parameters")
d.scatter([0.5 * (1 - 0.8 / 7) * 0 + (0.9 - 0.5 * 0.8 / 7), 0.1 + 0.5 * 0.8 / 7], [25.6, 3.8], s=26, c=C2, marker="D", label="Jiang et al. 2024, L1 / L7 (bending)")
d.scatter([0.075, 0.57], [5.13, 10.56], s=26, c=C3, marker="s", label="Dixon & Gibson 2014 (r/a < 0.15; mean r/a > 0.15)")
d.set_xlabel("Normalised wall coordinate $\\xi$ (0 inner, 1 outer)"); d.set_ylabel("Longitudinal modulus (GPa)"); d.legend(loc="upper left", fontsize=6.2); d.text(-0.12, 1.03, "(d)", transform=d.transAxes, fontweight="bold")
fig.tight_layout(); fig.savefig(os.path.join(res, "Fig10.png"), bbox_inches="tight", facecolor="white"); fig.savefig(os.path.join(res, "Fig10.pdf"), bbox_inches="tight", facecolor="white")
print("Fig10 ok")
