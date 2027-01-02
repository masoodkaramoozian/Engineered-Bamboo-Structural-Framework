"""figures.py -- regenerates every manuscript figure from the package results (version 2).
Run order: ebframework.py, connection_model.py, buckling_validation.py, validation_suite.py, make_validation_figure.py, figures.py
-> out/Fig*.png (600 dpi) and .pdf (vector).  Fig. 10 is produced by make_validation_figure.py; Figs. 11-12 are new in version 2."""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, FancyBboxPatch, FancyArrowPatch, Circle
import csv
import ebframework as fw

OUT = fw.OUT
R = json.load(open(os.path.join(OUT, "results.json")))
I = fw.INPUTS

C1, C2, C3 = "#2a78d6", "#eb6834", "#1baf7a"     # validated categorical slots 1-3
INK, MUTED, GRID, AXIS = "#1f1f1c", "#6b6b66", "#e1e0d9", "#c3c2b7"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "axes.edgecolor": AXIS,
    "axes.linewidth": 0.8, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "axes.axisbelow": True, "xtick.color": MUTED, "ytick.color": MUTED, "axes.labelcolor": INK,
    "text.color": INK, "legend.frameon": False, "lines.linewidth": 1.6, "savefig.dpi": 600,
    "axes.spines.top": False, "axes.spines.right": False,
})
W2, W1 = 7.48, 3.54

def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".png"), bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight", facecolor="white")
    plt.close(fig)

def tag(ax, s):
    ax.text(-0.02, 1.04, s, transform=ax.transAxes, fontweight="bold", fontsize=9, ha="right", va="bottom")

# ---------------------------------------------------------------- Fig 1
def fig1():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 3.0), gridspec_kw={"width_ratios": [1, 1.25]})
    Ro, Ri = 50.0, 40.0
    rng = np.random.default_rng(3)
    a.add_patch(Wedge((0, 0), Ro, 0, 360, width=Ro - Ri, facecolor="#f4ecd8", edgecolor=AXIS, lw=0.8))
    # vascular bundles: acceptance sampling with density proportional to Vf(xi)
    pts = []
    while len(pts) < 2600:
        r = math.sqrt(rng.uniform(Ri**2, Ro**2)); th = rng.uniform(0, 2*math.pi)
        xi = (r - Ri) / (Ro - Ri)
        if rng.uniform() < fw.Vf(xi) / I["Vf_o"]:
            pts.append((r*math.cos(th), r*math.sin(th), xi))
    P = np.array(pts)
    a.scatter(P[:, 0], P[:, 1], s=1.2 + 1.8*(1 - P[:, 2]), color="#6b5a2e", linewidths=0)
    a.set_aspect("equal"); a.set_xlim(-56, 56); a.set_ylim(-56, 56); a.axis("off")
    a.annotate("", xy=(Ro, 0), xytext=(Ri, 0), arrowprops=dict(arrowstyle="<->", lw=0.7, color=INK))
    a.text(Ro + 1.5, 0, "t", ha="left", va="center", fontsize=7)
    a.annotate("inner surface (ξ = 0)", xy=(-Ri*0.70, -Ri*0.70), xytext=(-56, -56), fontsize=7,
               arrowprops=dict(arrowstyle="-", lw=0.6, color=MUTED))
    a.annotate("outer surface (ξ = 1)", xy=(Ro*0.70, Ro*0.70), xytext=(8, 56), fontsize=7,
               arrowprops=dict(arrowstyle="-", lw=0.6, color=MUTED))
    a.text(0, 0, "Moso culm, Do = 100 mm\nschematic: bundle\ndensity ∝ Vf(ξ), Eq. (1)", ha="center", va="center", fontsize=6.6, color=MUTED)
    tag(a, "(a)")
    xi = np.linspace(0, 1, 200)
    for n, c in zip((1, 2, 3), (C1, C2, C3)):
        b.plot(xi, fw.E_local(xi, n=n) / 1000, color=c, label=f"n = {n:g}")
    b.axvspan(*I["xi_keep"], color="#eeeeea", zorder=0, lw=0)
    b.text(0.5, 7.2, "portion retained in engineered strips", ha="center", fontsize=7, color=MUTED)
    b.set_xlabel("Normalised wall coordinate ξ = (r − Ri)/t  (–)")
    b.set_ylabel("Local longitudinal modulus E(ξ)  (GPa)")
    b.set_xlim(0, 1); b.set_ylim(6, 26)
    b2 = b.secondary_yaxis("right", functions=(lambda E: (E*1000 - I["Em"])/(I["Ef"]-I["Em"]),
                                               lambda v: (v*(I["Ef"]-I["Em"]) + I["Em"])/1000))
    b2.set_ylabel("Fibre volume fraction Vf (–)"); b2.tick_params(colors=MUTED)
    b.legend(loc="upper left", title="Gradation exponent", title_fontsize=7.5)
    tag(b, "(b)")
    fig.tight_layout(); save(fig, "Fig1")

# ---------------------------------------------------------------- Fig 2
def fig2():
    fig, ax = plt.subplots(figsize=(W2, 3.6)); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 60)
    def box(x, y, w, h, title, body, fc):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=AXIS, lw=0.8))
        ax.text(x + w/2, y + h - 2.2, title, ha="center", va="top", fontweight="bold", fontsize=7.3)
        ax.text(x + w/2, y + h - 6.6, body, ha="center", va="top", fontsize=6.9, color=INK, linespacing=1.35)
    def arrow(x1, y1, x2, y2, lab=None, lx=0, ly=0):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=8, lw=0.9, color=INK))
        if lab: ax.text((x1+x2)/2 + lx, (y1+y2)/2 + ly, lab, ha="center", va="center", fontsize=6.6, color=MUTED,
                        bbox=dict(fc="white", ec="none", pad=0.6))
    top = [("1 Cellular", "Vf(ξ), Ef, Em, ρf, ρm\nEqs. (1)–(3)"),
           ("2 Culm wall", "E_ax, E_fl, ρ_culm\nEq. (4a,b)"),
           ("3 Engineered section", "Lamina Ek, E_L, ρ_prod\nEq. (5)"),
           ("4 Structural system", "Truss · grid shell ·\nportal frame")]
    for i, (t, bd) in enumerate(top):
        box(1.5 + i*24.8, 40, 22.2, 16, t, bd, "#f6f5f1")
        if i < 3: arrow(24.4 + i*24.8, 48, 25.6 + i*24.8, 48)
    mods = [("Stability", "Eqs. (6)–(8)\ninput: E_L, f_c", C1),
            ("Connections", "Eqs. (9)–(10)\ninput: ρ → f_h (assumed)", C1),
            ("Fire", "Eqs. (11)–(12)\ninput: ρ → β", C2),
            ("Moisture", "Eqs. (13)–(14)\ninput: D_m (product)", C3),
            ("Carbon", "Eqs. (15)–(16)\ninput: ρ, V → m_bio", C3)]
    for i, (t, bd, c) in enumerate(mods):
        x = 1.5 + i*19.6
        ax.add_patch(FancyBboxPatch((x, 6), 17.2, 15, boxstyle="round,pad=0.4,rounding_size=1.2", fc="white", ec=c, lw=1.4))
        ax.text(x + 8.6, 18.6, t, ha="center", va="top", fontweight="bold", fontsize=7.6)
        ax.text(x + 8.6, 13.8, bd, ha="center", va="top", fontsize=6.8, linespacing=1.35)
        ax.add_patch(FancyArrowPatch((x + 8.6, 38.6), (x + 8.6, 21.8), arrowstyle="-|>", mutation_scale=8, lw=0.7,
                                     color=MUTED, linestyle=(0, (3, 2))))
    ax.text(50, 30.5, "State variables E and ρ: calculated from Vf for GLB and LVB; reported inputs for PSB (set by densification) and GL24h",
            ha="center", fontsize=7, color=INK, bbox=dict(fc="white", ec="none", pad=1))
    ax.text(50, 1.2, "Moisture is linked through k_mod(M) to the mechanical module; D_m is a product-level input (not yet derived from Vf).",
            ha="center", fontsize=6.8, color=MUTED)
    save(fig, "Fig2")

# ---------------------------------------------------------------- Fig 3
def fig3():
    T = R["truss"]; nodes = T["nodes"]; F = T["forces_kN"]
    fig, ax = plt.subplots(figsize=(W2, 2.9)); ax.set_aspect("equal"); ax.axis("off")
    for m, a, b, grp in T["members"]:
        (x1, y1), (x2, y2) = nodes[a], nodes[b]; N = F[m]
        if abs(N) < 0.5:
            c, ls = MUTED, (0, (2, 2))
        else:
            c, ls = (C1, "-") if N > 0 else (C2, "-")
        lw = 1.0 + 2.2 * abs(N) / 83
        ax.plot([x1, x2], [y1, y2], color=c, lw=lw, ls=ls, solid_capstyle="round", zorder=2)
        xm, ym = (x1+x2)/2, (y1+y2)/2
        off = (0, -0.28) if grp == "bottom chord" else ((0, 0.22) if grp == "top chord" else (0.0, 0))
        ax.text(xm + off[0], ym + off[1], f"{m}\n{N:+.1f}", ha="center", va="center", fontsize=6.0, color=INK,
                bbox=dict(fc="white", ec="none", pad=0.4), zorder=3)
    for k, (x, y) in nodes.items():
        ax.add_patch(Circle((x, y), 0.07, fc="white", ec=INK, lw=0.8, zorder=4))
    for i in range(1, 6):
        x, y = nodes[f"T{i}"]
        ax.annotate("", xy=(x, y + 0.12), xytext=(x, y + 0.62), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=INK))

    ax.plot([-0.25, 0.25, 0, -0.25], [-0.35, -0.35, -0.05, -0.35], color=INK, lw=0.8)
    ax.add_patch(Circle((12, -0.2), 0.14, fc="white", ec=INK, lw=0.8))
    ax.annotate("", xy=(12, -0.65), xytext=(0, -0.65), arrowprops=dict(arrowstyle="<->", lw=0.6, color=MUTED))
    ax.text(6, -0.85, f"span 12.0 m (6 × 2.0 m panels), rise 2.4 m; nodal ULS loads 12.3 kN (q = {T['q_kN_per_m']:.2f} kN/m on plan, trusses at 3.0 m)", ha="center", va="top", fontsize=7, color=MUTED)
    ax.plot([], [], color=C1, lw=2, label="tension (kN, +)"); ax.plot([], [], color=C2, lw=2, label="compression (kN, −)")
    ax.plot([], [], color=MUTED, lw=1, ls=(0, (2, 2)), label="zero-force member")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02), ncol=1)
    ax.text(12.4, 3.45, "Top/bottom chords: GLB 120×200\nDiagonals: PSB 100×100\nVerticals: PSB 80×80\nWeb ends: 2 × M12 (8.8), steel sleeve",
            ha="right", va="top", fontsize=6.8, color=INK)
    ax.set_xlim(-0.6, 12.6); ax.set_ylim(-1.2, 3.5)
    save(fig, "Fig3")

# ---------------------------------------------------------------- Fig 4
def fig4():
    fig, ax = plt.subplots(figsize=(W1 * 1.35, 2.9))
    lam = np.linspace(10, 140, 400)
    for prod, c in (("GLB", C1), ("PSB", C2)):
        p = fw.material(prod)
        sig = [fw.buckling(p["E"], p["fc"], 1.0, 1.0, l)[0] for l in lam]
        src = "calc." if p["E_source"].startswith("calc") else "rep."
        ax.plot(lam, sig, color=c, label=f"{prod}: E = {p['E']/1000:.1f} GPa ({src}), f_c = {p['fc']:.0f} MPa")
        lc = math.pi * math.sqrt(2 * I["phi"] * p["E"] / p["fc"])
        ax.axvline(lc, color=c, lw=0.7, ls=(0, (3, 2)))
    pts = []
    for r in R["truss"]["rows"]:
        if r["lam"] == r["lam"]:   # not nan
            pts.append((r["lam"], r["Ncap"]*1e3/(r["b"]*r["h"]), f"{r['member']} ({r['product']})" if r["product"]=="PSB" else f"{r['member']} (GLB) and portal column (GLB)", C1 if r["product"]=="GLB" else C2))
    col = R["portal"]["column"]["weak axis, braced (K=1.0)"]

    for x, y, lab, c in pts:
        ax.plot(x, y, "o", ms=5, mfc=c, mec="white", mew=1.2, zorder=5)
        ax.annotate(lab, (x, y), xytext=(6, 6) if "PSB" in lab else (-4, -16), textcoords="offset points", fontsize=6.6, ha="left" if "PSB" in lab else "right")
    lcg = math.pi * math.sqrt(2 * I["phi"] * fw.material("GLB")["E"] / I["GLB"]["fc"])
    ax.text(lcg + 0.5, 6, f"λc(GLB) ≈ {lcg:.0f}", fontsize=6.6, color=MUTED, ha="left")
    ax.text(25, 30, "Johnson\n(inelastic, Eq. 8)", fontsize=6.6, color=MUTED, ha="center")
    ax.text(110, 40, "Euler with φ\n(elastic, Eq. 7)", fontsize=6.6, color=MUTED, ha="center")
    ax.set_xlabel("Slenderness KL/r_g  (–)"); ax.set_ylabel("Mean buckling stress  (MPa)")
    ax.set_xlim(10, 140); ax.set_ylim(0, 80); ax.legend(loc="upper right")
    save(fig, "Fig4")

# ---------------------------------------------------------------- Fig 5
def fig5():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.8))
    rho = np.linspace(550, 1150, 200)
    a.plot(rho, [fw.beta_of_rho(r)[0] for r in rho], color=C1, label="Eq. (12), one-sided")
    for (r, bb), lab, src in zip(I["beta_ref"], ("laminated bamboo", "bamboo scrimber"),
                                 ("Xu et al., 2020", "Xu et al., 2018")):
        a.plot(r, bb, "o", ms=6, mfc=C2, mec="white", mew=1.2, zorder=5)
        a.annotate(f"{lab}\n({src})", (r, bb), xytext=(8, 6), textcoords="offset points", fontsize=6.0)
    rlo, rhi = R["fire"]["rho_GLB_range"]
    a.axvspan(rlo, rhi, color="#eeeeea", lw=0, zorder=0); a.text(0.5*(rlo+rhi), 0.335, "GLB calc.\nP5–P95", ha="center", fontsize=6.0, color=MUTED)
    a.plot(R["fire"]["rho_GLB_used"], R["fire"]["beta_GLB_central"], "s", ms=5, mfc=C3, mec="white", mew=1.0, zorder=6)
    a.annotate("calculated\nGLB density", (R["fire"]["rho_GLB_used"], R["fire"]["beta_GLB_central"]), xytext=(10, 8), textcoords="offset points", fontsize=6.0)
    g3, p3 = I["beta_3side_GLB"], I["beta_3side_PSB"]
    a.text(0.98, 0.03, f"Three-sided beam tests (Chen et al., 2019),\nnot plotted against density: laminated\n{g3[0]:.2f}–{g3[1]:.2f}, scrimber {p3[0]:.2f}–{p3[1]:.2f} mm/min",
           transform=a.transAxes, ha="right", va="bottom", fontsize=5.6, color=INK,
           bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=AXIS, lw=0.6))
    a.set_xlabel("Density ρ  (kg/m³)"); a.set_ylabel("Notional charring rate β  (mm/min)")
    a.set_ylim(0.3, 1.15); a.set_xlim(540, 1300); a.legend(loc="upper right", fontsize=6.4); tag(a, "(a)")
    t = np.linspace(0, 90, 181)
    blo, bhi = R["fire"]["beta_GLB_range"]
    def ratios(bb, hh, beta, sides):
        out = []
        for ti in t:
            dr = beta*ti + I["d0"]*min(ti/20.0, 1.0)
            h1 = max(hh - dr, 0); b1 = max(bb - 2*dr, 0) if sides == 3 else bb
            out.append((b1/bb)*(h1/hh)**2)
        return np.array(out)
    b3lo, b3hi = R["fire"]["beta_3side_GLB"]
    for (bb, hh), c in (((120, 200), C1), ((200, 400), C2)):
        for sides, ls in ((1, "-"), (3, (0, (4, 2)))):
            if sides == 1:
                lo, hi, mid = ratios(bb, hh, bhi, 1), ratios(bb, hh, blo, 1), ratios(bb, hh, R["fire"]["beta_GLB_central"], 1)
            else:
                lo, hi, mid = ratios(bb, hh, b3hi, 3), ratios(bb, hh, b3lo, 3), ratios(bb, hh, 0.5*(b3lo+b3hi), 3)
            b.fill_between(t, lo, hi, color=c, alpha=0.15, lw=0)
            b.plot(t, mid, color=c, ls=ls, label=f"{bb}×{hh}, {'one' if sides==1 else 'three'}-sided")
    b.set_xlabel("ISO 834 exposure time  (min)"); b.set_ylabel("Residual moment / ambient  (–)")
    b.set_xlim(0, 90); b.set_ylim(0, 1.02); b.set_xticks([0, 30, 60, 90]); b.legend(loc="lower left"); tag(b, "(b)")
    fig.tight_layout(); save(fig, "Fig5")

# ---------------------------------------------------------------- Fig 6
def fig6():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.7))
    L = I["L_half"]/1000; D = I["D_central"]; M0, Mi = I["M0"], I["Minf"]
    x = np.linspace(0, L, 100)
    for days, c in zip((3, 10, 30, 90), (C1, C2, C3, MUTED)):
        Mx = [M0 + (Mi - M0)*fw.profile(xx, days*86400, D, L) for xx in x]
        a.plot(x*1000, Mx, color=c, label=f"{days} d")
    a.set_xlabel("Depth from exposed face  (mm)"); a.set_ylabel("Moisture content  (%)")
    a.set_xlim(0, 20); a.set_ylim(9.5, 15.5); a.legend(loc="lower left", title="D_m = 1.0×10⁻¹⁰ m²/s", title_fontsize=7)
    a.text(19.5, 9.8, "mid-plane", ha="right", fontsize=6.6, color=MUTED); tag(a, "(a)")
    td = np.linspace(0, 120, 241)
    for Dv, c in zip((0.5e-10, 1.0e-10, 2.0e-10), (C1, C2, C3)):
        Mavg = [Mi - (Mi - M0)*fw.frac_remaining(tt*86400, Dv, L) if tt > 0 else M0 for tt in td]
        b.plot(td, Mavg, color=c, label=f"D_m = {Dv*1e10:.1f}×10⁻¹⁰ m²/s")
    b.axhline(M0 + 0.9*(Mi - M0), color=MUTED, lw=0.7, ls=(0, (3, 2)))
    b.text(118, M0 + 0.9*(Mi - M0) - 0.35, "90 % of change", ha="right", fontsize=6.6, color=MUTED)
    b.set_xlabel("Time after 65 → 85 % RH step  (days)"); b.set_ylabel("Mean moisture content  (%)")
    b.set_xlim(0, 120); b.set_ylim(9.5, 15.5); b.legend(loc="lower right"); tag(b, "(b)")
    fig.tight_layout(); save(fig, "Fig6")

# ---------------------------------------------------------------- Fig 7
def fig7():
    mc = R["mc"]; keys = mc["keys"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 3.3), gridspec_kw={"width_ratios": [1, 1.1]})
    E = np.array(mc["samples"]["E_fl"])/1000
    a.hist(E, bins=40, color=C1, edgecolor="white", linewidth=0.4)
    s = mc["summary"]["E_fl"]
    for v, lab in ((s["p5"], "5th"), (s["mean"], "mean"), (s["p95"], "95th")):
        a.axvline(v/1000, color=INK, lw=0.7, ls=(0, (3, 2)) if lab != "mean" else "-")
        a.text(v/1000, a.get_ylim()[1]*0.97 if lab != "mean" else a.get_ylim()[1]*0.88, f" {lab}\n {v/1000:.1f}", fontsize=6.6, va="top")
    a.set_xlabel("Culm flexural modulus E_fl  (GPa)"); a.set_ylabel("Count (4000 samples)"); tag(a, "(a)")
    lab = {"Vf_i": "Vf,i (inner)", "Vf_o": "Vf,o (outer)", "n": "n (gradation)", "Ef": "Ef (fibre)", "Em": "Em (matrix)"}
    y = np.arange(len(keys))
    v1 = [mc["spearman"]["E_fl"][k] for k in keys]; v2 = [mc["spearman"]["N_topchord"][k] for k in keys]; v3 = [mc["spearman"]["rho_strip"][k] for k in keys]
    b.barh(y - 0.27, v1, height=0.25, color=C1, label="E_fl (culm)")
    b.barh(y, v2, height=0.25, color=C2, label="Top-chord capacity (E calculated)")
    b.barh(y + 0.27, v3, height=0.25, color=C3, label="Calculated density ρ (β: −, F_B, CO₂ stored: +)")
    for yy, a1, a2, a3 in zip(y, v1, v2, v3):
        for off, v in ((-0.27, a1), (0, a2), (0.27, a3)):
            b.text(v + (0.02 if v >= 0 else -0.02), yy + off, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=6.0)
    b.set_yticks(y); b.set_yticklabels([lab[k] for k in keys]); b.axvline(0, color=AXIS, lw=0.8)
    b.set_xlim(-1.0, 1.15); b.set_xlabel("Spearman rank correlation  (–)"); b.legend(loc="upper center", bbox_to_anchor=(0.5,-0.22), ncol=1, fontsize=6.0, frameon=False); tag(b, "(b)")
    b.invert_yaxis()
    fig.tight_layout(); save(fig, "Fig7")

# ---------------------------------------------------------------- Fig 8
def fig8():
    L = R["lca"]; cases = list(L)
    LBL = ["12 m truss\nroof", "18 m grid\nshell", "Two-storey\nportal frame"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.8))
    x = np.arange(len(cases)); w = 0.36
    fb = [L[c]["fossil"]["central"] for c in cases]; fg = [L[c]["g_fossil"]["central"] for c in cases]
    eb = [[L[c]["fossil"]["central"] - L[c]["fossil"]["low"] for c in cases], [L[c]["fossil"]["high"] - L[c]["fossil"]["central"] for c in cases]]
    eg = [[L[c]["g_fossil"]["central"] - L[c]["g_fossil"]["low"] for c in cases], [L[c]["g_fossil"]["high"] - L[c]["g_fossil"]["central"] for c in cases]]
    a.bar(x - w/2 - 0.01, fb, w, color=C1, label="Engineered bamboo", yerr=eb, error_kw=dict(lw=0.8, capsize=2, ecolor=INK))
    a.bar(x + w/2 + 0.01, fg, w, color="white", edgecolor=MUTED, hatch="////", lw=0.8, label="Glulam GL24h (equal stiffness)",
          yerr=eg, error_kw=dict(lw=0.8, capsize=2, ecolor=INK))
    a.set_xticks(x); a.set_xticklabels(LBL); a.set_ylabel("Fossil GWP, A1–A4  (kg CO₂e/m²)")
    a.legend(loc="upper left"); a.grid(axis="x", visible=False); tag(a, "(a)")
    sb = [L[c]["stored"] for c in cases]; sg = [L[c]["g_stored"] for c in cases]
    b.bar(x - w/2 - 0.01, sb, w, color=C3, label="Engineered bamboo")
    b.bar(x + w/2 + 0.01, sg, w, color="white", edgecolor=MUTED, hatch="////", lw=0.8, label="Glulam GL24h (equal stiffness)")
    for xx, v in zip(x, sb): b.text(xx - w/2, v + 1, f"{v:.0f}", ha="center", fontsize=6.6)
    for xx, v in zip(x, sg): b.text(xx + w/2, v + 1, f"{v:.0f}", ha="center", fontsize=6.6)
    b.set_xticks(x); b.set_xticklabels(LBL); b.set_ylabel("Biogenic CO₂ stored in product  (kg/m²)")
    b.legend(loc="upper left"); b.grid(axis="x", visible=False); tag(b, "(b)")
    fig.tight_layout(); save(fig, "Fig8")

# ---------------------------------------------------------------- Fig 9
def fig9():
    g = R["gridshell"]
    fig, ax = plt.subplots(figsize=(W1, 2.6))
    k = np.array(g["kappa"])*1000; M = np.array(g["M"])
    ax.plot(k, M, color=C1, label="LVB lath 50×20, Eq. (6)")
    ky = g["kappa_y"]*1000
    ax.plot(ky, g["My_kNm"], "o", ms=5, mfc=C2, mec="white", mew=1.2, zorder=5)
    ax.annotate(f"first compressive yield\nM_y = {g['My_kNm']:.3f} kN·m", (ky, g["My_kNm"]), xytext=(10, -22), textcoords="offset points", fontsize=6.6)
    ax.plot(k[-1], M[-1], "o", ms=5, mfc=C3, mec="white", mew=1.2, zorder=5)
    ax.annotate(f"tension rupture\nM_u = {g['Mu_kNm']:.3f} kN·m", (k[-1], M[-1]), xytext=(-70, 6), textcoords="offset points", fontsize=6.6)
    kf = 1000/g["R_mm"]
    ax.axvline(kf, color=MUTED, lw=0.7, ls=(0, (3, 2)))
    ax.text(kf + 0.03, 0.02, "forming\ncurvature", fontsize=6.4, color=MUTED)
    ax.set_xlabel("Curvature κ  (1/m)"); ax.set_ylabel("Moment  (kN·m)"); ax.set_xlim(0, None); ax.set_ylim(0, None)
    ax.legend(loc="lower right")
    save(fig, "Fig9")

# ---------------------------------------------------------------- Fig 11  (new): revised connection model
def fig11():
    CV = json.load(open(os.path.join(fw.os.path.dirname(OUT), "results", "connection_validation.json")))
    rows = list(csv.DictReader(open(os.path.join(os.path.dirname(OUT), "results", "connections_V2r.csv"))))
    par = CV["parameters"]
    fig, ax = plt.subplots(2, 2, figsize=(W2, 6.0))
    a = ax[0, 0]
    lim = (4, 80)
    a.plot(lim, lim, color=INK, lw=0.7); a.fill_between(lim, [0.8*lim[0], 0.8*lim[1]], [1.2*lim[0], 1.2*lim[1]], color="#eeeeea", lw=0, zorder=0)
    gs = {}
    for r in rows:
        k = (r["source"], r["group"], r["set"]); gs.setdefault(k, []).append(r)
    def pt(sets, col, mk, lab, key="rev_pred", fill=True):
        xs, ys = [], []
        for (src, g, st), rr in gs.items():
            if st in sets:
                xs.append(np.mean([float(x["meas"]) for x in rr])); ys.append(float(rr[0][key]))
        a.plot(xs, ys, mk, ms=4.5, mfc=col if fill else "white", mec=col, mew=1.0, ls="none", label=lab)
    pt(("C", "H", "X", "E"), "#9a9a92", "x", "original Eqs. (S1)–(S2), all groups", key="orig_pred")
    pt(("C",), C1, "o", "revised, calibration C (in-sample)")
    pt(("H",), C2, "s", "revised, hold-out H")
    pt(("X",), C3, "^", "revised, two bolts X (no refit)")
    pt(("E",), "#c4262e", "D", "revised, Tang parameters on Wang (E)")
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(*lim); a.set_ylim(*lim)
    from matplotlib.ticker import FixedLocator, FixedFormatter
    tk=[4,6,10,20,40,80]
    for ax_ in (a.xaxis,a.yaxis):
        ax_.set_major_locator(FixedLocator(tk)); ax_.set_major_formatter(FixedFormatter([str(t) for t in tk])); ax_.set_minor_formatter(FixedFormatter([]))
    a.set_xlabel("Measured capacity, group mean  (kN)"); a.set_ylabel("Predicted capacity  (kN)"); a.legend(loc="upper left", fontsize=5.8); a.text(0.97, 0.05, "grey band: ±20 %", transform=a.transAxes, ha="right", fontsize=6.2, color=MUTED); tag(a, "(a)")
    # (b) vs end distance
    b = ax[0, 1]
    ee = np.linspace(25, 105, 200)
    FS = [2*par["f_v"]*30*e_/1e3 for e_ in ee]; FB = [fw.cm.capacities(par, 30, e_, 8, fw.cm.RHO_TANG)["F_B"]/1e3 for e_ in ee]
    b.plot(ee, FS, color=C2, lw=1.0, ls=(0, (3, 2)), label="F_S, Eq. (9)"); b.plot(ee, FB, color=C1, lw=1.0, ls=(0, (3, 2)), label="F_B, Eq. (10)")
    b.plot(ee, np.minimum(FS, FB), color=INK, lw=1.6, label="revised: min(F_S, F_B)")
    b.plot(ee, [0.8*3.0*30*e_/1e3 for e_ in ee], color="#9a9a92", lw=1.2, label="original Eq. (S1)")
    for g in CV["group_table"]:
        if g["config"] == "single bolt" and g["d"] == 8 and g["b"] == 30:
            b.plot(g["e"], g["meas_mean"], "o" if g["set"] == "C" else "s", ms=4.5, mfc=C1 if g["set"] == "C" else "white", mec=C1 if g["set"] == "C" else C2, mew=1.0)
    b.plot([], [], "o", mfc=C1, mec=C1, ms=4.5, ls="none", label="measured, C"); b.plot([], [], "s", mfc="white", mec=C2, ms=4.5, ls="none", label="measured, H")
    b.set_xlabel("End distance e  (mm), d = 8 mm, b = 30 mm"); b.set_ylabel("Capacity  (kN)"); b.set_ylim(0, 35); b.legend(loc="lower right", fontsize=5.8); tag(b, "(b)")
    # (c) vs diameter
    c = ax[1, 0]
    dd = np.linspace(7, 17, 100)
    c.plot(dd, [fw.cm.capacities(par, 30, 100, d_, fw.cm.RHO_TANG)["F"]/1e3 for d_ in dd], color=INK, label="revised")
    c.plot(dd, [0.8*3.0*30*100/1e3]*len(dd), color="#9a9a92", label="original Eq. (S1)")
    for g in CV["group_table"]:
        if g["config"] == "single bolt" and g["e"] == 100 and g["b"] == 30:
            c.plot(g["d"], g["meas_mean"], "o" if g["set"] == "C" else "s", ms=4.5, mfc=C1 if g["set"] == "C" else "white", mec=C1 if g["set"] == "C" else C2, mew=1.0)
    g10 = [g for g in CV["group_table"] if g["group"] == 10][0]
    c.set_xlabel("Bolt diameter d  (mm), e = 100 mm, b = 30 mm"); c.set_ylabel("Capacity  (kN)"); c.set_ylim(0, 50); c.legend(loc="lower right", fontsize=6.2); tag(c, "(c)")
    c.text(0.04, 0.93, f"thickness test (hold-out, b = 20 mm, e = 80 mm):\nmeasured {g10['meas_mean']:.1f} kN, revised {g10['rev_pred']:.1f} kN ({g10['rev_err_pct']:+.0f} %)", transform=c.transAxes, fontsize=6.0, va="top", color=INK)
    # (d) two bolts
    d = ax[1, 1]
    gt = [g for g in CV["group_table"] if g["config"].startswith("two")]
    d.plot([g["a1"] for g in gt], [g["meas_mean"] for g in gt], "^", ms=5, mfc=C3, mec="white", mew=1.0, label="measured (group mean)")
    d.plot([g["a1"] for g in gt], [g["rev_pred"] for g in gt], color=INK, label="revised, n_ef (EN 1995-1-1), no refit")
    d.plot([g["a1"] for g in gt], [g["orig_pred"] for g in gt], color="#9a9a92", label="original Eqs. (S1)–(S2)")
    d.set_xlabel("Bolt spacing a₁  (mm), 2 × M8, e = 80 mm"); d.set_ylabel("Capacity  (kN)"); d.set_ylim(0, 55); d.legend(loc="lower right", fontsize=6.0); tag(d, "(d)")
    fig.tight_layout(); save(fig, "Fig11")

# ---------------------------------------------------------------- Fig 12  (new): buckling check against column tests
def fig12():
    BV = json.load(open(os.path.join(os.path.dirname(OUT), "results", "buckling_validation.json")))
    A_, I_, rg = BV["section"]["A_mm2"], BV["section"]["I_mm4"], BV["section"]["r_g_mm"]
    fc = BV["inputs"]["fc"]; E1 = BV["inputs"]["E1_prism"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.9), gridspec_kw={"width_ratios": [1.25, 1]})
    lam = np.linspace(10, 120, 300); Eb = float(np.mean([r["lam_calc"] and 0 for r in BV["rows"]]) + np.mean([float(r["E_column_mean_MPa"]) for r in csv.DictReader(open(os.path.join(os.path.dirname(OUT), "data", "hong2021_chamfered_LBL_columns.csv")))]))
    for E, col, lab in ((Eb, C1, f"Eqs. (7)–(8), E = {Eb/1000:.1f} GPa (column-measured), φ = 0.85"), (E1, C2, f"Eqs. (7)–(8), E = {E1/1000:.1f} GPa (prism), φ = 0.85")):
        a.plot(lam, [fw.buckling(E, fc, 1.0, 1.0, l)[0] for l in lam], color=col, label=lab)
    a.plot(lam, [min(math.pi**2*Eb/l**2, fc) for l in lam], color=MUTED, lw=1.0, ls=(0, (3, 2)), label="pinned Euler, φ = 1, capped at f_c")
    a.plot([x["lam_calc"] for x in BV["rows"]], [x["N_meas_kN"]*1e3/A_ for x in BV["rows"]], "o", ms=5, mfc="white", mec=INK, mew=1.2, label="measured (Hong et al., 2021)", zorder=6)
    a.set_xlabel("Slenderness L/r_g  (K = 1.0)  (–)"); a.set_ylabel("Mean stress at failure  (MPa)"); a.set_ylim(0, 70); a.legend(loc="upper right", fontsize=5.8); tag(a, "(a)")
    x = np.arange(len(BV["rows"])); w = 0.38
    b.bar(x - w/2, [r["err_pct_SB"] for r in BV["rows"]], w, color=C1, label="S-B: column-measured E")
    b.bar(x + w/2, [r["err_pct_SA"] for r in BV["rows"]], w, color=C2, label="S-A: prism E")
    b.axhline(0, color=AXIS, lw=0.8); b.set_xticks(x); b.set_xticklabels([f"{r['group']}\nλ={r['lam_calc']:.0f}" for r in BV["rows"]], fontsize=6.4)
    b.set_ylabel("Prediction error  (pred − meas)/meas  (%)"); b.legend(loc="lower left", fontsize=6.0); b.grid(axis="x", visible=False); tag(b, "(b)")
    fig.tight_layout(); save(fig, "Fig12")

if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8, fig9, fig11, fig12):
        f(); print(f.__name__, "ok")
