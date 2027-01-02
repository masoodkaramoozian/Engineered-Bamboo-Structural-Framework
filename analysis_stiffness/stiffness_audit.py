"""Stiffness-discrepancy audit. Imports ebframework UNMODIFIED from the repository root (..). No recalibration.
Run: python3 stiffness_audit.py   -> results/*.json, *.csv (deterministic; fixed seeds)."""
import sys, json, csv, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import ebframework as eb
I = eb.INPUTS
OUT = os.path.join(HERE, "results"); os.makedirs(OUT, exist_ok=True)
R = {}
Vi, Vo, n, Ef, Em = I["Vf_i"], I["Vf_o"], I["n"], I["Ef"], I["Em"]
rf, rm = I["rho_f"], I["rho_m"]
a, b = I["xi_keep"]

def Vbar(a, b, Vi=Vi, Vo=Vo, n=n):
    return Vi + (Vo - Vi) * (b**(n+1) - a**(n+1)) / ((n+1) * (b - a))
def E_closed(a=a, b=b, Vi=Vi, Vo=Vo, n=n, Ef=Ef, Em=Em):
    return Em + (Ef - Em) * Vbar(a, b, Vi, Vo, n)
def rho_closed(a=a, b=b, Vi=Vi, Vo=Vo, n=n, rf=rf, rm=rm):
    return rm + (rf - rm) * Vbar(a, b, Vi, Vo, n)

# ---- 1. baseline + decomposition
R["baseline"] = dict(strip_E_code=eb.strip_modulus(), strip_E_closed=E_closed(),
    strip_rho_code=eb.strip_density(), strip_rho_closed=rho_closed(), Vbar=Vbar(a, b),
    mean_xi_n=(b**(n+1)-a**(n+1))/((n+1)*(b-a)), culm_E_ax_E_fl=eb.culm_moduli(),
    decomposition_MPa=dict(matrix_term=Em, fibre_term=(Ef-Em)*Vbar(a, b)),
    Reuss_strip_E=1.0/np.trapezoid(1.0/eb.E_local(np.linspace(a, b, 2001)), np.linspace(a, b, 2001))*1/(b-a)*(b-a))
xi = np.linspace(a, b, 2001)
R["baseline"]["layer_series_strip_E_(iso-stress across wall layers; not applicable to axial load)"] = (b-a)/np.trapezoid(1.0/eb.E_local(xi), xi)
R["baseline"]["Reuss_constituent_at_Vbar_MPa"] = 1.0/(Vbar(a,b)/Ef+(1-Vbar(a,b))/Em)
R["baseline"].pop("Reuss_strip_E")

# ---- 2. embedded E-rho law (independent of Vi, Vo, n)
slope = (Ef-Em)/(rf-rm)
R["E_rho_law"] = dict(slope_MPa_per_kgm3=slope)
Elaw = lambda rho: Em + slope*(rho-rm)
meas = {  # source: (density, measured modulus MPa, definition)
 "Tang2019 LBL (compression, strain gauge)": (617.0, 8115.0),
 "Hong2021 LBL columns (A600-A3000 mean)": (736.0, 8749.0),
 "S.Wang2022 LBL (compression)": (None, 9096.0),
}
tab = []
for k, (rho, E) in meas.items():
    Vimp = (E-Em)/(Ef-Em); rho_imp = rm+(rf-rm)*Vimp
    row = dict(source=k, rho_meas=rho, E_meas=E, E_linked_strip=eb.strip_modulus(),
        err_linked_pct=100*(eb.strip_modulus()-E)/E, ratio_meas_over_linked=E/eb.strip_modulus(),
        implied_Vbar=Vimp, implied_density=rho_imp)
    if rho:
        row.update(E_density_conditioned=Elaw(rho), err_density_conditioned_pct=100*(Elaw(rho)-E)/E)
    tab.append(row)
R["LBL_checks"] = tab
R["E_rho_law"]["E_at_617"]=Elaw(617); R["E_rho_law"]["E_at_736"]=Elaw(736); R["E_rho_law"]["E_at_770"]=Elaw(770); R["E_rho_law"]["E_at_630"]=Elaw(630)
# density the law needs to reproduce 8.1-9.1 GPa, vs. density of the products
R["E_rho_law"]["rho_for_8115"]=rm+(8115-Em)/slope; R["E_rho_law"]["rho_for_9096"]=rm+(9096-Em)/slope

# ---- 3. Jiang strip: flexural (apples-to-apples) vs axial strip modulus
def strip_flex(a, b, nl=80, **kw):
    x = np.linspace(a, b, nl+1); xm = (x[1:]+x[:-1])/2
    Ek = eb.E_local(xm, **kw); return eb.laminate_EL(Ek, np.full(nl, (b-a)/nl))
jr = []
for lab, (aa, bb) in {"[0.1,0.9] (model default)": (0.1, 0.9), "[0,0.8]": (0.0, 0.8), "[0.2,1.0]": (0.2, 1.0), "[0,1] full wall": (0.0, 1.0)}.items():
    jr.append(dict(window=lab, axial=eb.strip_modulus(aa, bb), flexural=strip_flex(aa, bb), rho=eb.strip_density(aa, bb),
                   err_flex_vs_9600_pct=100*(strip_flex(aa, bb)-9600)/9600, err_flex_vs_10500_pct=100*(strip_flex(aa, bb)-10500)/10500,
                   err_axial_vs_9600_pct=100*(eb.strip_modulus(aa, bb)-9600)/9600))
R["Jiang_strip_definition"] = jr
# Jiang slivers (outer L1 .. inner L7), ~1 mm of a 10 mm wall -> 7 bands over [0,1]
sl = []
for k in range(7):
    lo, hi = 1-(k+1)/7, 1-k/7   # L1 outer = xi near 1
    sl.append(dict(layer=f"L{k+1}", xi_lo=lo, xi_hi=hi, E_model=eb.strip_modulus(lo, hi), rho_model=eb.strip_density(lo, hi)))
R["Jiang_slivers_model_fullwall"] = sl
R["Jiang_text_values_GPa"] = dict(L1_QB=25.6, L7_QB=3.8, strip_QB=9.6, L1_HB=23.3, L7_HB=4.2, strip_HB=10.5, density_mean=770)

# ---- 4. OAT sensitivity (bounds from MC_bounds; windows; +-10% rho_f, rho_m)
B = I["MC_bounds"]
def run(Vi_=Vi, Vo_=Vo, n_=n, Ef_=Ef, Em_=Em, a_=a, b_=b, rf_=rf, rm_=rm):
    return E_closed(a_, b_, Vi_, Vo_, n_, Ef_, Em_), rho_closed(a_, b_, Vi_, Vo_, n_, rf_, rm_)
E0, r0 = run()
oat = []
for name, key in [("Vf_i","Vi_"),("Vf_o","Vo_"),("n","n_"),("Ef","Ef_"),("Em","Em_")]:
    lo, hi = B[name]; El, rl = run(**{key: lo}); Eh, rh = run(**{key: hi})
    oat.append(dict(param=name, low=lo, high=hi, E_low=El, E_high=Eh, rho_low=rl, rho_high=rh, E_swing=Eh-El, rho_swing=rh-rl))
for name, kw in [("rho_f -10%/+10%", ("rf_", rf*0.9, rf*1.1)), ("rho_m -10%/+10%", ("rm_", rm*0.9, rm*1.1))]:
    El, rl = run(**{kw[0]: kw[1]}); Eh, rh = run(**{kw[0]: kw[2]})
    oat.append(dict(param=name, low=kw[1], high=kw[2], E_low=El, E_high=Eh, rho_low=rl, rho_high=rh, E_swing=Eh-El, rho_swing=rh-rl))
for nm, (aa, bb) in {"strip window [0,0.8]": (0, .8), "strip window [0.2,1.0]": (.2, 1.0), "strip window [0,1]": (0, 1)}.items():
    Ew, rw = run(a_=aa, b_=bb); oat.append(dict(param=nm, low=None, high=None, E_low=Ew, E_high=Ew, rho_low=rw, rho_high=rw, E_swing=Ew-E0, rho_swing=rw-r0))
R["OAT"] = dict(base_E=E0, base_rho=r0, rows=oat)
# analytic elasticities d lnE / d ln p at baseline
def elast(f, p, h=1e-6):
    return (np.log(f(p*(1+h)))-np.log(f(p*(1-h))))/(np.log(1+h)-np.log(1-h))
R["elasticity_E"] = dict(
  Ef=elast(lambda x: E_closed(Ef=x), Ef), Em=elast(lambda x: E_closed(Em=x), Em),
  Vf_i=elast(lambda x: E_closed(Vi=x), Vi), Vf_o=elast(lambda x: E_closed(Vo=x), Vo), n=elast(lambda x: E_closed(n=x), n))

# ---- 5. Sobol (Saltelli, Jansen total) on strip E and strip rho, uniform MC bounds
keys = list(B); k = len(keys); N = 2**15
rng = np.random.default_rng(12345)
A = rng.random((N, k)); Bm = rng.random((N, k))
lo = np.array([B[x][0] for x in keys]); hi = np.array([B[x][1] for x in keys])
def model(U):
    X = lo + U*(hi-lo)
    V = dict(Vi=X[:,0], Vo=X[:,1], n=X[:,2], Ef=X[:,3], Em=X[:,4])
    vb = V["Vi"] + (V["Vo"]-V["Vi"])*(b**(V["n"]+1)-a**(V["n"]+1))/((V["n"]+1)*(b-a))
    return V["Em"]+(V["Ef"]-V["Em"])*vb, rm+(rf-rm)*vb
fA, fB = model(A), model(Bm)
sob = {}
for oi, oname in enumerate(["strip_E_MPa", "strip_rho"]):
    yA, yB = fA[oi], fB[oi]; var = np.var(np.concatenate([yA, yB]))
    S1, ST = {}, {}
    for i, key in enumerate(keys):
        ABi = A.copy(); ABi[:, i] = Bm[:, i]; yAB = model(ABi)[oi]
        S1[key] = float(np.mean(yB*(yAB-yA))/var); ST[key] = float(0.5*np.mean((yA-yAB)**2)/var)
    sob[oname] = dict(S1=S1, ST=ST, mean=float(np.mean(yA)), sd=float(np.std(yA)))
R["Sobol"] = dict(N=N, seed=12345, **sob)

# ---- 6. MC reachability (existing 4000/seed1 design; closed form identical to code)
rng = np.random.default_rng(1); X = np.column_stack([rng.uniform(*B[x], 4000) for x in keys])
V = dict(Vi=X[:,0], Vo=X[:,1], n=X[:,2], Ef=X[:,3], Em=X[:,4])
vb = V["Vi"]+(V["Vo"]-V["Vi"])*(b**(V["n"]+1)-a**(V["n"]+1))/((V["n"]+1)*(b-a))
Es = V["Em"]+(V["Ef"]-V["Em"])*vb; rs = rm+(rf-rm)*vb
pc = lambda y: {f"p{q}": float(np.percentile(y, q)) for q in (1, 5, 25, 50, 75, 95, 99)}
mc = dict(E_pct=pc(Es), rho_pct=pc(rs), P_E_le_9100=float(np.mean(Es <= 9100)), P_E_le_8115=float(np.mean(Es <= 8115)),
          min_E=float(Es.min()), max_E=float(Es.max()))
# joint consistency with LBL products (E within measured range 8115-9096 +-5% AND rho within 600-740)
for nm, (Elo, Ehi, rlo, rhi) in {"Tang-like (E 7.7-8.5, rho 587-648)": (7709, 8521, 587, 648),
                                "Hong-like (E 8.3-9.2, rho 700-773)": (8311, 9186, 700, 773)}.items():
    mc["joint_"+nm] = float(np.mean((Es>=Elo)&(Es<=Ehi)&(rs>=rlo)&(rs<=rhi)))
mc["frac_E_in_8115_9096"] = float(np.mean((Es>=8115)&(Es<=9096)))
mc["corner_low_E"] = E_closed(Vi=B["Vf_i"][0], Vo=B["Vf_o"][0], n=B["n"][1], Ef=B["Ef"][0], Em=B["Em"][0])
mc["corner_high_E"] = E_closed(Vi=B["Vf_i"][1], Vo=B["Vf_o"][1], n=B["n"][0], Ef=B["Ef"][1], Em=B["Em"][1])
R["MC_reachability"] = mc

# ---- 7. structural consequence (existing script logic, read-only): buckling capacity scaling with E, density & strength fixed
R["note_manufacturing"] = "Adhesive/resin fraction, voids, pressing, node and misalignment effects are NOT parameters of the model; no values supplied or invented."
json.dump(R, open(os.path.join(OUT, "stiffness_audit.json"), "w"), indent=1, default=float)
def wcsv(name, rows):
    ks = []; [ks.append(x) for r in rows for x in r if x not in ks]
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.DictWriter(f, ks); w.writeheader(); w.writerows(rows)
wcsv("LBL_checks.csv", tab); wcsv("Jiang_strip_definition.csv", jr); wcsv("OAT.csv", oat); wcsv("Jiang_slivers_model.csv", sl)
wcsv("Sobol.csv", [dict(output=o, param=p, S1=sob[o]["S1"][p], ST=sob[o]["ST"][p]) for o in sob for p in keys])
print(json.dumps({k: R[k] for k in ["baseline","E_rho_law","LBL_checks","Jiang_strip_definition","elasticity_E","Sobol","MC_reachability"]}, indent=1, default=float))
