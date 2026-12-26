"""
ebframework.py  --  Reproducible implementation of the density-linked multi-scale
framework for engineered bamboo (Eqs. 1-16, 9r-10r of the revised manuscript), version 2.

Units: N, mm, MPa (N/mm^2), s or min as stated, kg, m^3 for LCA.
Run:  python ebframework.py   -> writes out/results.json (primary: density linked, revised connection model)
                                       out/results_reported_original.json (version 1 behaviour, for comparison)
All inputs are collected in the INPUTS dictionary so that every number in the
manuscript tables can be traced to a stated assumption.

Two switches (INPUTS or the settings() context manager):
  density_mode      "linked"   GLB and LVB density and modulus are CALCULATED from the radial gradation (Eq. 3 and Eq. 5a over the
                               strip band) and read by every module through material(); PSB and GL24h keep REPORTED values
                               (PSB density is set by densification and resin, GL24h is a timber product).
                    "reported" the product values of Table A1 are used (version 1 behaviour).
  connection_model  "revised"  Eqs. (9r)-(10r), calibrated in connection_model.py (parameters in data/connection_params.json)
                    "original" Eqs. (9)-(10) of the first submission.
Strengths (f_c, f_t, f_m, f_t,90) are always the REPORTED product values: the framework has no validated density-strength relation.
"""
import json, math, os
from contextlib import contextmanager
import numpy as np
import connection_model as cm

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
os.makedirs(OUT, exist_ok=True)

# ----------------------------------------------------------------------------
# INPUTS (every value is either cited in the manuscript or declared an assumption)
# ----------------------------------------------------------------------------
INPUTS = {
    # Cellular scale (representative Moso values; bounds used in Monte Carlo)
    "Vf_i": 0.15, "Vf_o": 0.60, "n": 2.0,          # Eq. 1
    "Ef": 40000.0, "Em": 2000.0,                    # MPa, Eq. 2
    "rho_f": 1250.0, "rho_m": 450.0,                # kg/m3, Eq. 3 (calibrated to mean culm density)
    "MC_bounds": {"Vf_i": (0.10, 0.25), "Vf_o": (0.50, 0.65), "n": (1.0, 3.0),
                  "Ef": (30000.0, 50000.0), "Em": (1000.0, 3000.0)},
    # Culm geometry (Moso)
    "Do": 100.0, "t": 10.0,                          # mm
    # Strip retained after planing outer skin / inner layer (normalised wall coordinate)
    "xi_keep": (0.10, 0.90),
    # Product-level properties (mean values, Table 1)
    "GLB": {"E": 11500.0, "fc": 50.0, "ft": 90.0, "fm": 80.0, "rho": 700.0, "ft90": 3.0},
    "PSB": {"E": 17000.0, "fc": 75.0, "ft": 100.0, "fm": 120.0, "rho": 1100.0, "ft90": 4.0},
    "LVB": {"E": 13000.0, "fc": 55.0, "ft": 90.0, "fm": 90.0, "rho": 800.0},
    "GL24h": {"E": 11500.0, "rho": 450.0},
    "phi": 0.85,                                     # knock-down factor, Eqs. 7-8
    # Loads (GB 55001-2021 style ULS combination 1.3G + 1.5Q)
    "gammaG": 1.3, "gammaQ": 1.5,
    "roof_G": 1.0, "roof_Q": 0.5, "floor_G": 2.0, "floor_Q": 2.0,   # kPa
    "truss_spacing": 3.0, "frame_spacing": 4.0,      # m
    # Connections (Eqs. 9-10)
    "bolt_d": 12.0, "bolt_fu": 800.0, "n_bolts": 2, "ks": 0.8,
    # Fire (Eqs. 11-12)
    "beta_ref": [(609.0, 0.98), (1018.0, 0.47)],     # (density kg/m3, mm/min), Xu et al. 2020 Table 6
    "d0": 7.0,                                       # mm zero-strength layer (EN 1995-1-2; timber value, assumed)
    "beta_3side_GLB": (0.82, 0.98),                  # mm/min, measured equivalent rates of laminated bamboo beams, three-sided ISO 834 (Chen et al. 2019, Table 3)
    "beta_3side_PSB": (0.61, 0.83),                  # mm/min, bamboo scrimber beams, same source
    # Moisture (Eqs. 13-14)
    "L_half": 20.0, "D_range": (0.5e-10, 2.0e-10), "D_central": 1.0e-10,   # m2/s
    "M0": 10.0, "Minf": 15.0, "MC_ref": 12.0, "FSP": 30.0,
    "kmod_ratio_E": (0.70, 0.80), "kmod_ratio_f": (0.45, 0.60),           # P_FSP/P_12 (interim)
    # LCA (Eqs. 15-16)
    "CF": 0.50, "MC_density": 0.10,
    "resin": {"GLB": 0.06, "LVB": 0.06, "PSB": 0.12, "GL24h": 0.02},
    "EF_A13": {"GLB": (150.0, 250.0, 400.0), "LVB": (150.0, 250.0, 400.0),
               "PSB": (250.0, 400.0, 650.0), "GL24h": (100.0, 150.0, 200.0)},  # kg CO2e/m3 (low, central, high), illustrative
    "EF_A4": {"GLB": 60.0, "LVB": 60.0, "PSB": 90.0, "GL24h": 30.0},          # kg CO2e/m3, illustrative
    "LHV": 18.0, "eta_el": 0.25, "grid": 0.50,       # MJ/kg, -, kg CO2e/kWh (module D)
    # --- version 2 switches (see module docstring)
    "density_mode": "linked", "connection_model": "revised",
    "fire_rho_range_reported": (650.0, 850.0),       # kg/m3, GLB range used in version 1 (assumed, not calculated)
}
I = INPUTS
LINKED_PRODUCTS = ("GLB", "LVB")                      # strip-based products whose density/modulus follow from the gradation
CONN = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "connection_params.json")))["parameters"]

@contextmanager
def settings(density=None, connection=None):
    old = (I["density_mode"], I["connection_model"])
    if density: I["density_mode"] = density
    if connection: I["connection_model"] = connection
    try: yield
    finally: I["density_mode"], I["connection_model"] = old

# ----------------------------------------------------------------------------
# Eq. 1-2: fibre gradation and local modulus; Eq. 3 density
# ----------------------------------------------------------------------------
def Vf(xi, Vi=I["Vf_i"], Vo=I["Vf_o"], n=I["n"]):
    return Vi + (Vo - Vi) * np.power(xi, n)

def E_local(xi, Vi=I["Vf_i"], Vo=I["Vf_o"], n=I["n"], Ef=I["Ef"], Em=I["Em"]):
    v = Vf(xi, Vi, Vo, n)
    return v * Ef + (1 - v) * Em

def rho_local(xi, Vi=I["Vf_i"], Vo=I["Vf_o"], n=I["n"]):
    v = Vf(xi, Vi, Vo, n)
    return v * I["rho_f"] + (1 - v) * I["rho_m"]

# ----------------------------------------------------------------------------
# Eq. 4a/4b: axial (area-weighted) and flexural (y^2-weighted) culm moduli
# ----------------------------------------------------------------------------
def culm_moduli(Do=I["Do"], t=I["t"], **kw):
    Ro, Ri = Do / 2, Do / 2 - t
    r = np.linspace(Ri, Ro, 4001)
    xi = (r - Ri) / t
    E = E_local(xi, **kw)
    E_ax = np.trapezoid(E * r, r) / np.trapezoid(r, r)
    E_fl = np.trapezoid(E * r**3, r) / np.trapezoid(r**3, r)
    return E_ax, E_fl

def strip_modulus(a=I["xi_keep"][0], b=I["xi_keep"][1], **kw):
    xi = np.linspace(a, b, 2001)
    return np.trapezoid(E_local(xi, **kw), xi) / (b - a)

def strip_density(a=I["xi_keep"][0], b=I["xi_keep"][1], **kw):
    xi = np.linspace(a, b, 2001)
    return np.trapezoid(rho_local(xi, **kw), xi) / (b - a)

# ----------------------------------------------------------------------------
# Eq. 5: laminate flexural modulus (neutral axis by transformed section)
# ----------------------------------------------------------------------------
def laminate_EL(Ek, tk):
    Ek, tk = np.asarray(Ek, float), np.asarray(tk, float)
    z = np.concatenate([[0.0], np.cumsum(tk)])
    h = z[-1]
    zc = np.sum(Ek * tk * (z[:-1] + z[1:]) / 2) / np.sum(Ek * tk)   # neutral axis
    zz = z - zc
    EI_per_b = np.sum(Ek * (zz[1:]**3 - zz[:-1]**3) / 3)
    return EI_per_b * 12 / h**3

# ----------------------------------------------------------------------------
# Eq. 6: bilinear compression; Eq. 7-8 buckling (Euler with phi + Johnson)
# ----------------------------------------------------------------------------
def buckling(E, fc, A, rg, KL, phi=I["phi"]):
    lam = KL / rg
    lam_c = math.pi * math.sqrt(2 * phi * E / fc)
    if lam >= lam_c:
        sig = phi * math.pi**2 * E / lam**2
        mode = "Elastic (Euler, Eq. 7)"
    else:
        sig = fc * (1 - fc * lam**2 / (4 * math.pi**2 * phi * E))
        mode = "Inelastic (Johnson, Eq. 8)"
    return sig * A, mode, lam, lam_c

# ----------------------------------------------------------------------------
# Material state: the single place where density and modulus enter every module
# ----------------------------------------------------------------------------
def material(prod, mode=None):
    """Material state of a product. For GLB and LVB in 'linked' mode, density and modulus are CALCULATED from the radial
    gradation (strip band of the culm wall); otherwise the REPORTED product values of Table A1 are returned.
    The provenance of each number is returned in rho_source / E_source. Strengths are always reported values."""
    mode = mode or I["density_mode"]
    m = dict(I[prod]); m["rho_reported"] = I[prod]["rho"]; m["E_reported"] = I[prod]["E"]
    m["rho_source"] = "reported (Table A1)"; m["E_source"] = "reported (Table A1)"
    if mode == "linked" and prod in LINKED_PRODUCTS:
        m["rho"] = float(strip_density()); m["E"] = float(strip_modulus())
        m["rho_source"] = "calculated (Eq. 3, strip band)"; m["E_source"] = "calculated (Eq. 5a, strip band)"
    return m

def density_percentiles(q=(5, 95), N=4000, seed=1):
    """Calculated strip-density distribution over the Monte Carlo parameter bounds (only Vf,i, Vf,o and n affect density)."""
    rng = np.random.default_rng(seed); B = I["MC_bounds"]
    rho = [strip_density(Vi=rng.uniform(*B["Vf_i"]), Vo=rng.uniform(*B["Vf_o"]), n=rng.uniform(*B["n"])) for _ in range(N)]
    return tuple(float(np.percentile(rho, x)) for x in q)

# ----------------------------------------------------------------------------
# Eq. 9 / 10 (original, version 1) and Eq. 9r / 10r (revised, connection_model.py)
# ----------------------------------------------------------------------------
def f_h0(rho, d=I["bolt_d"]):
    return 0.082 * (1 - 0.01 * d) * rho          # EC5 Eq. 8.32 with bamboo density (original model)

def connection(prod, b, d=I["bolt_d"], n=I["n_bolts"], tension=True, model=None, rho_scaling=True):
    """Web-end connection capacity (N). model 'original' = Eqs. 9-10; 'revised' = Eqs. 9r-10r plus Johansen bolt-yield limit.
    rho_scaling=False freezes f_h at the calibration density (617 kg/m3), the conservative bound for dense products."""
    model = model or I["connection_model"]
    p = material(prod)
    e = 7 * d
    # ---- original
    F_split = I["ks"] * p["ft90"] * b * e                       # Eq. 9
    fh = f_h0(p["rho"], d)
    My = 0.3 * I["bolt_fu"] * d**2.6
    Fl = 0.5 * fh * b * d
    Fm = 2.3 * math.sqrt(My * fh * d)
    Fv = min(Fl, Fm)                                            # per shear plane
    nef = min(n, n**0.9 * (7 * d / (13 * d))**0.25)
    F_emb = nef * 2 * Fv                                        # double shear
    Fs_o = F_split if tension else float("inf")                 # splitting index applies to tension-loaded ends only
    orig = {"F_split": F_split, "F_emb": F_emb, "fh": fh, "Fv_plane": Fv, "mode_l": Fl, "mode_m": Fm, "nef": nef,
            "F_conn": min(Fs_o, F_emb),
            "governing": "Splitting (Eq. 9)" if Fs_o < F_emb else "Embedment/Johansen (Eq. 10)"}
    if model == "original":
        orig["F_conn_orig"] = orig["F_conn"]; orig["governing_orig"] = orig["governing"]
        return orig
    # ---- revised
    rho_eff = p["rho"] if rho_scaling else cm.RHO_TANG
    c = cm.capacities(CONN, b, e, d, rho_eff, n, 7 * d, fu=I["bolt_fu"])
    FS = c["F_S"] if tension else float("inf")
    cand = {"End shear-out (Eq. 9r)": FS, "Bearing (Eq. 10r)": c["F_B"], "Bolt yield (Johansen, Eq. 10r)": c["F_Y"]}
    gov = min(cand, key=cand.get)
    return {"F_S": FS, "F_B": c["F_B"], "F_Y": c["F_Y"], "fh": c["f_h"], "nef": c["n_ef"], "F_conn": cand[gov], "governing": gov,
            "F_conn_orig": orig["F_conn"], "governing_orig": orig["governing"], "rho_used": rho_eff}

# ----------------------------------------------------------------------------
# Truss solver (pin-jointed, direct stiffness)
# ----------------------------------------------------------------------------
def truss_case():
    xs = [0, 2, 4, 6, 8, 10, 12]
    ht = [0, 0.8, 1.6, 2.4, 1.6, 0.8, 0]
    nodes = {f"B{i}": (xs[i], 0.0) for i in range(7)}
    for i in range(1, 6):
        nodes[f"T{i}"] = (xs[i], ht[i])
    T = lambda i: "B0" if i == 0 else ("B6" if i == 6 else f"T{i}")
    mem = []
    for i in range(6):
        mem.append((f"BC{i+1}", f"B{i}", f"B{i+1}", "bottom chord"))
        mem.append((f"TC{i+1}", T(i), T(i + 1), "top chord"))
    for i in range(1, 6):
        mem.append((f"V{i}", f"B{i}", f"T{i}", "vertical web"))
    mem += [("D1", "B1", "T2", "diagonal web"), ("D2", "B2", "T3", "diagonal web"),
            ("D3", "B5", "T4", "diagonal web"), ("D4", "B4", "T3", "diagonal web")]
    names = list(nodes)
    idx = {k: i for i, k in enumerate(names)}
    ndof = 2 * len(names)
    K = np.zeros((ndof, ndof))
    EA = 1e6
    geo = {}
    for m, a, b, _ in mem:
        (x1, y1), (x2, y2) = nodes[a], nodes[b]
        L = math.hypot(x2 - x1, y2 - y1); c, s = (x2 - x1) / L, (y2 - y1) / L
        geo[m] = (L, c, s)
        k = EA / L * np.array([[c*c, c*s, -c*c, -c*s], [c*s, s*s, -c*s, -s*s],
                               [-c*c, -c*s, c*c, c*s], [-c*s, -s*s, c*s, s*s]])
        dofs = [2*idx[a], 2*idx[a]+1, 2*idx[b], 2*idx[b]+1]
        K[np.ix_(dofs, dofs)] += k
    q = (I["gammaG"] * I["roof_G"] + I["gammaQ"] * I["roof_Q"]) * I["truss_spacing"]  # kN/m (plan)
    F = np.zeros(ndof)
    for i in range(1, 6):
        F[2*idx[f"T{i}"]+1] -= q * 2.0 * 1e3     # N
    F[2*idx["B0"]+1] -= q * 1.0 * 1e3
    F[2*idx["B6"]+1] -= q * 1.0 * 1e3
    fixed = [2*idx["B0"], 2*idx["B0"]+1, 2*idx["B6"]+1]
    free = [d for d in range(ndof) if d not in fixed]
    u = np.zeros(ndof)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    forces = {}
    for m, a, b, _ in mem:
        L, c, s = geo[m]
        du = u[2*idx[b]] - u[2*idx[a]]; dv = u[2*idx[b]+1] - u[2*idx[a]+1]
        forces[m] = EA / L * (c*du + s*dv)          # N, +tension
    sections = {"top chord": ("GLB", 120, 200), "bottom chord": ("GLB", 120, 200),
                "diagonal web": ("PSB", 100, 100), "vertical web": ("PSB", 80, 80)}
    rows = []
    for grp in ["top chord", "bottom chord", "diagonal web", "vertical web"]:
        ms = [m for m in mem if m[3] == grp]
        # governing member in group = max |force| (compression checked separately)
        for sign in (-1, +1):
            cand = [(m[0], forces[m[0]]) for m in ms if np.sign(forces[m[0]]) == sign and abs(forces[m[0]]) > 1]
            if not cand:
                continue
            # for compression choose max ratio N/Ncap (longest/most loaded)
            prod, b, h = sections[grp]
            p = material(prod); A = b * h
            best = None
            for mname, N in cand:
                L = geo[mname][0] * 1000
                if sign < 0:
                    rg = min(b, h) / math.sqrt(12)
                    Ncap, mode, lam, lamc = buckling(p["E"], p["fc"], A, rg, L)
                else:
                    Ncap, mode, lam, lamc = p["ft"] * A * 0.85, "Tension (net section)", float("nan"), float("nan")
                ratio = Ncap / abs(N)
                if "web" in grp:
                    conn = connection(prod, b, tension=(sign > 0))
                    cr = conn["F_conn"] / abs(N)
                else:   # chords continuous through nodes; heel/apex splices designed separately
                    conn = {"F_conn": float("nan"), "governing": "continuous chord"}
                    cr = float("inf")
                rec = dict(member=mname, group=grp, product=prod, b=b, h=h, L=L, N=N/1e3,
                           lam=lam, lam_c=lamc, mode=mode, Ncap=Ncap/1e3, R_member=ratio,
                           F_conn=conn["F_conn"]/1e3, conn_mode=conn["governing"], R_conn=cr,
                           F_conn_orig=conn.get("F_conn_orig", float("nan"))/1e3, conn_mode_orig=conn.get("governing_orig", ""),
                           R_conn_orig=(conn.get("F_conn_orig", float("nan"))/abs(N)) if "web" in grp else float("inf"),
                           F_S=conn.get("F_S", float("nan"))/1e3, F_B=conn.get("F_B", float("nan"))/1e3, F_Y=conn.get("F_Y", float("nan"))/1e3,
                           R_conn_fixed_fh=(connection(prod, b, tension=(sign > 0), rho_scaling=False)["F_conn"]/abs(N)) if "web" in grp else float("inf"))
                if best is None or min(ratio, cr) < min(best["R_member"], best["R_conn"]):
                    best = rec
            rows.append(best)
    vol = 0.0
    for m, a, b, grp in mem:
        prod, bb, hh = sections[grp]
        vol += geo[m][0] * bb * hh / 1e6
    per_m2 = vol / (12.0 * I["truss_spacing"])
    return {"q_kN_per_m": q, "rows": rows, "forces_kN": {k: v/1e3 for k, v in forces.items()},
            "nodes": nodes, "members": mem, "volume_m3_per_truss": vol, "volume_m3_per_m2": per_m2,
            "sections": sections}

# ----------------------------------------------------------------------------
# Portal frame column check
# ----------------------------------------------------------------------------
def portal_case():
    s = I["frame_spacing"]; trib = 6.0 * s
    roof = (I["gammaG"]*I["roof_G"] + I["gammaQ"]*I["roof_Q"]) * trib
    floor = (I["gammaG"]*I["floor_G"] + I["gammaQ"]*I["floor_Q"]) * trib
    p = material("GLB")
    # linked mode: unit weight from the calculated GLB density; reported mode: the fixed 7.0 kN/m3 of version 1
    unit_w = p["rho"] * 9.81e-3 if I["density_mode"] == "linked" else 7.0
    sw = unit_w * I["gammaG"] * (0.25*0.8*6 + 0.2*0.6*6 + 0.2*0.4*7.2)   # kN (v1: fixed 7.0 kN/m3)
    N = roof + floor + sw
    b, h = 200, 400
    res = {}
    for label, KL, rg in [("weak axis, braced (K=1.0)", 3600, b/math.sqrt(12)),
                          ("strong axis, sway (K=2.0)", 2*3600, h/math.sqrt(12))]:
        Ncap, mode, lam, lamc = buckling(p["E"], p["fc"], b*h, rg, KL)
        res[label] = dict(lam=lam, lam_c=lamc, mode=mode, Ncap=Ncap/1e3, R=Ncap/1e3/N)
    # beam deflection checks (SLS, characteristic)
    beams = {}
    for name, (bb, hh, G, Q) in {"floor beam 250x800": (250, 800, I["floor_G"], I["floor_Q"]),
                                 "roof beam 200x600": (200, 600, I["roof_G"], I["roof_Q"])}.items():
        w = (G + Q) * s   # kN/m = N/mm
        Iy = bb * hh**3 / 12
        d = 5 * w * 12000**4 / (384 * p["E"] * Iy)
        beams[name] = dict(deflection_mm=d, span_over=12000/d)
    vol = 2*0.2*0.4*7.2 + 0.25*0.8*12 + 0.2*0.6*12
    per_m2 = vol / (2 * 12.0 * s)
    return {"N_kN": N, "unit_weight_kN_m3": unit_w, "column": res, "beams": beams, "volume_m3_per_m2": per_m2, "L_over_h": 3600/200}

# ----------------------------------------------------------------------------
# Grid shell lath: forming stress and moment-curvature (Eq. 6)
# ----------------------------------------------------------------------------
def gridshell_case():
    p = material("LVB"); b, t = 50.0, 20.0
    D, f = 18000.0, 4500.0
    R = ((D/2)**2 + f**2) / (2*f)
    sig_form = p["E"] * t / (2 * R)
    E, fy, ft = p["E"], p["fc"], p["ft"]
    Ep = 0.05 * E; ey = fy / E; etu = ft / E
    def stress(e):   # + tension, - compression
        if e >= 0:
            return E * e
        ec = -e
        return -(E*ec if ec <= ey else fy + Ep*(ec-ey))
    ys = np.linspace(-t/2, t/2, 801)
    def moment_for_kappa(k):
        # find neutral axis offset y0 so that axial force = 0; strain = k*(y - y0), y up = tension side
        lo, hi = -t, t
        for _ in range(80):
            y0 = (lo+hi)/2
            N = np.trapezoid([stress(k*(y-y0)) for y in ys], ys) * b
            if N > 0: lo = y0
            else: hi = y0
        y0 = (lo+hi)/2
        M = np.trapezoid([stress(k*(y-y0))*(y-y0) for y in ys], ys) * b
        et = k*(t/2 - y0); ec = k*(t/2 + y0)
        return M, et, ec
    kap = np.linspace(1e-7, 4.0e-3, 500)
    Ms, ets, ecs = [], [], []
    for k in kap:
        M, et, ec = moment_for_kappa(k)
        Ms.append(M); ets.append(et); ecs.append(ec)
    Ms, ets, ecs = map(np.array, (Ms, ets, ecs))
    iy = np.argmax(ecs >= ey); My = Ms[iy]
    iu = np.argmax(ets >= etu) if np.any(ets >= etu) else len(Ms)-1
    Mu = Ms[iu]
    # sensitivity of the reserve to the tension/compression strength ratio
    reserve_ft = {}
    for ft_alt in (70.0, 90.0, 120.0):
        etu2 = ft_alt / E
        j = np.argmax(ets >= etu2) if np.any(ets >= etu2) else len(Ms)-1
        reserve_ft[str(int(ft_alt))] = float(Ms[j]/My - 1)
    return {"reserve_vs_ft": reserve_ft,"R_mm": R, "sigma_form": sig_form, "ratio_form_fm": sig_form/p["fm"],
            "My_kNm": My/1e6, "Mu_kNm": Mu/1e6, "reserve": Mu/My - 1,
            "kappa": kap[:iu+1].tolist(), "M": (Ms[:iu+1]/1e6).tolist(), "kappa_y": kap[iy],
            "lath_volume_m3_per_m2": 4 * 0.05 * 0.02 * (2*math.pi*R/1000*f/1000) / (math.pi*(D/2000)**2)}

# ----------------------------------------------------------------------------
# Fire (Eqs. 11-12)
# ----------------------------------------------------------------------------
def beta_of_rho(rho):
    (r1, b1), (r2, b2) = I["beta_ref"]
    k = math.log(b1/b2) / math.log(r2/r1)
    return b1 * (rho/r1)**(-k), k

def fire_case():
    rows = []
    g = material("GLB")
    if I["density_mode"] == "linked":
        rho_lo, rho_hi = density_percentiles()          # calculated: 5th-95th percentile of strip density over the Section 3.9 bounds
    else:
        rho_lo, rho_hi = I["fire_rho_range_reported"]   # version 1: assumed range
    b_hi, k = beta_of_rho(rho_lo); b_lo, _ = beta_of_rho(rho_hi); b_c, _ = beta_of_rho(g["rho"])
    b3lo, b3hi = I["beta_3side_GLB"]
    for (bb, hh) in [(120, 200), (200, 400)]:
        for t in (30, 60, 90):
            # one-sided exposure: density-based rate, Eq. (12); three-sided: measured beam rates (Chen et al. 2019)
            for beta, beta3 in ((b_lo, b3lo), (b_hi, b3hi)):
                dchar = beta * t; dred = dchar + I["d0"]
                h1 = max(hh - dred, 0)
                r1 = (h1/hh)**2
                dchar3 = beta3 * t; dred3 = dchar3 + I["d0"]
                h3 = max(hh - dred3, 0); b3 = max(bb - 2*dred3, 0)
                r3 = (b3/bb)*(h3/hh)**2
                rows.append(dict(section=f"{bb}x{hh}", t=t, beta=beta, dchar=dchar, h_res=h1, M1=r1,
                                 beta3=beta3, dchar3=dchar3, h_res3=h3, b_res3=b3, M3=r3))
    return {"beta_GLB_range": (b_lo, b_hi), "beta_GLB_central": b_c, "k_exp": k, "rho_GLB_range": (rho_lo, rho_hi),
            "rho_GLB_used": g["rho"], "rho_GLB_source": g["rho_source"],
            "beta_PSB": beta_of_rho(material("PSB")["rho"])[0], "beta_3side_GLB": I["beta_3side_GLB"],
            "beta_3side_PSB": I["beta_3side_PSB"], "rows": rows}

# ----------------------------------------------------------------------------
# Moisture (Eqs. 13-14)
# ----------------------------------------------------------------------------
def frac_remaining(t_s, D, L_m):
    s = 0.0
    for j in range(200):
        a = (2*j+1)**2 * math.pi**2
        s += 8/a * math.exp(-a * D * t_s / (4 * L_m**2))
    return s

def t90_days(D, L_m):
    lo, hi = 0.0, 3e8
    for _ in range(100):
        mid = (lo+hi)/2
        if frac_remaining(mid, D, L_m) > 0.1: lo = mid
        else: hi = mid
    return (lo+hi)/2/86400

def profile(x_m, t_s, D, L_m):
    # fraction of change achieved at depth x from surface for slab of half-thickness L (surface at x=0)
    X = L_m - x_m   # distance from centre
    s = 0.0
    for j in range(200):
        lam = (2*j+1)*math.pi/(2*L_m)
        s += (4*(-1)**j/((2*j+1)*math.pi)) * math.cos(lam*X) * math.exp(-lam**2*D*t_s)
    return 1 - s

def moisture_case():
    L = I["L_half"]/1000
    res = {f"{D:.1e}": t90_days(D, L) for D in (0.5e-10, 1.0e-10, 1.5e-10, 2.0e-10)}
    def kmod(M, ratio):
        Mp = I["FSP"]; M = min(max(M, I["MC_ref"]), Mp)
        return ratio ** ((M - I["MC_ref"])/(Mp - I["MC_ref"]))
    km = {"E_15": [kmod(15, r) for r in I["kmod_ratio_E"]], "f_15": [kmod(15, r) for r in I["kmod_ratio_f"]],
          "E_20": [kmod(20, r) for r in I["kmod_ratio_E"]], "f_20": [kmod(20, r) for r in I["kmod_ratio_f"]]}
    return {"t90_days": res, "kmod": km}

# ----------------------------------------------------------------------------
# LCA (Eqs. 15-16)
# ----------------------------------------------------------------------------
def lca_case(vol_per_m2):
    out = {}
    for case, comps in vol_per_m2.items():
        stored = 0.0; fossil = {"low": 0.0, "central": 0.0, "high": 0.0}; Dcred = 0.0
        g_stored = 0.0; g_fossil = {"low": 0.0, "central": 0.0, "high": 0.0}; g_D = 0.0
        for prod, V in comps:
            rho = material(prod)["rho"] / (1 + I["MC_density"])
            mb = rho * V * (1 - I["resin"][prod])
            stored += mb * I["CF"] * 44/12
            for lev, ef in zip(("low", "central", "high"), I["EF_A13"][prod]):
                fossil[lev] += (ef + I["EF_A4"][prod]) * V
            Dcred += mb * I["LHV"] * I["eta_el"] / 3.6 * I["grid"]
            # glulam alternative: equal axial/bending stiffness at same depth -> volume scales with E ratio
            Vg = V * material(prod)["E"] / material("GL24h")["E"]
            rg = material("GL24h")["rho"] / (1 + I["MC_density"])
            mg = rg * Vg * (1 - I["resin"]["GL24h"])
            g_stored += mg * I["CF"] * 44/12
            for lev, ef in zip(("low", "central", "high"), I["EF_A13"]["GL24h"]):
                g_fossil[lev] += (ef + I["EF_A4"]["GL24h"]) * Vg
            g_D += mg * I["LHV"] * I["eta_el"] / 3.6 * I["grid"]
        out[case] = dict(V=sum(v for _, v in comps), stored=stored, fossil=fossil, D=Dcred,
                         g_V=sum(v * material(p)["E"]/material("GL24h")["E"] for p, v in comps),
                         g_stored=g_stored, g_fossil=g_fossil, g_D=g_D)
    return out

# ----------------------------------------------------------------------------
# Monte Carlo sensitivity (replaces +/-20% one-at-a-time); version 2 propagates density-linked outputs
# ----------------------------------------------------------------------------
def monte_carlo(N=4000, seed=1):
    rng = np.random.default_rng(seed)
    B = I["MC_bounds"]; keys = list(B)
    X = np.column_stack([rng.uniform(*B[k], N) for k in keys])
    Eax, Efl, Est, Ncap, Rho, Beta, FB, Stored = [], [], [], [], [], [], [], []
    p = material("GLB")
    E0 = strip_modulus()
    for row in X:
        kw = dict(zip(keys, row)); kw = {"Vi": kw["Vf_i"], "Vo": kw["Vf_o"], "n": kw["n"], "Ef": kw["Ef"], "Em": kw["Em"]}
        a, f = culm_moduli(**kw)
        s = strip_modulus(**kw)
        rho_s = strip_density(Vi=kw["Vi"], Vo=kw["Vo"], n=kw["n"])
        Eax.append(a); Efl.append(f); Est.append(s); Rho.append(rho_s)
        if I["density_mode"] == "linked":
            Egl = s                                # GLB modulus IS the calculated strip modulus
        else:
            Egl = I["GLB"]["E"] * s / E0           # version 1: reported product modulus scaled with the lamina modulus
        Nc, *_ = buckling(Egl, p["fc"], 120*200, 120/math.sqrt(12), 2154.0)
        Ncap.append(Nc/1e3)
        Beta.append(beta_of_rho(rho_s)[0])
        FB.append(cm.capacities(CONN, 120.0, 84.0, 12.0, rho_s, 2, 84.0)["F_B"]/1e3)   # reference GLB joint: 120 mm, 2 x M12, bearing limit
        Stored.append(rho_s / (1 + I["MC_density"]) * (1 - I["resin"]["GLB"]) * I["CF"] * 44/12)   # kg CO2 per m3 of GLB
    Y = {"E_ax": np.array(Eax), "E_fl": np.array(Efl), "E_strip": np.array(Est), "N_topchord": np.array(Ncap),
         "rho_strip": np.array(Rho), "beta_1side": np.array(Beta), "F_bearing_refjoint": np.array(FB), "stored_CO2_per_m3": np.array(Stored)}
    from scipy.stats import spearmanr
    sens = {}
    for yk, yv in Y.items():
        sens[yk] = {k: float(spearmanr(X[:, i], yv)[0]) for i, k in enumerate(keys)}
    summ = {yk: dict(mean=float(v.mean()), p5=float(np.percentile(v, 5)), p95=float(np.percentile(v, 95)),
                     cov=float(v.std()/v.mean())) for yk, v in Y.items()}
    return {"keys": keys, "spearman": sens, "summary": summ, "samples": {k: v.tolist() for k, v in Y.items()}}

# ----------------------------------------------------------------------------
def build_results():
    """Evaluates every module under the CURRENT settings (see settings())."""
    R = {"settings": {"density_mode": I["density_mode"], "connection_model": I["connection_model"]}}
    R["materials"] = {pr: {k: material(pr)[k] for k in ("E", "rho", "E_source", "rho_source", "E_reported", "rho_reported")} for pr in ("GLB", "LVB", "PSB", "GL24h")}
    Eax, Efl = culm_moduli()
    R["culm"] = dict(E_ax=Eax, E_fl=Efl, ratio=Efl/Eax, E_strip=strip_modulus(), rho_culm=0.0, rho_strip=strip_density())
    Ro, Ri = I["Do"]/2, I["Do"]/2 - I["t"]; r = np.linspace(Ri, Ro, 4001)
    R["culm"]["rho_culm"] = float(np.trapezoid(rho_local((r-Ri)/I["t"])*r, r)/np.trapezoid(r, r))
    rng = np.random.default_rng(7)
    Ek = [strip_modulus(a, a+0.4) for a in rng.uniform(0.05, 0.55, 10)]
    R["laminate"] = dict(Ek=Ek, EL=laminate_EL(Ek, [20]*10), mean_Ek=float(np.mean(Ek)))
    R["truss"] = truss_case()
    R["portal"] = portal_case()
    R["gridshell"] = gridshell_case()
    R["fire"] = fire_case()
    R["moisture"] = moisture_case()
    sec = R["truss"]["sections"]; nodes = R["truss"]["nodes"]
    vg = vp = 0.0
    for m, a, b, grp in R["truss"]["members"]:
        (x1, y1), (x2, y2) = nodes[a], nodes[b]; L = math.hypot(x2-x1, y2-y1)
        prod, bb, hh = sec[grp]
        if prod == "GLB": vg += L*bb*hh/1e6
        else: vp += L*bb*hh/1e6
    A = 12.0 * I["truss_spacing"]
    vols = {"12 m truss roof": [("GLB", vg/A), ("PSB", vp/A)],
            "18 m grid shell": [("LVB", R["gridshell"]["lath_volume_m3_per_m2"])],
            "Two-storey portal frame": [("GLB", R["portal"]["volume_m3_per_m2"])]}
    R["lca"] = lca_case(vols)
    R["mc"] = monte_carlo()
    R["inputs"] = {k: v for k, v in I.items()}
    return R

def _dump(R, name):
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(R, fh, indent=1, default=lambda o: o if not isinstance(o, (np.floating, np.integer)) else float(o))

if __name__ == "__main__":
    with settings(density="linked", connection="revised"):
        _dump(build_results(), "results.json")                   # primary results of the revised manuscript
    with settings(density="reported", connection="original"):
        _dump(build_results(), "results_reported_original.json")  # version 1 behaviour (regression reference)
    with settings(density="reported", connection="revised"):
        _dump(build_results(), "results_reported_revconn.json")   # isolates the effect of the connection model
    print("done")
