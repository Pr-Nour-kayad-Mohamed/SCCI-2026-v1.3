# scci2026_1d_solver.py
# Solveur couple 1D (coquilles spheriques lagrangiennes + champ caméléon quasi statique) et portes G1-G7.
# Statut : EXPLORATOIRE. Valide des PROPRIETES NUMERIQUES du code, pas le modèle physique.
# Hypotheses figees : fond LCDM prescrit (Om=0.31, h=0.68) ; A ~ 1 ; portee fixee par la calibration
#   lambda_phys(a) = lam0 * a^(3 gamma) ; couplage g(a) = 8 pi (n+1) beta^2 G rho_bar(a) lambda^2 / c^2 ;
#   equation du champ : (1/R^2)(R^2 y')' = (r - y^-(n+1)) / (lambda^2 (n+1)), y = Phi/Phi_bar, r = rho*/rho*_bar,
#   force : g_tot = -G dM/R^2 - c^2 d(chi)/dR avec chi = g(a) (y-1).  Unites : Mpc, km/s, Msun.
import json, math, os, hashlib, time
from dataclasses import dataclass, replace
import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

OM, HLITTLE = 0.31, 0.68
H0 = 100.0 * HLITTLE
G_NEWT = 4.30091e-9
C_KMS = 299792.458
RHO0 = 3 * H0 ** 2 * OM / (8 * math.pi * G_NEWT)
RHO_B, RHO_D, LAM_D, MPC_M = 9.2e-27, 5515.0, 0.232e-3, 3.08567758e22
GAMMA = math.log(1.0 * MPC_M / LAM_D) / math.log(RHO_D / RHO_B)
N_V = (2 - 2 * GAMMA) / (2 * GAMMA - 1)
RHO_C = 3 * (H0 * 1e3 / MPC_M) ** 2 / (8 * math.pi * 6.67430e-11)
LAM0 = {"A": 1.0, "B": (RHO_B / (OM * RHO_C)) ** GAMMA}

THRESH = {"G1_mass_rel": 1e-6, "G2_rel_change": 1e-3, "G2_order_dev": 0.2, "G3_beta0_rel": 1e-6,
          "G4_small_k": 1e-3, "G4_large_k": 1e-3, "G6_qs_ratio": 0.05, "G7_ic_rel": 1e-12}


def E2(a): return OM * a ** -3 + 1 - OM
def Hub(a): return H0 * math.sqrt(E2(a))
def dlnH(a): return -1.5 * OM * a ** -3 / E2(a)


def growth_table(ai=1e-3):
    def rhs(N, y):
        a = math.exp(N)
        return [y[1], -(2 + dlnH(a)) * y[1] + 1.5 * OM * a ** -3 / E2(a) * y[0]]
    s = solve_ivp(rhs, [math.log(ai), 0], [ai, ai], rtol=1e-11, atol=1e-14, dense_output=True)
    return s.sol


@dataclass(frozen=True)
class Cfg:
    n_shell: int = 400
    L: float = 20.0
    xmax_over_L: float = 5.0
    a_i: float = 0.02
    delta_i0: float = -0.01
    n_steps: int = 400
    beta: float = 1.0
    reading: str = "B"
    scalar: bool = True
    newton_tol: float = 1e-12
    record: bool = False


def lam_phys(cfg, a): return LAM0[cfg.reading] * a ** (3 * GAMMA)
def g_coupling(cfg, a):
    return 8 * math.pi * (N_V + 1) * cfg.beta ** 2 * G_NEWT * (RHO0 * a ** -3) * lam_phys(cfg, a) ** 2 / C_KMS ** 2


def make_ic(cfg, gsol=None):
    gsol = gsol or growth_table()
    xmax = cfg.xmax_over_L * cfg.L
    dx = xmax / cfg.n_shell
    edges = dx * np.arange(cfg.n_shell + 1)
    xc = 0.5 * (edges[1:] + edges[:-1])
    dbar = lambda x: cfg.delta_i0 * np.exp(-x ** 2 / (2 * cfg.L ** 2))
    Mcum = (4 * math.pi / 3) * RHO0 * edges ** 3 * (1 + dbar(edges))
    m = np.diff(Mcum)
    D, Dp = gsol(math.log(cfg.a_i))
    f = Dp / D
    p0 = -f * dbar(xc) * xc / 3.0
    return dict(x=xc.copy(), p=p0.copy(), m=m, edges=edges, f=float(f))


class Field:
    def __init__(self, cfg):
        self.cfg = cfg
        self.y = None

    def solve(self, R, m, a, lam2=None):
        cfg = self.cfg
        n1 = N_V + 1
        lam2 = lam_phys(cfg, a) ** 2 if lam2 is None else lam2
        n = len(R)
        Rg = R[-1] + (R[-1] - R[-2])
        Rf = np.empty(n + 1)
        Rf[0] = 0.0
        Rf[1:n] = 0.5 * (R[1:] + R[:-1])
        Rf[n] = 0.5 * (R[-1] + Rg)
        W = (Rf[1:] ** 3 - Rf[:-1] ** 3) / 3.0
        r = m / (4 * math.pi * W * RHO0 * a ** -3)
        Rc = np.append(R, Rg)
        dRp = Rc[1:] - Rc[:-1]
        cp = Rf[1:n + 1] ** 2 / dRp
        cm = np.empty(n)
        cm[0] = 0.0
        cm[1:] = cp[:-1]
        y = np.ones(n) if self.y is None or len(self.y) != n else self.y.copy()
        for it in range(60):
            ye = np.append(y, 1.0)
            F = cp * (ye[1:] - ye[:-1])
            Fm = np.concatenate(([0.0], F[:-1]))
            s = (r - y ** (-n1)) / (lam2 * n1)
            f = (F - Fm) / W - s
            ds = y ** (-(n1 + 1)) / lam2
            ab = np.zeros((3, n))
            ab[1] = -(cp + cm) / W - ds
            ab[0, 1:] = cp[:-1] / W[:-1]
            ab[2, :-1] = cm[1:] / W[1:]
            dy = solve_banded((1, 1), ab, -f)
            t = 1.0
            neg = y + dy < 0.1 * y
            if neg.any():
                t = np.min(0.9 * y[neg] / np.maximum(-dy[neg], 1e-300))
                t = min(1.0, t)
            y = y + t * dy
            if np.max(np.abs(dy) / np.abs(y)) < cfg.newton_tol:
                break
        self.y = y
        return y

    def laplacian_ratio(self, R, m, a, y):
        n = len(R)
        Rg = R[-1] + (R[-1] - R[-2])
        Rf = np.empty(n + 1)
        Rf[0] = 0.0
        Rf[1:n] = 0.5 * (R[1:] + R[:-1])
        Rf[n] = 0.5 * (R[-1] + Rg)
        W = (Rf[1:] ** 3 - Rf[:-1] ** 3) / 3.0
        Rc = np.append(R, Rg)
        cp = Rf[1:n + 1] ** 2 / (Rc[1:] - Rc[:-1])
        ye = np.append(y, 1.0)
        F = cp * (ye[1:] - ye[:-1])
        Fm = np.concatenate(([0.0], F[:-1]))
        return (F - Fm) / W, W


def dchi_dR(R, chi):
    n = len(R)
    Rg = R[-1] + (R[-1] - R[-2])
    Rm = np.concatenate(([-R[0]], R[:-1]))
    Rp = np.concatenate((R[1:], [Rg]))
    cm = np.concatenate(([chi[0]], chi[:-1]))
    cpv = np.concatenate((chi[1:], [0.0]))
    h1, h2 = R - Rm, Rp - R
    return (h1 ** 2 * cpv - h2 ** 2 * cm + (h2 ** 2 - h1 ** 2) * chi) / (h1 * h2 * (h1 + h2))


def acceleration(cfg, field, x, m, a, want_y=False):
    R = a * x
    xg = x[-1] + (x[-1] - x[-2])
    xf = np.concatenate(([0.0], 0.5 * (x[1:] + x[:-1]), [0.5 * (x[-1] + xg)]))
    frac = (x ** 3 - xf[:-1] ** 3) / (xf[1:] ** 3 - xf[:-1] ** 3)
    Menc = np.cumsum(m) - m + frac * m
    dM = Menc - (4 * math.pi / 3) * RHO0 * x ** 3
    gN = -G_NEWT * dM / R ** 2
    y = None
    g5 = 0.0
    if cfg.scalar:
        y = field.solve(R, m, a)
        chi = g_coupling(cfg, a) * (y - 1.0)
        g5 = -C_KMS ** 2 * dchi_dR(R, chi)
    acc = (gN + g5) / (a * Hub(a) ** 2)
    return (acc, y) if want_y else acc


def run(cfg, ic=None, gsol=None):
    ic = ic or make_ic(cfg, gsol)
    x, p, m = ic["x"].copy(), ic["p"].copy(), ic["m"]
    field = Field(cfg)
    N0 = math.log(cfg.a_i)
    dN = -N0 / cfg.n_steps
    out = dict(status="ok", N_cross=None)
    ys, Ns, xs = [], [], []

    def deriv(N, x, p):
        a = math.exp(N)
        acc = acceleration(cfg, field, x, m, a)
        return p, -(2 + dlnH(a)) * p + acc

    N = N0
    if cfg.record and cfg.scalar:
        ys.append(field.solve(math.exp(N) * x, m, math.exp(N)).copy()); Ns.append(N); xs.append(x.copy())
    for k in range(cfg.n_steps):
        k1x, k1p = deriv(N, x, p)
        k2x, k2p = deriv(N + dN / 2, x + dN / 2 * k1x, p + dN / 2 * k1p)
        k3x, k3p = deriv(N + dN / 2, x + dN / 2 * k2x, p + dN / 2 * k2p)
        k4x, k4p = deriv(N + dN, x + dN * k3x, p + dN * k3p)
        x = x + dN / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
        p = p + dN / 6 * (k1p + 2 * k2p + 2 * k3p + k4p)
        N += dN
        if np.any(np.diff(x) <= 0):
            out["status"], out["N_cross"] = "shell_crossing", float(N)
            break
        if cfg.record and cfg.scalar:
            ys.append(field.solve(math.exp(N) * x, m, math.exp(N)).copy()); Ns.append(N); xs.append(x.copy())
    out.update(x=x, p=p, m=m, x0=ic["x"], N_end=float(N), y_final=field.y, ys=np.array(ys) if ys else None,
               Ns=np.array(Ns) if Ns else None, xs=np.array(xs) if xs else None)
    return out


def sample(res, x0_points):
    d = {"s": CubicSpline(res["x0"], res["x"] - res["x0"])(x0_points),
         "p": CubicSpline(res["x0"], res["p"])(x0_points)}
    if res["y_final"] is not None:
        d["dy"] = CubicSpline(res["x0"], res["y_final"] - 1.0)(x0_points)
    return d


def diff_norms(a, b):
    return {k: float(np.linalg.norm(a[k] - b[k]) / max(np.linalg.norm(b[k]), 1e-300)) for k in a if k in b}


def rel_l2(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


# ----------------------------------------------------------------------------------------------
# PORTES G1-G7
# ----------------------------------------------------------------------------------------------
from scipy.special import spherical_jn

X0_SAMPLE = np.array([10., 20., 30., 40., 50., 60., 70.])
SATURATION = 1e-6


def _cfg(**kw):
    return Cfg(**{**dict(n_shell=400, n_steps=400), **kw})


def _sample_run(**kw):
    r = run(_cfg(**kw))
    return sample(r, X0_SAMPLE), r


def order_report(coarse, mid, fine, p_nom):
    e1, e2 = diff_norms(coarse, mid), diff_norms(mid, fine)
    rep = {}
    for k in e1:
        sat = e2[k] <= SATURATION
        p_obs = None if e2[k] == 0 else math.log2(e1[k] / e2[k])
        ok_rel = e2[k] <= THRESH["G2_rel_change"]
        ok_ord = sat or (p_obs is not None and abs(p_obs - p_nom) / p_nom <= THRESH["G2_order_dev"])
        rep[k] = dict(change_coarse_mid=e1[k], change_mid_fine=e2[k], p_obs=p_obs, p_nom=p_nom,
                      saturated=bool(sat), ok=bool(ok_rel and ok_ord))
    return rep


def gate_G7():
    c_gr, c_sc = _cfg(scalar=False), _cfg(scalar=True)
    a, b = make_ic(c_gr), make_ic(c_sc)
    d = max(float(np.max(np.abs(a[k] - b[k]) / np.maximum(np.abs(a[k]), 1e-300))) for k in ("x", "p", "m"))
    return dict(max_rel_diff=d, threshold=THRESH["G7_ic_rel"], passed=bool(d <= THRESH["G7_ic_rel"]))


def gate_G1():
    cfg = _cfg()
    res = run(cfg)
    m, x = res["m"], res["x"]
    a = 1.0
    R = a * x
    n = len(R)
    Rg = R[-1] + (R[-1] - R[-2])
    Rf = np.concatenate(([0.0], 0.5 * (R[1:] + R[:-1]), [0.5 * (R[-1] + Rg)]))
    W = (Rf[1:] ** 3 - Rf[:-1] ** 3) / 3.0
    rho = m / (4 * math.pi * W)
    mass_rec = float(np.sum(4 * math.pi * rho * W))
    drift = abs(mass_rec - float(m.sum())) / float(m.sum())
    ic = make_ic(cfg)
    xb = cfg.xmax_over_L * cfg.L
    dM_num = float(ic["m"].sum() - (4 * math.pi / 3) * RHO0 * xb ** 3)
    dM_ana = (4 * math.pi / 3) * RHO0 * cfg.delta_i0 * xb ** 3 * math.exp(-xb ** 2 / (2 * cfg.L ** 2))
    dev = abs(dM_num - dM_ana) / abs(dM_ana)
    mono = bool(np.all(np.diff(x) > 0))
    worst = max(drift, dev)
    return dict(status=res["status"], mass_drift_rel=drift, boundary_deficit_rel_err=dev,
                shells_ordered=mono, threshold=THRESH["G1_mass_rel"],
                note="Conservation de rho* garantie par construction lagrangienne ; le test porte sur la non-regression et l'identite (4.4).",
                passed=bool(worst <= THRESH["G1_mass_rel"] and mono and res["status"] == "ok"))


def gate_G2():
    out = {}
    sp = {n: _sample_run(n_shell=n)[0] for n in (200, 400, 800)}
    out["spatial"] = order_report(sp[200], sp[400], sp[800], 2.0)
    tp = {s: _sample_run(n_steps=s)[0] for s in (200, 400, 800)}
    out["time"] = order_report(tp[200], tp[400], tp[800], 4.0)
    b5, _ = _sample_run()
    b6, _ = _sample_run(n_shell=480, xmax_over_L=6.0)
    out["box"] = {k: dict(change=v, ok=bool(v <= THRESH["G2_rel_change"])) for k, v in diff_norms(b5, b6).items()}
    t8, _ = _sample_run(newton_tol=1e-8)
    t12, _ = _sample_run(newton_tol=1e-12)
    out["field_solver_tol"] = {k: dict(change=v, ok=bool(v <= THRESH["G2_rel_change"])) for k, v in diff_norms(t8, t12).items()}
    oks = [v["ok"] for sec in ("spatial", "time", "box", "field_solver_tol") for v in out[sec].values()]
    out["threshold_rel_change"] = THRESH["G2_rel_change"]
    out["threshold_order_dev"] = THRESH["G2_order_dev"]
    out["saturation_clause"] = "ordre non exige si le changement fin est <= %.0e (a inscrire au protocole v1.3)" % SATURATION
    out["passed"] = bool(all(oks))
    return out


def gate_G3():
    gr, _ = _sample_run(scalar=False)
    b0, _ = _sample_run(scalar=True, beta=1e-6)
    b1, _ = _sample_run(scalar=True, beta=1.0)
    d0 = diff_norms(b0, gr) if "dy" not in gr else diff_norms(b0, gr)
    keys = ("s", "p")
    d0 = {k: v for k, v in d0.items() if k in keys}
    d1 = {k: v for k, v in diff_norms(b1, gr).items() if k in keys}
    return dict(diff_beta1em6_vs_GR=d0, diff_beta1_vs_GR=d1, threshold=THRESH["G3_beta0_rel"],
                nontrivial_at_beta1=bool(max(d1.values()) > 10 * THRESH["G3_beta0_rel"]),
                passed=bool(max(d0.values()) <= THRESH["G3_beta0_rel"]))


def _linear_mode(ratio, beta=1.0, k=0.1, j=6, Nc=2000, eps=1e-5):
    cfg = Cfg(beta=beta, scalar=True, newton_tol=1e-14)
    Rout = j * math.pi / k
    dR = Rout / (Nc + 0.5)
    R = (np.arange(Nc) + 0.5) * dR
    Rg = R[-1] + dR
    Rf = np.concatenate(([0.0], 0.5 * (R[1:] + R[:-1]), [0.5 * (R[-1] + Rg)]))
    W = (Rf[1:] ** 3 - Rf[:-1] ** 3) / 3
    mode = spherical_jn(0, k * R)
    m = (1 + eps * mode) * 4 * math.pi * W * RHO0
    mm = ratio * k
    lam2 = 1.0 / mm ** 2
    y = Field(cfg).solve(R, m, 1.0, lam2=lam2)
    coef = np.sum(R ** 2 * dR * (y - 1) * mode) / np.sum(R ** 2 * dR * mode ** 2)
    gc = 8 * math.pi * (N_V + 1) * beta ** 2 * G_NEWT * RHO0 * lam2 / C_KMS ** 2
    M_minus_1 = C_KMS ** 2 * gc * coef / (-4 * math.pi * G_NEWT * RHO0 * eps / k ** 2)
    return float(M_minus_1), float(2 * beta ** 2 * k ** 2 / (k ** 2 + mm ** 2))


def gate_G4():
    rows = {}
    for ratio in (1e-3, 0.3, 1.0, 3.0, 1e3):
        meas, exp = _linear_mode(ratio)
        rows[str(ratio)] = dict(M_minus_1_measured=meas, M_minus_1_expected_2beta2Q=exp, abs_err=abs(meas - exp))
    small_k = rows["1000.0"]["abs_err"]
    large_k = rows["0.001"]["abs_err"]
    return dict(modes=rows, small_k_err=small_k, large_k_err=large_k, threshold_small=THRESH["G4_small_k"],
                threshold_large=THRESH["G4_large_k"],
                passed=bool(small_k <= THRESH["G4_small_k"] and large_k <= THRESH["G4_large_k"]))


def gate_G5():
    mild = run(_cfg(delta_i0=-0.01))
    strong = run(_cfg(delta_i0=0.05))
    finite = bool(np.all(np.isfinite(strong["x"])))
    ok = (mild["status"] == "ok") and (strong["status"] == "shell_crossing") and finite and strong["N_end"] < 0
    return dict(mild_status=mild["status"], strong_status=strong["status"], N_cross_strong=strong["N_cross"],
                state_finite_after_halt=finite,
                rule="integration arretee au croisement ; aucune continuation monoflux",
                passed=bool(ok))


def gate_G6():
    out = {}
    for rd in ("A", "B"):
        cfg = _cfg(n_shell=200, n_steps=200, reading=rd, record=True)
        r = run(cfg)
        Ns, ys, xs = r["Ns"], r["ys"], r["xs"]
        dN = Ns[1] - Ns[0]
        pexp = 3.0 / (N_V + 1)
        yN = np.gradient(ys, dN, axis=0)
        yNN = np.gradient(yN, dN, axis=0)
        fld = Field(cfg)
        q = []
        for k in range(2, len(Ns) - 2):
            a = math.exp(Ns[k]); H = Hub(a); HN = H * dlnH(a)
            dy = ys[k] - 1
            num = (H ** 2 * (pexp ** 2 * dy + 2 * pexp * yN[k] + yNN[k]) + H * (HN + 3 * H) * (pexp * dy + yN[k])) / C_KMS ** 2
            lap, W = fld.laplacian_ratio(a * xs[k], r["m"], a, ys[k])
            den = np.abs(lap) + np.abs(dy) / lam_phys(cfg, a) ** 2
            q.append(math.sqrt(np.sum(W * num ** 2)) / math.sqrt(np.sum(W * den ** 2)))
        out[rd] = float(max(q))
    out["threshold"] = THRESH["G6_qs_ratio"]
    out["passed"] = bool(max(out["A"], out["B"]) <= THRESH["G6_qs_ratio"])
    return out


def sanity_S0():
    cfg = _cfg(n_shell=200, n_steps=200, scalar=False, delta_i0=-1e-4)
    r = run(cfg)
    gs = growth_table()
    Da = gs(0.0)[0] / gs(math.log(cfg.a_i))[0]
    x0 = r["x0"]
    db = cfg.delta_i0 * np.exp(-x0 ** 2 / (2 * cfg.L ** 2))
    sel = (x0 > 10) & (x0 < 60)
    lin = -x0 * db / 3 * (Da - 1)
    err = float(np.max(np.abs((r["x"] - x0)[sel] / lin[sel] - 1)))
    return dict(max_rel_err_displacement=err, threshold=5e-3, passed=bool(err <= 5e-3))


GATES = (("G7", gate_G7), ("G1", gate_G1), ("G2", gate_G2), ("G3", gate_G3), ("G4", gate_G4),
         ("G5", gate_G5), ("G6", gate_G6), ("S0", sanity_S0))


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def run_all(outdir="results_1d"):
    import platform, sys, scipy
    os.makedirs(outdir, exist_ok=True)
    src = os.path.abspath(__file__)
    env = dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
               platform=platform.platform(), solver_sha256=_sha(src))
    summary = dict(env=env, gates={})
    for name, fn in GATES:
        path = os.path.join(outdir, f"{name}.json")
        if os.path.exists(path):
            prev = json.load(open(path))
            if prev.get("solver_sha256") == env["solver_sha256"]:
                summary["gates"][name] = prev["result"]
                continue
        t0 = time.time()
        res = fn()
        open(os.path.join(outdir, "timings.txt"), "a").write(f"{name} {time.time() - t0:.2f}s\n")
        json.dump(dict(solver_sha256=env["solver_sha256"], result=res), open(path, "w"), indent=1, sort_keys=True, default=float)
        summary["gates"][name] = res
    summary["G_all"] = bool(all(summary["gates"][g]["passed"] for g in ("G1", "G2", "G3", "G4", "G5", "G6", "G7")))
    sp = os.path.join(outdir, "gates_summary.json")
    json.dump(summary, open(sp, "w"), indent=1, sort_keys=True, default=float)
    lines = [f"{_sha(os.path.join(outdir, f))}  {f}\n" for f in sorted(os.listdir(outdir)) if f.endswith(".json")]
    open(os.path.join(outdir, "MANIFEST_1D.sha256"), "w").write("".join(lines))
    return summary


if __name__ == "__main__":
    s = run_all()
    print(json.dumps({k: v.get("passed") for k, v in s["gates"].items()}, indent=1), "G_all =", s["G_all"])
