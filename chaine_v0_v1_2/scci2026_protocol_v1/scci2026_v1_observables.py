#!/usr/bin/env python3
# scci2026_v1_observables.py
# Estimateurs et verifications unitaires des observables du paragraphe 7 (RSD + AP, vides-galaxies)
# et de la statistique (10.1). Verifications analytiques uniquement : aucun solveur couple ici.

import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss, legval


def legendre(ell, mu):
    c = np.zeros(ell + 1)
    c[ell] = 1.0
    return legval(mu, c)


def ap_map(kf, muf, a_perp, a_par):
    F = np.sqrt((1 - muf ** 2) / a_perp ** 2 + muf ** 2 / a_par ** 2)
    return kf * F, muf / a_par / F


def project_multipoles(Ps, kf, ells, a_perp, a_par, nmu=64):
    x, w = leggauss(nmu)
    kt, mut = ap_map(kf, x, a_perp, a_par)
    vals = Ps(kt, mut)
    pref = 1.0 / (2.0 * a_perp ** 2 * a_par)
    return {l: (2 * l + 1) * pref * np.sum(w * legendre(l, x) * vals) for l in ells}


def kaiser(Pm, b, f):
    return lambda k, mu: (b + f * mu ** 2) ** 2 * Pm(k)


def kaiser_analytic(Pm, k, b, f):
    return {0: (b ** 2 + 2 * b * f / 3 + f ** 2 / 5) * Pm(k),
            2: (4 * b * f / 3 + 4 * f ** 2 / 7) * Pm(k),
            4: (8 * f ** 2 / 35) * Pm(k)}


def jacobian_radial(mu_r, dvr_dr, vr_over_r, aH=1.0):
    return 1.0 + (mu_r ** 2 * dvr_dr + (1 - mu_r ** 2) * vr_over_r) / aH


def chi2(d, m, C, n_mock=None):
    r = d - m
    Ci = np.linalg.inv(C)
    if n_mock is not None:
        p = len(d)
        Ci = Ci * (n_mock - p - 2) / (n_mock - 1)
    return float(r @ Ci @ r)


def run_tests():
    Pm = lambda k: 1.0e4 / (1 + (k / 0.1) ** 2)
    k0, b, f = 0.12, 1.7, 0.8
    res = {}
    num = project_multipoles(kaiser(Pm, b, f), k0, (0, 2, 4), 1.0, 1.0)
    ana = kaiser_analytic(Pm, k0, b, f)
    res["identity_alpha1_kaiser_max_rel_err"] = max(abs(num[l] / ana[l] - 1) for l in (0, 2, 4))
    res["pass_identity_alpha1"] = res["identity_alpha1_kaiser_max_rel_err"] < 1e-12
    ap, al = 1.03, 0.97
    P_const = lambda k, mu: np.full_like(np.asarray(k, float), 5.0)
    m0 = project_multipoles(P_const, 0.1, (0, 2), ap, al)
    res["const_spectrum_monopole_err"] = abs(m0[0] - 5.0 / (ap ** 2 * al))
    res["const_spectrum_quadrupole_abs"] = abs(m0[2])
    res["pass_const_spectrum"] = res["const_spectrum_monopole_err"] < 1e-12 and res["const_spectrum_quadrupole_abs"] < 1e-12
    Ps = kaiser(Pm, b, f)
    a = project_multipoles(Ps, 0.1, (0, 2, 4), ap, al, nmu=48)
    c = project_multipoles(Ps, 0.1, (0, 2, 4), ap, al, nmu=128)
    res["quadrature_convergence_max_rel_diff"] = max(abs(a[l] / c[l] - 1) for l in a)
    res["pass_quadrature"] = res["quadrature_convergence_max_rel_diff"] < 1e-10
    x1 = project_multipoles(Ps, 0.1, (0,), ap, 1.0)[0]
    x2 = project_multipoles(Ps, 0.1, (0,), 1.0, al)[0]
    res["AP_changes_monopole"] = abs(x1 / project_multipoles(Ps, 0.1, (0,), 1.0, 1.0)[0] - 1) > 1e-3 and \
                                  abs(x2 / project_multipoles(Ps, 0.1, (0,), 1.0, 1.0)[0] - 1) > 1e-3
    cc = 0.2
    res["jacobian_uniform_flow_err"] = max(abs(jacobian_radial(m, cc, cc) - (1 + cc)) for m in np.linspace(-1, 1, 9))
    res["pass_jacobian"] = res["jacobian_uniform_flow_err"] < 1e-14
    x, w = leggauss(16)
    mu2 = (1 / 3) * legendre(0, x) + (2 / 3) * legendre(2, x)
    res["mu2_decomposition_err"] = float(np.max(np.abs(mu2 - x ** 2)))
    res["pass_mu2"] = res["mu2_decomposition_err"] < 1e-14
    C = np.diag([1.0, 4.0, 9.0])
    d, m = np.array([1., 2., 3.]), np.zeros(3)
    res["chi2_diag"] = chi2(d, m, C)
    res["pass_chi2_diag"] = abs(res["chi2_diag"] - 3.0) < 1e-12
    res["hartlap_factor_N500_p20"] = (500 - 20 - 2) / (500 - 1)
    res = {k: (bool(v) if isinstance(v, (np.bool_, bool)) else float(v) if isinstance(v, (np.floating, float)) else v) for k, v in res.items()}
    res["all_ok"] = all(v for k, v in res.items() if k.startswith("pass_"))
    return res


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "unit_tests.json"
    r = run_tests()
    json.dump(r, open(out, "w"), indent=1, sort_keys=True)
    print(json.dumps(r, indent=1, sort_keys=True))
    sys.exit(0 if r["all_ok"] else 1)
