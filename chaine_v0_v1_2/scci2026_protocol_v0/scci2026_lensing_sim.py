#!/usr/bin/env python3
# scci2026_lensing_sim.py
# Simulation et prevision pour le canal lentillage de SCCI-2026 (tube axial, profil logarithmique).
#
# MODELE (manuscrit SCCI-2026, eq. 8-11) : rho(r) = kappa2 / (2 r^2) ; angle de deviation
#   alpha(b) = 4 pi G kappa2 / c^2 * ln(b / r0).
# HYPOTHESES DE SIMULATION (a figer dans le protocole, non issues du manuscrit) :
#   H1. Le tube est rectiligne, d'axe dans le plan du ciel, d'orientation connue a priori.
#   H2. Lentille mince, approximation du ciel plat, longueur angulaire L_ang.
#   H3. Deviation reduite : alpha_red(theta) = A ln(theta/theta0), avec
#       A = (4 pi G kappa2 / c^2) * D_ls / D_s   (sans dimension).
#   H4. Pour une deviation perpendiculaire a l'axe, kappa_c = A/(2 theta) et gamma_1 = -A/(2 theta),
#       gamma_2 = 0 (theta = distance angulaire a l'axe, en radians).
#   H5. Bruit : ellipticite intrinseque sigma_e par composante, sans variance cosmique ni systematique
#       (a ajouter dans la version finale).
#   H6. Cosmologie plate LCDM : Om = 0.31, h = 0.68.
# AUCUNE amplitude n'est supposee : le calcul donne la sensibilite sigma(A) et sa conversion en G*kappa2/c^2.

import argparse, csv, json, os
import numpy as np
from scipy.integrate import quad

C_KM_S = 299792.458
OM, H0 = 0.31, 68.0
C2_OVER_G_KG_PER_M = 1.3466e27
MSUN_KG, PC_M = 1.98847e30, 3.0857e16


def chi(z):
    f = lambda x: 1.0 / np.sqrt(OM * (1 + x) ** 3 + 1 - OM)
    return C_KM_S / H0 * quad(f, 0, z)[0]


def dist_ratio(zl, zs):
    cl, cs = chi(zl), chi(zs)
    return (cs - cl) / cs


def profile(theta):
    return 1.0 / (2.0 * theta)


def bins(theta_min, theta_max, nb):
    e = np.geomspace(theta_min, theta_max, nb + 1)
    return e, np.sqrt(e[:-1] * e[1:])


def sigma_A(n_arcmin2, sigma_e, theta_min, theta_max, L_ang, nb=12):
    e, c = bins(theta_min, theta_max, nb)
    arcmin2_per_rad2 = (180 * 60 / np.pi) ** 2
    area = 2.0 * L_ang * np.diff(e) * arcmin2_per_rad2
    N = n_arcmin2 * area
    info = np.sum(N * profile(c) ** 2 / sigma_e ** 2)
    return float(info ** -0.5)


def A_to_Gk2(A, zl, zs):
    return A / (4 * np.pi * dist_ratio(zl, zs))


def mc_validate(A_true, n, sigma_e, theta_min, theta_max, L_ang, nb, n_rep, seed):
    rng = np.random.default_rng(seed)
    e, c = bins(theta_min, theta_max, nb)
    arcmin2_per_rad2 = (180 * 60 / np.pi) ** 2
    N = rng.poisson(n * 2.0 * L_ang * np.diff(e) * arcmin2_per_rad2, size=(n_rep, nb)).astype(float)
    ests = []
    for k in range(n_rep):
        gbar = -A_true * profile(c) + rng.normal(0, sigma_e / np.sqrt(np.maximum(N[k], 1)))
        w = N[k] * profile(c) ** 2 / sigma_e ** 2
        ests.append(-np.sum(w * gbar / profile(c)) / np.sum(w))
    return float(np.mean(ests)), float(np.std(ests, ddof=1))


def galaxy_level_check(A_true, n, sigma_e, theta_min, theta_max, L_ang, nb, seed):
    rng = np.random.default_rng(seed)
    arcmin2_per_rad2 = (180 * 60 / np.pi) ** 2
    area = 2.0 * L_ang * (theta_max - theta_min)
    Ng = rng.poisson(n * area * arcmin2_per_rad2)
    th = rng.uniform(theta_min, theta_max, Ng)
    g1 = -A_true * profile(th) + rng.normal(0, sigma_e, Ng)
    t = -profile(th)
    est = np.sum(t * g1) / np.sum(t * t)
    sig = sigma_e / np.sqrt(np.sum(t * t))
    return float(est), float(sig), int(Ng)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="./forecast")
    ap.add_argument("--zl", type=float, default=0.05)
    ap.add_argument("--zs", type=float, default=1.0)
    ap.add_argument("--sigma-e", type=float, default=0.26)
    ap.add_argument("--R-void-mpc", type=float, default=62.0)
    ap.add_argument("--theta-min-deg", type=float, default=0.5)
    ap.add_argument("--theta-max-deg", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=20261222)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    DA = chi(a.zl) / (1 + a.zl)
    L_ang = 2 * a.R_void_mpc / DA
    t0, t1 = np.radians(a.theta_min_deg), np.radians(a.theta_max_deg)
    scen = [
        ("Roman_HLWAS_n29.2", 29.2),
        ("Roman_neff_30", 30.0),
        ("Roman_neff_38", 38.0),
        ("DESI_footprint_imagerie_sol_n6_illustratif", 6.0),
    ]
    rows = []
    for name, n in scen:
        for zs in (0.8, a.zs, 1.5):
            sA = sigma_A(n, a.sigma_e, t0, t1, L_ang)
            Gk = A_to_Gk2(sA, a.zl, zs)
            k2_msun_pc = Gk * C2_OVER_G_KG_PER_M * PC_M / MSUN_KG
            rows.append(dict(scenario=name, n_arcmin2=n, z_source=zs, sigma_e=a.sigma_e,
                             L_ang_deg=float(np.degrees(L_ang)), theta_min_deg=a.theta_min_deg,
                             theta_max_deg=a.theta_max_deg, sigma_A=sA,
                             A_5sigma=5 * sA, A_UL95_null=1.645 * sA,
                             sigma_Gk2_c2=Gk, Gk2_c2_5sigma=5 * Gk, Gk2_c2_UL95_null=1.645 * Gk,
                             kappa2_UL95_Msun_per_pc=1.645 * k2_msun_pc))
    p = os.path.join(a.out, "forecast_lensing.csv")
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    sA = sigma_A(29.2, a.sigma_e, t0, t1, L_ang)
    m, s = mc_validate(5 * sA, 29.2, a.sigma_e, t0, t1, L_ang, 12, 2000, a.seed)
    At = 5 * sigma_A(29.2, a.sigma_e, t0, t1, 0.02)
    ests = np.array([galaxy_level_check(At, 29.2, a.sigma_e, t0, t1, 0.02, 12, a.seed + k)[0] for k in range(40)])
    chk = dict(D_A_mpc=DA, L_ang_deg=float(np.degrees(L_ang)),
               mc_binned=dict(A_true=5 * sA, mean=m, std=s, fisher_sigma=sA),
               galaxy_level=dict(A_true=At, mean=float(ests.mean()), sem=float(ests.std(ddof=1) / np.sqrt(len(ests))),
                                 std=float(ests.std(ddof=1)), n_rep=len(ests)))
    with open(os.path.join(a.out, "validation.json"), "w") as f:
        json.dump(chk, f, indent=1, sort_keys=True)
    print(json.dumps(chk, indent=1))


if __name__ == "__main__":
    main()
