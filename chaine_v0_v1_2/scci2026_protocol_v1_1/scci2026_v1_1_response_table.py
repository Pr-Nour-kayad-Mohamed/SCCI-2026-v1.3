#!/usr/bin/env python3
# scci2026_v1_1_response_table.py
# Table de reponse lineaire S(k,z) du canal R et V : croissance (6.5) avec M = 1 + 2 beta^2 Q(k,a).
# HYPOTHESES (figees) : fond LCDM plat (Om=0.31, h=0.68), A ~ 1, memes conditions initiales (a_i=1e-3, D=D'=a_i),
#   lambda_phys(a) = lambda0 * a^(3 gamma), gamma issu de la calibration, a m = a / lambda_phys, k comobile en Mpc^-1.
# Deux lectures de rho_b = 9.2e-27 kg/m3 :
#   A : densite moyenne de matiere a a=1  (lambda0 = 1 Mpc)
#   B : rho_b / (Om rho_c) fois la densite moyenne (lambda0 = (rho_b/(Om rho_c))^gamma Mpc)
# Seuil de protocole : SNR = eps(beta=1)/sigma_rel > 3.

import csv, json, os, sys
import numpy as np
from scipy.integrate import solve_ivp

OM, H_LITTLE = 0.31, 0.68
RHO_B = 9.2e-27
LAM_D, LAM_B_MPC = 0.232e-3, 1.0
MPC_M = 3.08567758e22
G_SI = 6.67430e-11
RHO_D = 5515.0
GAMMA = np.log(LAM_B_MPC * MPC_M / LAM_D) / np.log(RHO_D / RHO_B)
H0_S = H_LITTLE * 100e3 / MPC_M
RHO_C = 3 * H0_S ** 2 / (8 * np.pi * G_SI)
RATIO = RHO_B / (OM * RHO_C)
LAM0 = {"A": 1.0, "B": RATIO ** GAMMA}
KS = (0.05, 0.10, 0.14, 0.20, 0.30)
ZS = (0.50, 0.57, 0.80, 1.00)
BETAS = (1.0, 1 / np.sqrt(6), 0.1)
SIGMA = {"R_DESI_DR1": (0.047, "arXiv 2411.12021 : 4,7 % sur l'amplitude RSD"),
         "R_ideal": (0.027, "MNRAS 483, 3472 : f a 2,7 % (volume (2,5 h^-1 Gpc)^3)"),
         "V_BOSS": (0.051 / 0.501, "arXiv 1904.01030 : f sigma8 = 0,501 +- 0,051")}


def E2(a):
    return OM * a ** -3 + 1 - OM


def dlnH(a):
    return -1.5 * OM * a ** -3 / E2(a)


def fsig8(k, beta, lam0):
    def M(a):
        am = a / (lam0 * a ** (3 * GAMMA))
        return 1 + 2 * beta ** 2 * k ** 2 / (k ** 2 + am ** 2)

    def rhs(N, y):
        a = np.exp(N)
        return [y[1], -(2 + dlnH(a)) * y[1] + 1.5 * OM * a ** -3 / E2(a) * M(a) * y[0]]
    ai = 1e-3
    s = solve_ivp(rhs, [np.log(ai), 0], [ai, ai], rtol=1e-10, atol=1e-13, dense_output=True)
    return {z: s.sol(np.log(1 / (1 + z)))[1] for z in ZS}


def main(out):
    os.makedirs(out, exist_ok=True)
    rows, snr = [], []
    for lab, lam0 in LAM0.items():
        for k in KS:
            gr = fsig8(k, 0.0, lam0)
            small = fsig8(k, 0.1, lam0)
            for b in BETAS:
                m = fsig8(k, b, lam0)
                for z in ZS:
                    eps = m[z] / gr[z] - 1
                    s_small = (small[z] / gr[z] - 1) / 0.01
                    rows.append(dict(reading=lab, k_Mpc=k, z=z, beta=round(float(b), 6), eps=eps,
                                     S_per_beta2=eps / b ** 2, linearity_dev=abs(eps / b ** 2 / s_small - 1)))
    for lab in LAM0:
        for ch, kk, zz, keys in (("R", 0.14, 0.50, ("R_DESI_DR1", "R_ideal")), ("V", 0.10, 0.57, ("V_BOSS",))):
            r = next(x for x in rows if x["reading"] == lab and x["k_Mpc"] == kk and x["z"] == zz and x["beta"] == 1.0)
            for key in keys:
                sg, src = SIGMA[key]
                snr.append(dict(channel=ch, reading=lab, k_Mpc=kk, z=zz, eps_beta1=r["eps"], sigma_rel=sg,
                                SNR_beta1=r["eps"] / sg, beta2_for_SNR3=3 * sg / r["S_per_beta2"],
                                sigma_beta2=sg / r["S_per_beta2"], source=src))
    for name, data in (("response_table.csv", rows), ("snr_table.csv", snr)):
        with open(os.path.join(out, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()))
            w.writeheader()
            w.writerows(data)
    meta = dict(gamma=float(GAMMA), rho_c_h068=float(RHO_C), ratio_rhob_over_Om_rhoc=float(RATIO),
                lam0_B_mpc=float(LAM0["B"]), max_linearity_dev=float(max(r["linearity_dev"] for r in rows if r["beta"] != 0.1 and r["S_per_beta2"] > 1e-5)))
    json.dump(meta, open(os.path.join(out, "response_meta.json"), "w"), indent=1, sort_keys=True)
    print(json.dumps(meta, indent=1))
    for s in snr:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items() if k != "source"})


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
