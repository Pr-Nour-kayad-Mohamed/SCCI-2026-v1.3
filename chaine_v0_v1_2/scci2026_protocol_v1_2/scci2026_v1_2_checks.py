#!/usr/bin/env python3
# scci2026_v1_2_checks.py
# v1.2 : (i) controle de non-linearite en beta^2 aux cellules reellement utilisees par R et V ;
#        (ii) k_max au-dela duquel SNR(beta=1) >= 3 (reponse lineaire en k, un seul k : proxy, pas un Fisher).
# Reutilise sans modification scci2026_v1_1_response_table.py (meme fichier, meme SHA-256).
import csv, json, os, sys
import numpy as np
from scipy.optimize import brentq
import scci2026_v1_1_response_table as m

CELLS = {"R": (0.14, 0.50), "V": (0.10, 0.57), "R_bord": (0.30, 0.50)}
SIG = {"R": [("DESI_DR1", 0.047), ("ideal", 0.027)], "V": [("BOSS", 0.051 / 0.501)]}


def eps(k, z, lam0, beta=1.0):
    return m.fsig8(k, beta, lam0)[z] / m.fsig8(k, 0.0, lam0)[z] - 1


def main(out):
    rows, kth = [], []
    for lab, lam0 in m.LAM0.items():
        for cell, (k, z) in CELLS.items():
            ref = eps(k, z, lam0, 0.01) / 1e-4
            for b in (1.0, 1 / np.sqrt(6)):
                s = eps(k, z, lam0, b) / b ** 2
                rows.append(dict(reading=lab, cell=cell, k_Mpc=k, z=z, beta=round(float(b), 6),
                                 S=s, S_ref_beta0p01=ref, nonlinearity=s / ref - 1))
        for ch, lst in SIG.items():
            z = 0.50 if ch == "R" else 0.57
            for name, sg in lst:
                f = lambda k: eps(k, z, lam0) - 3 * sg
                try:
                    ks = brentq(f, 0.05, 5.0)
                except ValueError:
                    ks = None
                kth.append(dict(reading=lab, channel=ch, z=z, sigma_name=name, sigma_rel=sg, eps_needed=3 * sg,
                                k_star_Mpc=ks, k_star_h_Mpc=None if ks is None else ks / m.H_LITTLE))
    for name, data in (("linearity_check.csv", rows), ("kmax_thresholds.csv", kth)):
        with open(os.path.join(out, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()))
            w.writeheader()
            w.writerows(data)
    used = [r["nonlinearity"] for r in rows if r["cell"] in ("R", "V")]
    summ = dict(max_nonlinearity_used_cells=float(max(abs(x) for x in used)),
                max_nonlinearity_edge_cell=float(max(abs(r["nonlinearity"]) for r in rows if r["cell"] == "R_bord")))
    json.dump(summ, open(os.path.join(out, "checks_summary.json"), "w"), indent=1, sort_keys=True)
    print(json.dumps(summ, indent=1))
    for r in kth:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
