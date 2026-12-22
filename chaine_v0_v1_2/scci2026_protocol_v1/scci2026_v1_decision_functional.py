#!/usr/bin/env python3
# scci2026_v1_decision_functional.py
# Fonctionnelle de decision F du protocole SCCI-2026 v1.
#
# F : (G, o_L, o_S, o_R, o_V, K) -> verdict, totale sur TOUT l'espace des entrees.
#   G  : booleen, toutes les portes numeriques (section 10) sont franchies.
#   o_t: resultat du test t dans {R (refute), P (preuve positive), N (neutre)}.
#        L = laboratoire (MICROSCOPE + Yukawa), S = fond SN Ia  (tests de type NUL) ;
#        R = RSD+AP (multipoles), V = correlation vides-galaxies (tests de type SIGNAL).
#   K  : booleen, parametres de signal coherents entre canaux R et V.
# Entree manquante (None ou NaN) => resultat N, jamais d'exception : premier usage sans etat anterieur.
#
# Verdicts : INVALID_NUMERICS, REJECTED, REVISE, UNDETERMINED, SUPPORTED_PROVISIONAL.
# Ordre de severite : SUPPORTED_PROVISIONAL < UNDETERMINED < REVISE < REJECTED (INVALID_NUMERICS hors ordre).

import csv, itertools, json, math, os, sys

OUT = ("R", "P", "N")
VERDICTS = ("INVALID_NUMERICS", "SUPPORTED_PROVISIONAL", "UNDETERMINED", "REVISE", "REJECTED")
SEVERITY = {"SUPPORTED_PROVISIONAL": 0, "UNDETERMINED": 1, "REVISE": 2, "REJECTED": 3}


def _missing(*xs):
    return any(x is None or (isinstance(x, float) and math.isnan(x)) for x in xs)


def outcome_signal(sensitive, ul_below_amin, detect, amin_set=True):
    if _missing(sensitive, ul_below_amin, detect) or not amin_set:
        return "N", "A_MIN_UNSET_OR_MISSING"
    if not sensitive:
        return "N", "INSENSITIVE"
    if ul_below_amin:
        return "R", "ANOMALY_SIGNAL_BELOW_AMIN" if detect else "UL_BELOW_AMIN"
    if detect:
        return "P", "DETECTED"
    return "N", "NO_SIGNAL_NOT_REFUTED"


def outcome_null(sensitive, exceeds_tol, within_tol):
    if _missing(sensitive, exceeds_tol, within_tol):
        return "N", "MISSING_INPUT"
    if exceeds_tol and within_tol:
        return "N", "IMPOSSIBLE_INPUT"
    if exceeds_tol:
        return "R", "EXCEEDS_TOL"
    if not sensitive:
        return "N", "INSENSITIVE"
    if within_tol:
        return "P", "COMPATIBLE"
    return "N", "NOT_DECISIVE"


def F(G, oL, oS, oR, oV, K):
    if G is not True:
        return "INVALID_NUMERICS"
    tests = (oL, oS, oR, oV)
    if any(t not in OUT for t in tests):
        tests = tuple(t if t in OUT else "N" for t in tests)
        oL, oS, oR, oV = tests
    n_ref = sum(t == "R" for t in tests)
    if oL == "R" or n_ref >= 2:
        return "REJECTED"
    if n_ref == 1:
        return "REVISE"
    n_det = (oR == "P") + (oV == "P")
    if n_det >= 2:
        if K is not True:
            return "REVISE"
        return "SUPPORTED_PROVISIONAL" if oL == "P" else "UNDETERMINED"
    return "UNDETERMINED"


def enumerate_all():
    rows = []
    for G in (True, False):
        for oL, oS, oR, oV in itertools.product(OUT, repeat=4):
            for K in (True, False):
                rows.append(dict(G=G, o_L=oL, o_S=oS, o_R=oR, o_V=oV, K=K, verdict=F(G, oL, oS, oR, oV, K)))
    return rows


def check_properties(rows):
    res, ok = {}, True
    tab = {(r["G"], r["o_L"], r["o_S"], r["o_R"], r["o_V"], r["K"]): r["verdict"] for r in rows}
    res["n_combinations"] = len(rows)
    res["expected_n_combinations"] = 2 * 3 ** 4 * 2
    res["totality_and_range"] = all(v in VERDICTS for v in tab.values()) and len(rows) == res["expected_n_combinations"]
    res["G_false_implies_invalid"] = all(v == "INVALID_NUMERICS" for k, v in tab.items() if not k[0])
    res["G_true_never_invalid"] = all(v != "INVALID_NUMERICS" for k, v in tab.items() if k[0])
    res["any_R_implies_rejected_or_revise"] = all(
        v in ("REJECTED", "REVISE") for k, v in tab.items() if k[0] and "R" in k[1:5])
    res["L_refute_implies_rejected"] = all(v == "REJECTED" for k, v in tab.items() if k[0] and k[1] == "R")
    res["supported_requires"] = all(
        (k[1] == "P" and k[5] and "R" not in k[1:5] and (k[3] == "P") + (k[4] == "P") >= 2)
        for k, v in tab.items() if v == "SUPPORTED_PROVISIONAL")
    mono, anti = True, True
    for k, v in tab.items():
        if not k[0]:
            continue
        for i in (1, 2, 3, 4):
            kk = list(k)
            kk[i] = "R"
            w = tab[tuple(kk)]
            if SEVERITY[w] < SEVERITY[v]:
                mono = False
            kk = list(k)
            if k[i] == "P":
                kk[i] = "N"
                if tab[tuple(kk)] == "SUPPORTED_PROVISIONAL" and v != "SUPPORTED_PROVISIONAL":
                    anti = False
    res["monotone_in_refutation"] = mono
    res["support_not_created_by_removing_evidence"] = anti
    res["K_irrelevant_unless_two_detections"] = all(
        tab[(k[0], k[1], k[2], k[3], k[4], True)] == tab[(k[0], k[1], k[2], k[3], k[4], False)]
        for k in tab if k[0] and ((k[3] == "P") + (k[4] == "P") < 2))
    counts = {}
    for v in tab.values():
        counts[v] = counts.get(v, 0) + 1
    res["counts_by_verdict"] = counts
    res["all_ok"] = all(v is True for kk, v in res.items() if isinstance(v, bool))
    return res


def outcome_tables():
    sig, nul = [], []
    for s, b, d in itertools.product((True, False), repeat=3):
        o, why = outcome_signal(s, b, d)
        sig.append(dict(type="signal", sensitive=s, ul_below_amin=b, detect=d, outcome=o, reason=why))
    for s, e, w in itertools.product((True, False), repeat=3):
        o, why = outcome_null(s, e, w)
        nul.append(dict(type="null", sensitive=s, exceeds_tol=e, within_tol=w, outcome=o, reason=why))
    sig.append(dict(type="signal", sensitive="", ul_below_amin="", detect="", outcome=outcome_signal(None, None, None)[0],
                    reason=outcome_signal(None, None, None)[1]))
    nul.append(dict(type="null", sensitive="", exceeds_tol="", within_tol="", outcome=outcome_null(None, None, None)[0],
                    reason=outcome_null(None, None, None)[1]))
    sig.append(dict(type="signal", sensitive="True", ul_below_amin="True", detect="True", outcome=outcome_signal(True, True, True, amin_set=False)[0],
                    reason="A_MIN_UNSET (amin_set=False)"))
    return sig, nul


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(out, exist_ok=True)
    rows = enumerate_all()
    write_csv(os.path.join(out, "decision_table_all_combinations.csv"), rows)
    sig, nul = outcome_tables()
    write_csv(os.path.join(out, "outcome_tables.csv"), sig + nul)
    res = check_properties(rows)
    with open(os.path.join(out, "functional_verification.json"), "w") as f:
        json.dump(res, f, indent=1, sort_keys=True)
    print(json.dumps(res, indent=1, sort_keys=True))
    sys.exit(0 if res["all_ok"] else 1)
