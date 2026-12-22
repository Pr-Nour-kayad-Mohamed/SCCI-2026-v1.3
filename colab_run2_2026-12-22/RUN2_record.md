# Colab run 2 — 2026-12-22 (seconde exécution, distincte de l'étape 1)
Source : sorties collées par l'auteur ; les JSON bruts sont dans l'archive Drive scci2026_colab_run_2026-12-22.zip (non incluse ici).
Env : Python 3.13.18 | NumPy 2.4.6 | SciPy 1.16.3 | Linux-6.6.159+-x86_64-with-glibc2.39
pip_freeze.txt SHA-256 : 1ae4155662660414bc15e6eaace51b4ea913a1aa19ae735adbce249dc0a7b5e5 (étape 1 : 9ac4e8f4c1102e9055b83e80e8decd23cba2a6d2cb4ed891a4137bdc74b2729d)
Solveur SHA-256 : 861c5d89e40e01edfd1341f7c9013b9387058061b29a42b3ccf4d6cbb840d6d0 (identique)
Solveur normalisé : 6eafb398aa1077cf93cfb1c5ccbf8f38068838e9b4b5e089f4efd1698b02d160
Verdicts : G1-G7 True, S0 True ; toutes portes franchies : True
Temps (s) : G7 0.06, G1 1.12, G2 13.66, G3 2.35, G4 0.01, G5 2.59, G6 1.81, S0 0.21
Contrôle : sha256sum -c MANIFEST_1D.sha256 -> 9/9 OK

## Comparaison à l'étape 1 (marges comparées, gates_summary.json de la run 2)
Hash identiques : G1, G5, G7. Hash différents : G2, G3, G4, G6, S0, gates_summary.
Marges identiques (même valeur à l'affichage) : G1 (8.5505e-10), G4 large_k (6.1587e-06) et small_k (1.3967e-12), G5 N_cross (-0.20538).
Écarts relatifs ~1e-14 à 1e-12 : G6 A/B, S0 (1.52220e-03), G2 ordres spatiaux observés (~1.99901).
Écarts plus visibles seulement sur des quantités au niveau du bruit (1e-10 à 1e-17) : G2 temps (ordre observé s 3.98169 vs 3.98171, saturé), G3 beta=1e-6 (~4.0e-14, ~1 % relatif), G2 tolérance du solveur de champ.
Conclusion : écarts d'arrondi numérique ; aucun verdict ni aucune marge significative ne change ; tous les seuils restent largement respectés.
Cause probable (non vérifiée) : bibliothèque d'algèbre linéaire, processeur ou threads différents entre sessions ; pip_freeze.txt diffère (1ae41556… vs 9ac4e8f4…).
Note : le champ env de gates_summary.json (run 2) ne contient pas pip_freeze_sha256 ; la différence de hash de ce fichier vient des valeurs numériques.
