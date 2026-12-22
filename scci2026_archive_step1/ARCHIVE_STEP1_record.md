# Archive — étape 1 : exécution historique des portes G1–G7 (Colab, 2026-12-22)

**Statut : archive de résultats, sans modification du protocole.** Le protocole v1.2 reste inchangé ; le v1.3 sera l'étape suivante.

## 1. Ce qui est archivé
- Exécution du notebook 1D (solveur de coquilles sphériques lagrangiennes + champ caméléon quasi statique, fond ΛCDM prescrit, A ≃ 1) sur Google Colab.
- Pile logicielle : Python 3.13.18, NumPy 2.4.6, SciPy 1.16.3, Linux 6.6.159+ (x86_64, glibc 2.39). pip freeze SHA-256 : 9ac4e8f4c1102e9055b83e80e8decd23cba2a6d2cb4ed891a4137bdc74b2729d.
- Solveur : SHA-256 861c5d89e40e01edfd1341f7c9013b9387058061b29a42b3ccf4d6cbb840d6d0 (identique bit à bit à la version livrée) ; hash normalisé 6eafb398aa1077cf93cfb1c5ccbf8f38068838e9b4b5e089f4efd1698b02d160 vérifié avant exécution.
- Lecture de ρ_b utilisée par défaut : B (ρ_b = 3,417 × Ω_m ρ_c, portée moyenne 2,94 Mpc à a = 1), retenue par délégation de l'auteur (message du 2026-12-22, 08:08) ; confirmation formelle à inscrire au v1.3.

## 2. Résultats
Portes G1, G2, G3, G4, G5, G6, G7 et contrôle S0 : toutes franchies. Marges (valeur / seuil) : G1 8,6×10⁻¹⁰ / 10⁻⁶ ; G2 spatial 2,2×10⁻⁴ / 10⁻³, ordre observé 1,999 (nominal 2) ; G2 temps saturé (≤ 10⁻⁶), ordre 4,0 pour s et p ; G2 boîte ≤ 2×10⁻⁹ ; tolérance du solveur ≤ 1,1×10⁻¹⁶ ; G3 4×10⁻¹⁴ / 10⁻⁶ (effet à β = 1 : 0,79 % sur le déplacement, 4,1 % sur la vitesse) ; G4 1,4×10⁻¹² et 6,2×10⁻⁶ / 10⁻³ ; G5 croisement détecté à N = −0,2054 ; G6 6,0×10⁻⁷ (A) et 4,1×10⁻⁶ (B) / 0,05 ; S0 1,5×10⁻³ / 5×10⁻³.
Détail numérique complet : colab_run_record.json.

## 3. Concordance avec l'exécution de référence (Python 3.12, NumPy 1.26.4, SciPy 1.13.1)
Les JSON de G1, G5 et G7 ont des hash identiques ; G2, G3, G4, G6 et S0 diffèrent par les derniers chiffres des flottants. Écart relatif maximal sur les grandeurs comparées : 3,4×10⁻⁵ (changements de convergence temporelle, déjà au niveau de l'arrondi, ~10⁻¹⁰) ; 1×10⁻¹⁰ ou moins sur toutes les autres. Les verdicts et les marges sont donc reproduits d'une pile à l'autre.

## 4. Limites (à ne pas omettre)
1. Les JSON bruts de Colab ne sont pas inclus dans cette archive : seuls leurs SHA-256 (colab_run_MANIFEST_1D.sha256) et les valeurs imprimées par l'auteur le sont. Pour une vérification complète, joindre G1–G7.json, S0.json, gates_summary.json, pip_freeze.txt et MANIFEST_1D.sha256 issus du dossier de sortie de Colab, puis exécuter `sha256sum -c colab_run_MANIFEST_1D.sha256`.
2. G1 est satisfait par construction lagrangienne (test de non-régression, pas de physique).
3. La validation porte sur des propriétés numériques d'un solveur 1D, sous fond ΛCDM prescrit, A ≃ 1 et approximation quasi statique. Elle ne rouvre pas le canal R (exige un solveur 3D) et ne démontre pas la viabilité du modèle.
4. La clause de saturation de G2 (ordre non exigé si le changement fin ≤ 10⁻⁶) n'était pas dans le protocole v1 : elle sera inscrite au v1.3.

## 5. Chaîne de provenance
protocole v1.2 (manifeste 6929171c1505a70c97596d054bb2815fd41c01e894f3a8fe4458ca59bc2d3bff) → notebook 1D (manifeste 32eef81dfaf1b0824306a15352417066150b53c3250ad98ab03cfae3d4c234f5) → résultats de référence (manifeste 7dcee99ae5433d2e6a47d8989f9d0700e6331de3e5816233ae0d88454a050b20) → cette archive.
