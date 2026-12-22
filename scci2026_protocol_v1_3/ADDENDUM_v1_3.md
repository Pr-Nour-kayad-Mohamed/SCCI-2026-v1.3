# ADDENDUM — PROTOCOLE SCCI-2026 v1.3 (verrouillage ρ_b = B)

**Auteur :** Mohamed Nour Kayad (MENFOP, République de Djibouti) — ORCID à vérifier avant dépôt.
**Parent :** SCCI-2026-v1.2 (manifeste maître 6929171c1505a70c97596d054bb2815fd41c01e894f3a8fe4458ca59bc2d3bff). **Archive liée :** étape 1 (manifeste 51de7cfbe04bd7f3c0bc0a8f9940cf0f8fa8c82228c778047fd6b3e55e2adde1).

## 1. Décision de l'auteur (confirmée)
- Lecture retenue : B (ρ_b = 9,2×10⁻²⁷ kg·m⁻³ ≈ 3,417 × Ω_m ρ_c pour h = 0,68 ; portée moyenne à a = 1 : 3,417^γ ≈ 2,94 Mpc).
- Lecture A conservée uniquement en test de sensibilité.
- Clause de saturation de G2 : l'ordre de convergence n'est pas exigé lorsque le changement fin est ≤ 10⁻⁶ ; le seuil de changement relatif de 10⁻³ reste exigé dans tous les cas.

## 2. Résultats rapportés (exécution Colab, non re-vérifiables sur les fichiers bruts ici)
- G1 à G7 et S0 franchies sur Python 3.13.18 / NumPy 2.4.6 / SciPy 1.16.3 ; mêmes verdicts que sur Python 3.12 / NumPy 1.26.4 / SciPy 1.13.1.
- Écart relatif ≤ 10⁻¹⁰ sur les grandeurs non saturées ; les grandeurs au niveau de l'arrondi concordent à l'ordre de grandeur.
- Marges minimales : G2 spatial ×4,6 ; S0 ×3,3.
- Effet non trivial à β = 1 sur le vide testé (δ_i0 = −0,01) : 0,79 % sur le déplacement, 4,1 % sur la vitesse par rapport à la relativité générale.
- Empreintes : solveur 861c5d89e40e01edfd1341f7c9013b9387058061b29a42b3ccf4d6cbb840d6d0 ; pip freeze 9ac4e8f4c1102e9055b83e80e8decd23cba2a6d2cb4ed891a4137bdc74b2729d ; gates_summary e45e5ea4a3b1b459f625e1212737e7ce679496591b5dc50b2b5a116c86e248ad.

## 3. Périmètre et réouverture
- Solveur sphérique 1D lagrangien, fond ΛCDM prescrit, A ≃ 1, champ quasi statique. G1 est un contrôle de non-régression, non une preuve physique.
- La réouverture est limitée au canal V (intérieur des vides). Elle n'a **aucun effet** sur 𝔉 : o_V reste N tant qu'une version v1.4 n'a pas déposé A_min(V), la sensibilité recalculée avec ce solveur et le k_max autorisé.
- Canal R : neutre (N) jusqu'à validation d'un solveur 3D, de covariances sur catalogues simulés et dépôt d'une version ultérieure.
