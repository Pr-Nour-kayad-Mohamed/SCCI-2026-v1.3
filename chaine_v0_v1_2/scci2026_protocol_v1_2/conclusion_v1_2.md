# Conclusion — SCCI-2026, protocole v1.2

**Établi.** La version critique du 10 novembre 2026 fournit un noyau scalaire-tenseur cohérent, et la calibration à deux portées (n_V ≃ 0,3252 ; Λ ≃ 5,31 meV pour β = 1) se reproduit à partir de ses entrées. Le protocole est désormais une chaîne scellée : v0 (remplacé), v1 (fonctionnelle de décision exhaustive sur 324 combinaisons), v1.1 (réponses linéaires), v1.2 (contrôles de non-linéarité et seuils en k).

**Résultat des canaux R et V.** À β = 1 et à portée calibrée, la déviation relative de fσ₈ en régime linéaire vaut 0,32 % (lecture A) ou 2,69 % (lecture B) pour R à k = 0,14 Mpc⁻¹, et 0,14 % ou 1,21 % pour V à k = 0,10 Mpc⁻¹, contre des incertitudes 1σ de référence de 4,7 % (DESI DR1), 2,7 % (borne idéale) et 10,2 % (BOSS). Les rapports signal sur bruit restent inférieurs à 1 : les deux canaux sont insensibles, donc neutres dans 𝔉. La réponse est linéaire en β² à 0,33 % près aux cellules utilisées (1,46 % au bord k = 0,3 Mpc⁻¹).

**Condition de validité.** Ce statut vaut pour k_max ≲ 0,14 Mpc⁻¹ (R) et 0,10 Mpc⁻¹ (V). En lecture B, le seuil SNR = 3 d'un proxy à un seul k est atteint vers k ≈ 0,25 à 0,34 Mpc⁻¹ (R) et 0,56 Mpc⁻¹ (V), c'est-à-dire en régime non linéaire, où la section 5 interdit toute extrapolation sans solveur couplé.

**Non établi.** La compatibilité de laboratoire n'est pas démontrée ; mon estimation de coquille mince suggère une tension à β = 1, et réduire β diminuerait encore la réponse cosmologique en β². Le fond n'est pas résolu, ρ_b n'est pas verrouillé, et les σ de référence proviennent d'autres modèles.

**Conséquence.** Tant que R et V restent neutres, 𝔉 ne peut conclure qu'à REJECTED, REVISE ou UNDETERMINED ; SUPPORTED_PROVISIONAL est inatteignable. La prochaine étape est un solveur couplé non linéaire validé (G1 à G7), des covariances sur catalogues simulés, et le calcul de la charge scalaire des corps de laboratoire.
