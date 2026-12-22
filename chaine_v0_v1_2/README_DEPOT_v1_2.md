# SCCI-2026 — protocole v1.2 et chaîne scellée v0 → v1.2 (2026-12-22)
Dépôt du protocole v1.2 avec ses ancêtres, pour que la chaîne de manifestes soit vérifiable.

| Version | Dossier | Manifeste maître (SHA-256 du fichier MANIFEST) | Parent |
|---|---|---|---|
| v0 (remplacé) | scci2026_protocol_v0/ | eaa784d5ca2dde2cf76f2433d711d2ce369c310214f5b0b54ecf474fdf8ff7e4 | — |
| v1 | scci2026_protocol_v1/ | 7dd4ef95e01d5f32d7d7d8c5b8b7f7ecaebb91465234dc6b468b180dfea4d93d | — |
| v1.1 | scci2026_protocol_v1_1/ | d982a45fb5b8ce8f649b13b165c05b3d5da338256ec82085f99226044a79d352 | v1 (7dd4ef95…) |
| v1.2 | scci2026_protocol_v1_2/ | 6929171c1505a70c97596d054bb2815fd41c01e894f3a8fe4458ca59bc2d3bff | v1.1 (d982a45f…) |

Le texte de conclusion de la v1.2 est scci2026_protocol_v1_2/conclusion_v1_2.md.
État à la v1.2 : canaux R et V neutres dans la fonctionnelle de décision ; ρ_b non verrouillé (choix B proposé, confirmation requise) ; aucune validation d'un solveur couplé. Ces points sont traités par la v1.3 (dépôt distinct).
Contrôle : cd scci2026_protocol_v1_2 && sha256sum -c MANIFEST_SCCI2026_v1_2.sha256
Licences : code (.py) Apache-2.0 ; textes, JSON, CSV CC BY 4.0.
