# QCAJam : menu « Données de panel » (version 1)

Statut : **proposition à valider**, aucun code écrit. Fichier non commité.

## 1. Intention

Permettre d'analyser des données de panel (cas × périodes) dans QCAJam avec les diagnostics de
García-Castro & Ariño (2016) : consistance et couverture **poolées**, **entre périodes**
et **intra-cas**, plus leurs distances. Pas de nouveau paquet R : sommes de minimums,
vérifiables à la main (aucun problème de licence).

## 2. Périmètre

Version 1, inclus :
- données de panel en **format long** (une ligne par cas et par période) ;
- analyses **QCA sufficiency** et **QCA necessity** ;
- identifiant et période dans deux variables, **ou** dans une seule colonne à découper (cas `id1-2012`).

Exclus (versions suivantes) : panel en format large (une colonne par année, conversion automatique),
données d'événements datés / ordre (TQCA de Caren & Panofsky ; Ragin & Strand), trajectoires,
méthodes de minimisation spécifiques au panel.

## 3. Interface

Nouveau sous-menu **« Panel data »** (replié) dans QCA sufficiency et QCA necessity,
placé avant « Deviant cases ».

| Option | Détail |
|---|---|
| Case une case « Panel data » | désactivée par défaut ; active tout le reste |
| Identification | liste : « Two variables (case, period) » ou « One column to split » |
| Case variable / Period variable | si deux variables |
| Column to split + separator + « case first / period first » | si une colonne (défaut : séparateur « - », cas en premier) |
| Show per-period table | cochée par défaut |
| Show per-case table | cochée par défaut ; option de tri (consistance croissante) |

Le fichier doit rester en **format long** ; la calibration se fait avant, comme aujourd'hui.

## 4. Calculs (X : configuration ou solution ; Y : résultat ; i cas, t période)

Suffisance (pour la nécessité, on échange numérateur de consistance et couverture) :

- POCONS = ΣΣ min(X,Y) / ΣΣ X ; POCOV = ΣΣ min(X,Y) / ΣΣ Y
- BECONS_t = Σᵢ min / Σᵢ X, BECOV_t = Σᵢ min / Σᵢ Y (une valeur par période)
- WICONS_i = Σₜ min / Σₜ X, WICOV_i = Σₜ min / Σₜ Y (une valeur par cas)
- Distance : D = √(Σ (v/Σv − 1/n)²) / √(1 − 1/n), avec n = T (entre) ou N (intra) ;
  distance ajustée = D / √(n / (n² + 3n + 2)).
- Lecture : distance ajustée > 0,1 ou 0,2 ⇒ structure de panel (entre = effets de période, intra = effets de cas).

Appliqué à chaque configuration de chaque modèle de la solution et à la solution entière
(sufficiency), à chaque condition et à l'union des conditions (necessity).
Le choix de n est notre interprétation de l'article (non précisé) : à le dire dans l'aide du module.

## 5. Résultats

1. **Tableau poolé / distances** : par configuration (et solution) : POCONS, POCOV, distance entre, distance intra, avec libellé « structure de panel possible » selon les seuils.
2. **Tableau par période** : BECONS, BECOV par année.
3. **Tableau par cas** : WICONS, WICOV par cas (71 lignes dans l'exemple, d'où le tri).
4. Note de bas de tableau : définitions et réserve sur n, référence García-Castro & Ariño (2016) ajoutée à `00refs.yaml`.

## 6. Données manquantes

Suppression par ligne (cas × période), plus par cas entier. Nombre de lignes retirées affiché ;
panel déséquilibré signalé (nombre de périodes par cas). Décision à valider : on garde les cas
ayant moins de périodes dans les calculs entre/intra (leurs sommes portent sur les périodes présentes).

## 7. Vérification

- Les consistances poolées sont comparées à `QCA::pof` (écart 0 exigé).
- BECONS d'une année recalculé à la main.
- Test sur un panel équilibré (le fichier réel de l'utilisateur, **qui reste local et hors dépôt**) et sur un panel synthétique déséquilibré dérivé de Lipset, qui pourra être versé en exemple.
- Réinstallation du module via `jmvtools::install()` et contrôle dans jamovi.

## 8. Points ouverts

1. Convention de n pour la distance ajustée (T/N retenu), à confirmer si possible auprès des auteurs.
2. Longueur du tableau par cas : tri seul, ou option « les k cas les plus éloignés ».
3. Table de vérité et minimisation inchangées (lignes poolées) : suffisant pour la v1, à revoir après usage.
4. Format large et événements : versions ultérieures.

## 9. Effort estimé

1 à 2 sessions de travail pour le calcul et les tableaux, plus 1 pour l'interface et les tests.
