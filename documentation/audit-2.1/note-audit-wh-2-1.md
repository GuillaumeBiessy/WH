---
title: "Audit de WH 2.1 contre la 2.0.0 du CRAN"
subtitle: "L'échec sous R-devel qui bloquait la soumission est corrigé dans le code, un bug de predict hérité de la 2.0.0 aussi. La relecture du code R et C++ ne trouve rien de bloquant. Restent une lenteur de predict en extrapolation lointaine, à corriger avant la soumission, et deux choix à confirmer."
surtitre: "WH — note technique"
date: "28 novembre 2026"
pied: "WH 2.0.0.9000 — branche dev — novembre 2026"
---

## La question

La version de développement (`dev`) peut-elle être soumise au CRAN à la place de la 2.0.0 (`master`) ? L'audit a
relu tout le code R et C++ modifié depuis la 2.0.0, rejoué la suite de tests sous les versions de R que le CRAN
contrôle, et reproduit chaque constat de la relecture sur les deux versions installées
(`dev/audit/repro_audit.R`).

## La réponse

Rien de bloquant ne reste dans le code. Trois choses séparent encore `dev` de la soumission :

1. corriger la lenteur de `predict()` en extrapolation lointaine (section « Ce qui reste à corriger ») ;
2. rejouer les contrôles du CRAN sur l'archive finale, par `/cran-tests` que tu tapes toi-même ;
3. ta validation de la promotion de `dev` vers `master`.

## Ce que l'audit a corrigé

### L'échec sous R-devel

Sur `dev`, `test-bugs.R:123` échouait sous toutes les configurations R-devel du banc et sur 7 plates-formes R-hub :
la matrice ajustée `y_hat` portait des noms sur ses dimensions (`names(dim())` valant `age`, `duration`), absents du
bloc extrait de la prédiction, et le test compare cet attribut. Les valeurs étaient égales.

Ces noms viennent des données : `portfolio_LTC$d` a un `dim` nommé. La sélection des paramètres de lissage en 2D
transpose la table, puis la remet dans son sens. Sous R 4.6.2, `t()` efface les noms de `dim()` ; sous R-devel
(`r90926`), `t()` les permute et les garde, comme `aperm()` l'a toujours fait. Un ajustement à paramètres
fixés, qui ne transpose rien, les gardait sous toutes les versions.

| Sortie d'un ajustement 2D | R 4.6.2 | R-devel |
|---|---|---|
| paramètres sélectionnés, table transposée par la sélection | sans noms | **avec noms** |
| paramètres sélectionnés, table non transposée | avec noms | avec noms (déduit, non mesuré) |
| paramètres fixés | avec noms | avec noms |
| `predict()` | sans noms | sans noms |

La sortie dépendait donc du chemin de calcul autant que de la version de R : le défaut était dans le code, pas dans
le test. La NEWS de R-devel n'annonce pas ce changement de `t()` (cherché : `t()`, `aperm`, `names(dim`) ; il est
mesuré sur les deux versions.

Correction : les matrices rendues par un ajustement 2D ne portent plus de noms sur `dim()`, quel que soit le chemin ;
les noms de lignes et de colonnes sont inchangés. Un bloc de `test-bugs.R` vérifie que les quatre chemins rendent les
mêmes attributs.

::: question
Les matrices de sortie perdent les noms de `dim()` dans tous les cas, plutôt que de les porter dans tous les cas. Ce
sens est celui de `predict()` et de l'ajustement par défaut de la 2.0.0 ; il change la sortie d'un ajustement à
paramètres fixés sur des données à `dim` nommé. C'est un choix de la session : une ligne de ta part suffit s'il te
convient, et l'autre sens se pose en une ligne de code.
:::

### Un bug de predict hérité de la 2.0.0

`predict()` sur un ajustement 2D s'arrêtait sur « indice hors limites » quand les deux matrices de pénalité de la
grille de prédiction ont la même taille, c'est-à-dire quand $(q_1 + 1)\,n_1 = (q_2 + 1)\,n_2$ : par exemple
`portfolio_LTC` prédit sur une grille de 30 âges par 30 durées, avec le même ordre $q$ dans les deux dimensions.
`mapply()` fusionnait alors les deux matrices en une seule. Reproduit sur la 2.0.0 comme sur `dev`, corrigé et testé.

### Le reste

- Code que rien ne pouvait atteindre, hérité de la 2.0.0, retiré : `get_omega_pos`, une branche 1D dans le départ de
  la sélection 2D, un avertissement placé après une boucle qui ne sort que sur un succès.
- Les tableaux à une dimension, tels que les rendent `tapply()` ou `table()`, sont acceptés comme des vecteurs : la
  2.0.0 les refusait, `dev` les acceptait sans que la NEWS le dise. C'est maintenant annoncé et testé.
- Une faute de frappe dans l'avertissement des ordres $q > 3$ (« recommanded »).
- Tests ajoutés : l'affichage de `verbose = 1` et `2`, qui est le réglage par défaut et que rien n'exerçait à
  paramètres fixés ; un tableau de 30 cas qui atteint chaque message de refus de `WH()`, de `predict()` et
  d'`output_to_df()`. Le contrôle des exports roxygen ne casse plus sur une copie installée.

## Ce que la relecture a validé

Un agent a lu de bout en bout le code modifié depuis la 2.0.0, sans l'exécuter ; ses constats ont ensuite été
reproduits ici. Lus et trouvés corrects :

- la récurrence de Takahashi et ses décalages de bande, y compris les cas limites $q \geq p$ et $p = q + 1$ : chaque
  terme lu a déjà été calculé ;
- la variance d'extrapolation 2D en C++, équivalente à la boucle R de la 2.0.0, ordre des cellules compris ;
- la forme exacte du log-déterminant 1D, vérifiée à la main pour $q = 1, 2, 3$ ;
- **le stockage bande** : aucune allocation dense de taille $p^2$ ou $p \times m$ hors de `vcov()` ; l'inverse
  sélective alloue une bande $(q+1) \times p$ ;
- aucun test d'égalité exacte entre flottants dans le C++, aucun produit d'indices qui puisse déborder.

## Les contrôles

| Contrôle | Résultat |
|---|---|
| Gate du dépôt (R 4.6.2 de production, OpenBLAS) | 448 attentes, vert |
| Suite sur copie installée, R-devel `r90926`, LAPACK de référence | 448 attentes, 0 problème |
| Suite sur copie installée, R 4.6.2, LAPACK de référence | 448 attentes, 0 problème |
| Suite sur copie installée, R 4.6.2 de production | 448 attentes, 0 problème |
| valgrind (R-hub, exécution `46154578957`) | pas de verdict : toujours en cours à la clôture de l'audit |

La suite comptait 339 attentes à l'ouverture de l'audit (chiffre de la note des tests). Le script
`dev/test_installed.R` rejoue la suite sur une copie installée sous n'importe quel R ; il affiche la taille de
`Rlapack.dll`, qui distingue la LAPACK de référence (3 Mo) de celle d'OpenBLAS (51 Mo) que charge le R de production.

Ces contrôles ne remplacent pas le banc du CRAN : MKL, OpenBLAS du CRAN, sanitizers et les plates-formes R-hub n'ont
pas été rejoués sur le code corrigé.

## Ce qui reste à corriger

::: {.ecart titre="predict() en 2D est plus lent qu'en 2.0.0 quand l'extrapolation dépasse largement la table"}
`portfolio_LTC` (30 × 15) prédit sur une grille de 80 × 40 : **3,7 s sur `dev` contre 1,65 s en 2.0.0**, même R, même
job, deux passes de `dev` à 3,68 et 3,70 s. La variance d'extrapolation boucle maintenant sur les cellules
nouvelles (2 750 ici) là où la 2.0.0 bouclait sur les cellules observées (450). Le gain annoncé par la NEWS, de 20 s
à moins de 3 s, vaut pour une grande table peu étendue (100 × 40 portée à 110 × 45), où les cellules nouvelles sont
les moins nombreuses. La correction consiste à boucler sur le plus petit des deux ensembles ; elle demande sa propre
session, avec sa mesure et son test.
:::

## Constats laissés en l'état

Aucun ne bloque. Les quatre premiers sont reproduits, les suivants viennent de la seule lecture du code.

| Constat | Mesure | Proposition |
|---|---|---|
| Le refus d'un système singulier dépend de la place des poids nuls | 1D, 300 points, $q = 3$, 200 poids nuls : refusé s'ils sont à la fin, accepté s'ils sont au début ; 100 ou 150 poids nuls passent dans les deux sens. La 2.0.0 acceptait les deux, avec un écart relatif de 8e-5 entre les deux sens | laisser : le cas refusé est celui que la NEWS annonce, et le refus est du côté prudent |
| Départ de la sélection 2D sur une table presque vide | 85 % de poids nuls : arrêt sur une erreur brute de `uniroot`, sur les deux versions | laisser, ou un message explicite au prochain cycle |
| Écart-type d'une extrapolation 1D très lointaine | positions −1000 à 1100, $q = 3$ : écart relatif de 1,1e-5 avec `vcov()` (7e-11 en 2.0.0), aucun `NaN` | laisser : hors de tout usage |
| Sélection 2D sur une table dont les derniers âges ont un poids nul | 5, 10 et 14 âges : `dev` ajuste, la 2.0.0 échouait au départ de l'optimiseur | rien : le risque d'un refus après une sélection réussie ne s'est pas reproduit |
| Un PIRLS revenu à son estimation de départ se déclare convergé | [non reproduit]{.pastille .hyp} : aucun cas trouvé qui épuise les divisions du pas | laisser : un pas que 10 divisions n'améliorent pas est un point stationnaire à la précision de la machine |
| En 2D, une extrapolation numériquement singulière rendrait l'erreur brute de LAPACK, là où le 1D rend un message explicite | [non reproduit]{.pastille .hyp} | laisser tant qu'aucun cas ne l'atteint |
| Le test des pivots ne traite pas un poids infini | [non reproduit]{.pastille .hyp} | laisser |
| `backsolve_compact_cpp` ne vérifie pas la longueur de son second membre | [non reproduit]{.pastille .hyp} : tous les appels internes passent la bonne longueur, aucune entrée utilisateur ne l'atteint | une garde au prochain cycle |
| L'objet rendu par `predict()` porte deux composantes internes de plus (`ind_keep`, `n_tot_pred`) | lu dans le code | rien : composantes non documentées |

Les colonnes `d` et `ec` qu'`output_to_df()` calcule sans les rendre restent en place, comme la note de la 2.1 l'a
déjà consigné.

## Ce qui reste à décider

::: question
Le refus d'un système singulier qui dépend de la place des poids nuls : le laisser tel quel, comme proposé, ou le
rendre symétrique avant la soumission ? Le rendre symétrique rouvre la calibration du seuil que tu as validée le
28 novembre (« Oui, les deux »).
:::

La question sur les noms de `dim()` est posée plus haut. La correction de la lenteur de `predict()` ne demande pas
d'arbitrage : c'est une régression contre la version publiée.
