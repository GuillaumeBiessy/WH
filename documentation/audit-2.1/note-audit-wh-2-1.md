---
title: "Audit de WH 2.1 contre la 2.0.0 du CRAN"
subtitle: "Tous les défauts relevés par l'audit sont corrigés, dont le refus d'un système singulier, qui ne dépend plus de l'ordre des données, et l'extrapolation 1D lointaine, fausse aussi en 2.0.0, maintenant exacte. La suite passe sous R-devel et sous la LAPACK de référence. L'extrapolation 2D lointaine, fausse elle aussi en 2.0.0, est maintenant exacte."
surtitre: "WH — note technique"
date: "28 novembre 2026"
pied: "WH 2.0.0.9000 — branche dev — novembre 2026"
---

## La question

La version de développement (`dev`) peut-elle être soumise au CRAN à la place de la 2.0.0 (`master`) ? L'audit a
relu tout le code R et C++ modifié depuis la 2.0.0, rejoué la suite de tests sous les versions de R que le CRAN
contrôle, et reproduit chaque constat de la relecture sur les deux versions installées
(`dev/audit/repro_audit.R`). Tu as ensuite demandé, le 28 novembre : « On corrige tous les défauts restants. »

## La réponse

Tous les défauts relevés par l'audit sont corrigés dans le code. Les deux derniers, les extrapolations 1D et 2D lointaines, fausses aussi en 2.0.0, le sont par des méthodes exactes (sections « L'écart-type d'une extrapolation 1D très lointaine » et « L'extrapolation 2D lointaine »). Trois choses séparent donc `dev` de la soumission :

1. préparer l'archive : le numéro de version dans `DESCRIPTION` (aujourd'hui `2.0.0.9000`), le titre de la
   NEWS (« development version ») et `cran-comments.md`, qui porte encore le texte de la 2.0.0 ;
2. rejouer les contrôles du CRAN sur cette archive finale, par `/cran-tests` que tu tapes toi-même ;
3. ta validation de la promotion de `dev` vers `master`.

## Ce que l'audit a corrigé

### L'échec sous R-devel

Sur `dev`, `test-bugs.R:123` échouait sous toutes les configurations R-devel du banc et sur 7 plates-formes R-hub :
la matrice ajustée `y_hat` portait des noms sur ses dimensions (`names(dim())` valant `age`, `duration`), absents du
bloc extrait de la prédiction, et le test compare cet attribut. Les valeurs étaient égales.

Ces noms viennent des données : `portfolio_LTC$d` a un `dim` nommé. La sélection des paramètres de lissage en 2D
transpose la table, puis la remet dans son sens. Sous R 4.6.2, `t()` efface les noms de `dim()`. Sous R-devel
(`r90926`), `t()` les permute et les garde, comme `aperm()` l'a toujours fait. Un ajustement à paramètres
fixés, qui ne transpose rien, les gardait sous toutes les versions.

| Sortie d'un ajustement 2D | R 4.6.2 | R-devel |
|---|---|---|
| paramètres sélectionnés, table transposée par la sélection | sans noms | **avec noms** |
| paramètres sélectionnés, table non transposée | avec noms | avec noms (déduit, non mesuré) |
| paramètres fixés | avec noms | avec noms |
| `predict()` | sans noms | sans noms |

La sortie dépendait donc du chemin de calcul autant que de la version de R : le défaut était dans le code, pas dans
le test. La NEWS de R-devel n'annonce pas ce changement de `t()` (termes cherchés : `t()`, `aperm`, `names(dim`) ;
il a été mesuré sur les deux versions.

Correction : les matrices rendues par un ajustement 2D ne portent plus de noms sur `dim()`, quel que soit le chemin ;
les noms de lignes et de colonnes sont inchangés, et c'est d'eux que `predict()` lit les positions. Tu as validé ce
sens le 28 novembre (« Oui, sans noms »). Un bloc de `test-bugs.R` vérifie que les quatre chemins rendent les mêmes
attributs.

### Un bug de predict hérité de la 2.0.0

`predict()` sur un ajustement 2D s'arrêtait sur « indice hors limites » quand les deux matrices de pénalité de la
grille de prédiction ont la même taille, c'est-à-dire quand $(q_1 + 1)\,n_1 = (q_2 + 1)\,n_2$ : par exemple
`portfolio_LTC` prédit sur une grille de 30 âges par 30 durées, avec le même ordre $q$ dans les deux dimensions.
`mapply()` fusionnait alors les deux matrices en une seule. Reproduit sur la 2.0.0 comme sur `dev`, corrigé et testé.

### L'écart-type d'une extrapolation 1D très lointaine

L'audit avait relevé que l'écart-type des positions extrapolées loin des données s'écartait de `vcov()`. Tu as
demandé le 28 novembre un calcul exact (« Pour le point 8 je pense que l'on veut un calcul exact »). Une résolution
dense par QR du problème, prise pour référence, a montré que le défaut était plus large : `predict()` résolvait le
système pénalisé étendu aux positions nouvelles, dont le conditionnement croît avec leur nombre, et `vcov()` comme
la 2.0.0 reposaient sur le même calcul. À $q = 3$, paramètre de lissage sélectionné, 1 000 positions au-delà de
`portfolio_mort`, les **valeurs** extrapolées elles-mêmes étaient fausses de 1 à 2,4 fois leur taille, leurs
écarts-types de 68 %, et les valeurs rendues sur les positions observées s'écartaient de l'ajustement de 5e-4.

**La méthode.** Au-delà de la dernière position observée, la loi a posteriori du lissage est une marche aléatoire
d'ordre $q$ partant du bord. On suit l'état $x_t = (y_t, \nabla y_t, \dots, \nabla^{q-1} y_t)$, la valeur et ses
différences arrière ; chaque pas ajoute à la différence d'ordre $q - 1$ une innovation de variance $1 / \lambda$,
qui se cumule vers le haut : $x_{t+1} = U x_t + \mathbf{1}\,\varepsilon$, avec $U$ triangulaire supérieure de uns.

- La valeur prolonge l'ajustement par un polynôme de degré $q - 1$ :
  $y_{n+t} = \sum_{l=1}^{q} \binom{t + l - 2}{l - 1} \nabla^{l-1} y_n$.
- La covariance de l'état au bord vaut $T' A^{-1} T = G' G$, avec $G = R^{-T} T$, où $T$ porte les coefficients
  des différences et $R$ est le facteur de Cholesky de l'ajustement : $T$ ne vit que sur les $q$ dernières lignes,
  $G$ aussi, et seul le dernier bloc $q \times q$ de $R$ intervient.
- La variance au pas $t$ s'écrit en forme close :
  $a_t' C\, a_t + \frac{1}{\lambda} \sum_{j=0}^{t-1} \binom{j + q - 1}{q - 1}^2$, où $a_t$ est le vecteur des
  coefficients binomiaux de la valeur, identique à la marche itérée $C \leftarrow U C U' + \mathbf{1}\mathbf{1}' / \lambda$.
- Le bord gauche est le bord droit de la série retournée, dont la pénalité est la même : une factorisation bande
  de plus, de la taille des données.
- Sur les positions observées, `predict()` rend l'ajustement lui-même. `vcov()` reconstruit la covariance entière,
  blocs observé, croisé et extrapolé, à partir des mêmes éléments ; c'est le seul calcul dense, comme avant.

Aucun système n'est plus résolu sur les positions nouvelles : le coût est linéaire en leur nombre,
$O((n + m)\,q^2)$, en stockage bande. Le refus d'une extrapolation 1D « trop lointaine pour la double précision »
n'a plus d'objet et disparaît : `dev` refusait encore 50 000 positions à $q = 2$.

**Les mesures**, contre deux QR denses du problème augmenté (celle de LINPACK et celle, pivotée, de LAPACK), écart
relatif maximal sur les positions extrapolées, R 4.6.2 de production. Après correction, chaque écart est de l'ordre
de celui des deux QR entre elles : c'est le bruit de la référence.

| Cas (`portfolio_mort`) | 2.0.0 | `dev` avant | `dev` après | écart des deux QR entre elles |
|---|--:|--:|--:|--:|
| $q = 3$, λ sélectionné, 1 000 positions à gauche : valeurs | 1,0 | 0,98 | 1,8e-10 | 9,6e-11 |
| même cas, écarts-types | 0,68 | 0,65 | 6,3e-10 | 6,5e-10 |
| $q = 3$, λ sélectionné, 1 000 positions à droite : valeurs | 2,3 | 2,2 | 9,1e-9 | 7,7e-9 |
| même cas, écarts-types | 0,67 | 0,65 | 1,1e-9 | 1,1e-9 |
| $q = 2$, λ sélectionné, 2 000 positions à droite : valeurs / écarts-types | 2,3e-3 / 2,6e-4 | 2,2e-3 / 2,5e-4 | 5,5e-11 / 6,7e-12 | 2,7e-11 / 5,9e-12 |
| `vcov()`, régression, $q = 3$, 1 000 positions de chaque côté (écart maximal rapporté au plus grand terme) | 3,3 | 3,3 | 2,0e-9 | — |
| `predict()`, $q = 3$, 50 000 positions | 10,5 s | 0,06 s | 0,06 s | — |

À $\lambda = 10^3$ fixé, $q = 2$, les valeurs extrapolées s'écartent de la QR de 1,4e-8 : ce n'est pas un défaut
de calcul. Le PIRLS rend une estimation qui diffère de 9e-10 de la solution exacte de son dernier système, que la
QR prolonge ; `predict()` prolonge l'estimation rendue, celle qu'affichent `print()` et `plot()`.

Le brief de la correction demandait de calculer l'état au bord sans soustraire de valeurs voisines. Mesuré : l'état
tiré des différences de l'ajustement et l'état tiré de $G' R^{-T} \,(\text{second membre})$, qui n'en soustrait
aucune, s'accordent de 2e-13 à 2,7e-10, hors le cas du PIRLS ci-dessus ; les différences ont été gardées parce qu'elles prolongent l'estimation
rendue. Les tests confrontent valeurs, écarts-types et `vcov()` à la QR de LINPACK écrite en base R dans le test,
avec une tolérance de 1e-7, dix fois l'écart le plus grand mesuré sous les trois R du banc (9,3e-9) : les deux QR
s'écartent entre elles jusqu'à 7,7e-9 sur ces valeurs, et la QR pivotée de LAPACK de 8e-8 sur des valeurs prolongées
des deux côtés à la fois. Mesures : `dev/audit/point8_predict_qr.R` et `point8_marche_prototype.R`, sorties dans
`dev/audit/resultats/`.

### L'extrapolation 2D lointaine

En 2D, `predict()` garde l'ajustement observé et extrapole conditionnellement à lui, sur la grille demandée : les
valeurs nouvelles sont celles que la pénalité rend les plus lisses une fois les cellules observées fixées, et leur
variance ajoute à l'incertitude de l'ajustement, propagée, celle que la pénalité laisse aux cellules nouvelles. Cette
loi dépend de l'horizon de projection ; elle n'a pas changé. La mesure faite pour le 1D, reprise contre une référence
dense écrite pour le 2D, a montré que son calcul se dégradait avec la distance à la table, en 2.0.0 comme sur `dev`.
À la question « Faut-il corriger l'extrapolation 2D lointaine avant la soumission de la 2.1 ? », tu as répondu le
28 novembre « Oui, l'instruire », puis précisé : « Attention on ne passe pas sur l'extrapolation à l'infini de ebmcd,
elle n'est pas encore publiée. On reste sur une extrapolation dépend de l'horizon de projection comme maintenant
mais on l'optimiser ».

**La cause.** Les valeurs nouvelles résolvent un système dont la matrice est la pénalité restreinte aux cellules
nouvelles, $P_{22}$. Loin de la table, ce système est très mal conditionné : son conditionnement atteint 5e12 à
$q = 3$ avec 30 durées ajoutées à `portfolio_LTC`. La 2.0.0 et `dev` factorisaient $P_{22}$ par Cholesky, qui perd
conditionnement × ε, soit 1,2e-3 attendu sur ce cas, 2,1e-3 mesuré. Le diagnostic, étape par étape, écarte le second
membre et le stockage bande : une factorisation de Cholesky dense se trompe autant. Raffiner la solution corrige les
valeurs, pas les écarts-types.

**La méthode.** La pénalité s'écrit $P = X'X$, où $X$ empile les différences d'ordre $q$ le long des âges et le long
des durées, multipliées par $\lambda^{1/2}$ ; restreinte aux cellules nouvelles, $P_{22} = X_2'X_2$, où $X_2$ garde
les colonnes de ces cellules. Une décomposition QR de $X_2$ donne un facteur triangulaire $R$ avec $R'R = P_{22}$,
qui ne perd que la racine du conditionnement, multipliée par ε. Ce facteur a la bande de celui de Cholesky : il se
range dans le même stockage compact, et les résolutions bande, l'inverse sélective et `vcov()` le reçoivent sans
changement. Il se construit ligne par ligne, par des rotations de Givens : les lignes de $X_2$, triées par leur
première cellule nouvelle, s'ajoutent tour à tour dans une fenêtre de la largeur de la bande. La mémoire reste en
O(cellules nouvelles × bande), sans matrice dense. Les cellules nouvelles sont numérotées le long de la dimension la
plus courte de la grille, ce qui rétrécit la bande (de 160 à 80 sur une grille de 80 × 40) et paie la QR.

Écart à la QR dense de LINPACK, valeurs et écarts-types des cellules nouvelles, R 4.6.2 de production :

| `portfolio_LTC` (30 × 15) | valeurs, avant | valeurs, après | écarts-types, avant | écarts-types, après | écart des deux QR entre elles (valeurs) |
|---|--:|--:|--:|--:|--:|
| $q = 2$, λ sélectionné, 40 âges de plus | 5,0e-9 | 4,2e-13 | 4,1e-11 | 1,3e-13 | 7,6e-12 |
| $q = 2$, λ sélectionné, 30 durées de plus | 1,2e-5 | 2,2e-8 | 1,0e-8 | 5,6e-12 | 8,0e-9 |
| $q = 2$, λ sélectionné, 25 âges et 15 durées de plus | 5,2e-8 | 6,5e-10 | 9,5e-10 | 4,7e-13 | 1,4e-10 |
| $q = 3$, λ sélectionné, 40 âges de plus | 9,8e-6 | 6,6e-9 | 2,7e-8 | 7,2e-12 | 5,3e-10 |
| $q = 3$, λ sélectionné, 30 durées de plus | 2,1e-3 | 1,1e-8 | 1,1e-5 | 7,2e-9 | 1,6e-8 |
| $q = 3$, λ sélectionné, 25 âges et 15 durées de plus | 6,7e-4 | 1,1e-8 | 8,9e-7 | 8,8e-10 | 2,6e-9 |

Les valeurs sont au bruit de la référence. Sous la LAPACK de référence, l'écart monte à 9,9e-8 : c'est celui des deux
QR de R entre elles sous ce BLAS (1,1e-7), et `predict()` est à 1,5e-8 de la QR de LAPACK. Le reste de l'écart des
écarts-types, 7,2e-9 au plus, vient de l'inverse sélective de Takahashi (mesuré : à facteur égal, une résolution
triangulaire directe donne 7e-11) ; la remplacer coûterait une résolution par cellule nouvelle, et `predict()`
ralentirait. Pour ce même cas à 30 durées, `vcov()` d'un objet prédit, qui reposait sur la même factorisation,
passe de 2,3e-5 à 3e-12 sur la matrice entière et de 1,8e-5 à 4e-11 sur le bloc croisé. Le cas $q = 3$ à 40 âges perd
un peu avec la nouvelle numérotation (4,2e-10 avec l'ancienne, 6,6e-9 avec la nouvelle), sans sortir du bruit des
valeurs lointaines.

Les tests confrontent valeurs, écarts-types et `vcov()` à cette QR, écrite en base R dans le test, sur trois
extensions (plus ou moins de cellules nouvelles qu'observées, les deux dimensions à la fois), avec une tolérance de
1e-6 : dix fois l'écart le plus grand sous les trois R du banc. Avant le correctif, ils s'écartent de 1,2e-5 à
2,1e-3. Une extension que la factorisation de Cholesky refusait comme numériquement singulière (400 âges au-delà
d'une table de 10 × 6, paramètres de lissage à 16 ordres de grandeur l'un de l'autre) passe maintenant, avec des
valeurs finies ; sa précision n'est pas mesurée.

`predict()` sur copies installées, R 4.6.2 de production, machine chargée, trois tours dans le même job, médiane de
cinq appels par tour :

| `predict()` | `dev` avant | après |
|---|--:|--:|
| `portfolio_LTC`, λ = (1 000, 1), étendue à 80 × 40 (2 750 cellules nouvelles) | 1,0 à 1,3 s | 0,53 à 0,58 s |
| table de 100 × 40 étendue à 110 × 45 (950 cellules nouvelles) | 2,4 à 3,0 s | 1,8 à 2,1 s |
| `portfolio_LTC`, $q = 3$, 25 âges et 15 durées de plus | 0,44 à 0,56 s | 0,27 à 0,41 s |
| `portfolio_LTC`, étendue en durées seules à 30 × 200 (bande inchangée) | 0,82 à 1,46 s | 0,94 à 1,92 s |

Quand la numérotation ne rétrécit pas la bande, c'est-à-dire quand la table ne s'étend que le long de sa dimension la plus longue une fois étendue, la QR coûte plus que la factorisation de Cholesky qu'elle remplace : sur 30 × 200, l'écart reste dans le bruit de la machine (quatre tours, médiane de 1,4 s sur `dev` et de 1,2 s après), mais le meilleur tour est 15 % plus lent (0,94 s contre 0,82 s). Ces temps ne se comparent pas à ceux de la section suivante, pris dans un autre job : seuls ceux d'un même job se comparent. Une grille demandée incluse dans la table, sans cellule nouvelle, rend l'ajustement sans rien factoriser.

Mesures : `dev/audit/point8_2d_diagnostic.R`, `point8_2d_conditionnel.R`, `point8_2d_marges.R` et
`bench_predict_2d.R`, sorties dans `dev/audit/resultats/`.

### predict() en 2D, quand l'extrapolation dépasse largement la table

La variance d'extrapolation 2D bouclait sur les cellules nouvelles, là où la 2.0.0 bouclait sur les cellules
observées : sur une grille sept fois plus grande que la table, `predict()` était deux fois plus lent qu'en 2.0.0.
Elle boucle maintenant sur le plus petit des deux ensembles, toujours en stockage bande, avec des vecteurs de la
taille de la grille seulement. Mesure : trois répétitions dans le même job, R 4.6.2 de production, machine chargée,
médiane de six appels.

| `predict()` sur `portfolio_LTC` (30 × 15) | 2.0.0 | `dev` avant | `dev` après |
|---|--:|--:|--:|
| étendue à 80 × 40 (2 750 cellules nouvelles, 450 observées) | 2,6 s | 5,2 s | 2,1 s |

Le second régime, une table de 100 × 40 étendue à 110 × 45, garde le même code : de 16 à 19 s en 2.0.0, de 1,9 à
4,7 s sur `dev`, avant comme après. Les écarts-types prédits ne bougent qu'à l'arrondi (7e-14 au plus), et
`output_to_df()` rend les mêmes tableaux.

### Le refus d'un système singulier ne dépend plus de l'ordre des données

WH refuse un lissage quand le calcul devient trop imprécis pour la double précision (seuil $10^3\,p\,\varepsilon$,
validé par toi le 28 novembre et inchangé). Le test lisait les pivots de la factorisation de Cholesky, et dépendait
donc de l'ordre des données : 1D, 300 points, $q = 3$, $\lambda = 10^3$, 200 poids nuls étaient refusés à la fin de
la série et acceptés au début, alors que l'erreur réelle, mesurée contre une résolution dense par QR, est la même
dans les deux sens. Tu as retenu la règle (a) le 28 novembre (« Règle (a) »).

::: {.definition titre="La règle (a)"}
Pour chaque position $k$ de poids positif, $1 / (A_{kk}\,\Sigma_{kk})$ est le pivot qu'elle aurait si elle était
éliminée la dernière ($A$ le système pénalisé, $\Sigma = A^{-1}$ tiré de l'inverse sélective) : il ne dépend pas de
l'ordre. Le système est refusé si le plus petit de ces pivots passe sous le seuil. Les positions à poids nul en sont
exclues : leur variance grandit avec la distance aux observations, sans perte de précision sur les positions
observées.
:::

Le calcul est presque toujours gratuit : $w_k / A_{kk}$, lu sur la diagonale, minore ce pivot, et l'inverse
sélective n'est calculée que lorsque cette borne passe sous le seuil (5 des 1 590 systèmes des 34 ajustements de
référence). À côté, un contrôle refuse les données dont les positions pondérées ne suffisent pas à déterminer la
tendance polynomiale que la pénalité laisse libre (moins de $q$ positions en 1D ; en 2D, par exemple, des poids sur
une seule ligne de la table) : ce cas échappe à la règle, puisque les positions pondérées restent bien déterminées.

| Cas | Avant (pivots) | Maintenant (règle (a)) | Erreur réelle |
|---|---|---|--:|
| 300 points, $q = 3$, $\lambda = 10^3$, 200 poids nuls en fin | refusé | **accepté** | 3,2e-7 |
| Les mêmes, poids nuls en tête | accepté | accepté | 8,2e-7 |
| 200 poids de 1e-15 à la place des poids nuls, en fin | refusé | refusé | 5,4e-5 |
| Les mêmes, en tête | accepté | **refusé** | 1,3e-4 |
| 300 points à poids unité, $\lambda$ fixé à $10^{12}$ | accepté | **refusé** | 1,6e-4 |
| Séries de 30 et 300 points, poids × 1e-13 | acceptés | **refusés** | 4e-5 à 7e-4 |
| 3 000 points, $q = 3$, poids × 1e-11 | accepté | **refusé** | 2,4e-6 |
| Tables 2D de 20 × 10 à 100 × 40, poids × 1e-13 | refusées | refusées | 2e-4 à 1e-3 |
| Table 2D, poids sur une seule ligne | refusée, message d'un système numériquement singulier | refusée, message d'une tendance non déterminée | — |
| 34 ajustements de référence (1 590 systèmes) | acceptés | acceptés, résultats identiques | — |

La règle (a) refuse donc plus tôt : un très grand $\lambda$ fixé (à poids unité, dès $\lambda \approx 2 \cdot
10^{11}$ au lieu de $10^{13}$), et des poids minuscules un peu plus tôt, jusqu'à un cas dont l'erreur n'était que de
2,4e-6. Sur l'ensemble des cas mesurés, l'erreur reste sous $0{,}63\,p\,\varepsilon$ divisé par le pivot lu, soit
au plus 6e-4 au seuil. Les 34 ajustements de référence ne bougent pas : leur plus petit pivot vaut 3,99e7, loin du
seuil de 1 000. Mesures : `dev/pivot-tol/calib_pivot.R` (sortie `calib_pivot-regle-a-2026-11-28.txt`, verdicts
du paquet) et `dev/pivot-tol/regle_symetrique.R`, sorties dans `dev/pivot-tol/resultats/`.

### Des arrêts bruts remplacés par des messages explicites

| Cas | Avant | Maintenant |
|---|---|---|
| Sélection 2D sur une table presque vide (79 % de poids nuls et plus) | erreur brute d'`uniroot` (aussi en 2.0.0) | la sélection démarre ; aucune cellule observée : message explicite |
| Système singulier aux valeurs de départ de la sélection 2D | erreur brute d'`optim` | message de WH ; poids sur une seule ligne : tendance non déterminée (section précédente) |
| Extrapolation 2D trop lointaine pour la double précision | erreur brute de LAPACK | message explicite ; en 1D, l'extrapolation ne résout plus aucun système et n'est plus refusée |
| Poids de l'ajustement itératif qui débordent (départ ou expositions hors d'échelle) | « valeur manquante là où TRUE / FALSE est requis », y compris pendant une sélection | message explicite |
| Second membre de mauvaise longueur dans la résolution bande (interne) | écriture sans contrôle | refus |

### Le PIRLS qui ne trouve plus de pas qui améliore

Quand aucune division du pas ne fait baisser la déviance pénalisée, l'ajustement itératif revenait à son
estimation précédente, le disait sous `verbose` seulement, et se déclarait convergé. Il s'arrête désormais là, se
déclare non convergé et avertit quel que soit `verbose`, conformément à ta décision du 26 octobre sur les
avertissements de convergence, **sauf** quand le pas refusé est lui-même à l'arrondi. Sur les 1 229 pas des
34 ajustements de référence, 8 reviennent à l'estimation précédente, avec une hausse refusée de 1e-16 à 1e-14 en
relatif : des pas à l'arrondi autour de l'optimum, sur lesquels un avertissement aurait sonné à tort. L'ajustement
reste donc convergé si la hausse refusée est sous la tolérance de convergence. Tu as confirmé ce réglage le
28 novembre (« ok »).

### Le départ de la sélection 2D sur une table à cellules vides

La sélection 2D part du $\lambda$ pour lequel la part moyenne de chaque observation dans sa propre valeur lissée
vaut `lambda_start_ratio` (0,2). Les cellules vides comptent pour 0 dans cette moyenne, qui ne dépasse donc jamais
la part de cellules observées : sous 20 % de cellules observées, ce $\lambda$ n'existe pas, et la 2.0.0 s'arrêtait
sur l'erreur d'`uniroot`. Comme dans ebmcd, la sélection part alors du plus petit $\lambda$ de l'intervalle de
recherche ($10^{-6}$) ; ailleurs, le départ est celui de la 2.0.0. Tu as retenu cette règle le 28 novembre
(« Repli d'ebmcd, ratio 0,2 »), à la place d'un plafond de la part visée qui déplaçait le départ entre 20 et 40 %
de cellules observées.

Le départ ne change que le chemin de l'optimiseur : sur `portfolio_LTC` vidé de 0 à 95 % de ses cellules, en
régression et en Poisson, le plafond et le repli atteignent le même optimum (REML à 4,4e-5 près, degrés de liberté
à 0,011 près). Sous 20 % de cellules observées, le repli coûte 3 à 5 évaluations refusées comme singulières ; à
95 % de cellules vides en Poisson, il converge en 93 évaluations, là où le plafond s'arrêtait non convergé après
321. Mesure : `dev/start-lambda/depart_ebmcd.R`.

### Le reste

- Code que rien ne pouvait atteindre, hérité de la 2.0.0, retiré : `get_omega_pos`, une branche 1D dans le départ de
  la sélection 2D, un avertissement placé après une boucle qui ne sort que sur un succès, et les colonnes `d` et `ec`
  qu'`output_to_df()` calculait sans les rendre.
- Les tableaux à une dimension, tels que les rendent `tapply()` ou `table()`, sont acceptés comme des vecteurs : la
  2.0.0 les refusait, `dev` les acceptait sans que la NEWS le dise. C'est maintenant annoncé et testé.
- Une faute de frappe dans l'avertissement des ordres $q > 3$ (« recommanded »).
- Tests ajoutés : chaque correction ci-dessus, avec son test rouge sur l'état d'avant ; `predict()` 2D sur des
  données sans noms ; l'affichage de `verbose = 1` et `2` ; un tableau de 30 cas qui atteint chaque message de refus
  de `WH()`, de `predict()` et d'`output_to_df()`. Le contrôle des exports roxygen ne casse plus sur une copie
  installée.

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
| Gate du dépôt (R 4.6.2 de production, OpenBLAS), extrapolations 1D et 2D exactes, règle (a) et départ 2D compris | 561 attentes, vert |
| Suite sur copie installée, R-devel `r90926`, LAPACK de référence, extrapolations 1D et 2D exactes, règle (a) et départ 2D compris | 561 attentes, 0 problème |
| Suite sur copie installée, R 4.6.2, LAPACK de référence, extrapolations 1D et 2D exactes, règle (a) et départ 2D compris | 561 attentes, 0 problème |
| Suite sur copie installée, R 4.6.2 de production, avant la règle (a) | 502 attentes, 0 problème |
| valgrind (R-hub, exécution `46154578957`, sur une version antérieure de `dev`) | pas de verdict : toujours en cours à la clôture de l'audit |

La suite comptait 339 attentes à l'ouverture de l'audit. Le script `dev/test_installed.R` rejoue la suite sur une
copie installée sous n'importe quel R ; il affiche la taille de `Rlapack.dll`, qui distingue la LAPACK de référence
(3 Mo) de celle d'OpenBLAS (51 Mo) que charge le R de production. Sorties dans `dev/audit/resultats/`.

Ces contrôles ne remplacent pas le banc du CRAN : MKL, OpenBLAS du CRAN, sanitizers et les plates-formes R-hub n'ont
pas été rejoués sur le code corrigé.

## Constats laissés en l'état

| Constat | Mesure | Sort |
|---|---|---|
| Sélection 2D sur une table dont les derniers âges ont un poids nul | 5, 10 et 14 âges : `dev` ajuste, la 2.0.0 échouait au départ de l'optimiseur | rien à corriger |
| L'objet rendu par `predict()` porte des composantes internes de plus (`ind_keep` ; `n_tot_pred` et `perm_22` en 2D, `n_pred` en 1D, qui remplace `R_pred`) | lu dans le code | rien : composantes non documentées |

## Le sort des gestes proposés par la note des tests

| Geste | Sort |
|---|---|
| 0. Faire passer `test-bugs.R:123` sous R-devel | fait, dans le code |
| 1. Retirer le code mort | fait, colonnes `d` et `ec` d'`output_to_df()` comprises |
| 2. Le retour du PIRLS à l'estimation de départ est-il un avertissement de convergence ? | oui, sauf à l'arrondi |
| 3. Tester l'affichage de `verbose` | fait |
| 4. Tester les messages de refus | fait |
| 5. Garde du contrôle des exports roxygen | fait dans WH ; la même copie du test vit dans six autres dépôts : correction lancée dans ebmcd, Linkplots et seriatim (aboutissement non vérifié ici), pas encore dans les trois autres |
| 6. Tourner sous une LAPACK de référence | fait par `dev/test_installed.R`, à lancer à la main avant un atterrissage qui touche l'algèbre : le gate du dépôt ne l'appelle pas |
