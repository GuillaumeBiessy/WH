---
title: "Audit de WH 2.1 contre la 2.0.0 du CRAN"
subtitle: "Tous les défauts relevés par l'audit sont corrigés, sauf deux dont la correction t'attend : le refus d'un système singulier selon la place des poids nuls, et la précision de l'écart-type d'une extrapolation 1D très lointaine. La suite passe sous R-devel et sous la LAPACK de référence."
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

Rien de bloquant ne reste dans le code. Cinq choses séparent encore `dev` de la soumission :

1. tes deux décisions de la section « Ce qui reste à décider » : chaque correction est mesurée, et prête sur sa
   branche pour la seconde ;
2. deux choix de réglage faits pendant les corrections, à confirmer d'une ligne (même section) ;
3. préparer l'archive : le numéro de version dans `DESCRIPTION` (aujourd'hui `2.0.0.9000`), le titre de la
   NEWS (« development version ») et `cran-comments.md`, qui porte encore le texte de la 2.0.0 ;
4. rejouer les contrôles du CRAN sur cette archive finale, par `/cran-tests` que tu tapes toi-même ;
5. ta validation de la promotion de `dev` vers `master`.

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

### predict() en 2D, quand l'extrapolation dépasse largement la table

La variance d'extrapolation 2D bouclait sur les cellules nouvelles, là où la 2.0.0 bouclait sur les cellules
observées : sur une grille sept fois plus grande que la table, `predict()` était deux fois plus lent qu'en 2.0.0.
Elle boucle maintenant sur le plus petit des deux ensembles, toujours en stockage bande, avec des vecteurs de la
taille de la grille seulement. Mesure : trois répétitions dans le même job, R 4.6.2 de production, machine chargée,
médiane de six appels.

| `predict()` sur `portfolio_LTC` (30 × 15) | 2.0.0 | `dev` avant | `dev` après |
|---|--:|--:|--:|
| étendue à 80 × 40 (2 750 cellules nouvelles, 450 observées) | 2,6 s | 5,2 s | 2,1 s |

Le second régime, une table de 100 × 40 étendue à 110 × 45, garde le même code : de 16 à 19 s en 2.0.0, de 1,9 à
4,7 s sur `dev`, avant comme après. Les écarts-types prédits ne bougent qu'à l'arrondi (7e-14 au plus), et
`output_to_df()` rend les mêmes tableaux.

### Des arrêts bruts remplacés par des messages explicites

| Cas | Avant | Maintenant |
|---|---|---|
| Sélection 2D sur une table presque vide (79 % de poids nuls et plus) | erreur brute d'`uniroot` (aussi en 2.0.0) | la sélection démarre ; aucune cellule observée : message explicite |
| Système singulier aux valeurs de départ de la sélection 2D (poids sur une seule ligne) | erreur brute d'`optim` | message de WH |
| Extrapolation 2D trop lointaine pour la double précision | erreur brute de LAPACK | même message qu'en 1D |
| Poids de l'ajustement itératif qui débordent (départ ou expositions hors d'échelle) | « valeur manquante là où TRUE / FALSE est requis », y compris pendant une sélection | message explicite |
| Second membre de mauvaise longueur dans la résolution bande (interne) | écriture sans contrôle | refus |

### Le PIRLS qui ne trouve plus de pas qui améliore

Quand aucune division du pas ne fait baisser la déviance pénalisée, l'ajustement itératif revenait à son
estimation précédente, le disait sous `verbose` seulement, et se déclarait convergé. Il s'arrête désormais là, se
déclare non convergé et avertit quel que soit `verbose`, conformément à ta décision du 26 octobre sur les
avertissements de convergence, **sauf** quand le pas refusé est lui-même à l'arrondi (voir « Ce qui reste à
décider »).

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
| Gate du dépôt (R 4.6.2 de production, OpenBLAS) | 502 attentes, vert |
| Suite sur copie installée, R-devel `r90926`, LAPACK de référence | 502 attentes, 0 problème |
| Suite sur copie installée, R 4.6.2, LAPACK de référence | 502 attentes, 0 problème |
| Suite sur copie installée, R 4.6.2 de production | 502 attentes, 0 problème |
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
| L'objet rendu par `predict()` porte deux composantes internes de plus (`ind_keep`, `n_tot_pred`) | lu dans le code | rien : composantes non documentées |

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

## Ce qui reste à décider

### Le refus d'un système singulier selon la place des poids nuls

WH refuse un lissage quand le calcul devient trop imprécis, en lisant les pivots de la factorisation de Cholesky
(seuil $10^3\,p\,\varepsilon$, validé par toi le 28 novembre). Ce test dépend de l'ordre des données : 1D, 300
points, $q = 3$, $\lambda = 10^3$, 200 poids nuls sont refusés à la fin de la série et acceptés au début, alors que
l'erreur réelle, mesurée contre une résolution dense par QR, est la même dans les deux sens (3e-7 et 8e-7 sur les
lignes observées).

Deux règles ne dépendent plus de l'ordre. Elles lisent, pour chaque ligne $k$, le pivot qu'elle aurait si elle était
éliminée la dernière, $1 / (A_{kk}\,\Sigma_{kk})$, tiré de l'inverse sélective ; le seuil est inchangé.

- **(a)** sur les seules lignes à poids positif, avec un contrôle que les cellules pondérées suffisent à déterminer
  la tendance polynomiale. Une borne gratuite, $\min_k w_k / A_{kk}$, évite le calcul dans presque tous les cas :
  elle ne passe sous le seuil que sur 5 des 1 590 systèmes des 34 ajustements de référence.
- **(b)** sur toutes les lignes. Elle paie une inverse sélective à chaque résolution dès qu'un poids est nul : en
  1D, 0,2 à 0,6 fois le coût de la factorisation ; en 2D, 8 fois (15 × 30) à 34 fois (60 × 100). Une sélection 2D
  sur une table à cellules vides en serait plusieurs fois plus lente.

| Cas (série 1D de 300 points, $q = 3$, $\lambda = 10^3$, sauf mention) | Aujourd'hui | (a) | (b) |
|---|---|---|---|
| 150 poids nuls, en tête ou en fin | accepté | accepté | **refusé** |
| 200 ou 400 poids nuls en fin | refusé | **accepté** | refusé |
| 200 ou 400 poids nuls en tête | accepté | accepté | **refusé** |
| 200 poids de 1e-15 à la place des poids nuls, en tête (erreur 1,3e-4) | accepté | **refusé** | **refusé** |
| Les mêmes en fin | refusé | refusé | refusé |
| Série courte du calibrage (30 points pondérés, 20 à poids nul), poids × 1e-13, poids nuls en tête (erreur 5,7e-4) | accepté | **refusé** | **refusé** |
| Même série, poids nuls en fin ; ou poids × 1e-15, dans les deux sens | refusé | refusé | refusé |
| Poids unité, $\lambda$ fixé à $10^{12}$ (erreur 2 à 3e-4) | accepté | **refusé** | **refusé** |
| 34 ajustements de référence | acceptés | acceptés | acceptés |

La règle (a) refuse donc plus tôt un très grand $\lambda$ fixé : à poids unité, dès $\lambda \approx 2 \cdot 10^{11}$
au lieu de $10^{13}$. Elle traite aussi un poids nul et un poids minuscule différemment : 200 poids nuls passent
(erreur 8e-7 sur les lignes observées), 200 poids de 1e-15 sont refusés (erreur 1,3e-4). Mesures : `dev/pivot-tol/regle_symetrique.R` et `dev/pivot-tol/cout_inverse.R`, sorties dans
`dev/pivot-tol/resultats/`.

::: question
Le refus d'un système singulier : la règle (a), recommandée, la règle (b), ou la règle actuelle, qui dépend de la
place des poids nuls ?
:::

### L'écart-type d'une extrapolation 1D très lointaine

Depuis le calcul accéléré de la diagonale de variance (inverse sélective de Takahashi), l'écart-type des positions
extrapolées loin des données perd en précision le long de la suite de poids nuls, et sur une extrapolation vers la
droite celui des positions observées aussi. Sur `portfolio_mort`, $q = 3$, avec le paramètre de lissage
sélectionné, l'écart relatif à `vcov()` va de 1,7e-6 (1 050 positions ajoutées à gauche) à 2,3e-5 (2 050 à gauche,
ou 1 000 à droite) ; la 2.0.0 restait sous 1e-10 sur les mêmes cas.

Le calcul exact des lignes rendues, $\Sigma_{ii} = \lVert R^{-\top} e_i \rVert^2$ par substitution avant, ramène
l'écart sous 3,4e-10 sur tous ces cas. Il garde le stockage bande, avec une mémoire en $O(q)$ par ligne, et ne
s'applique que lorsqu'il y a extrapolation. Son temps est quadratique en la longueur extrapolée : doubler celle-ci le
multiplie par quatre. Temps de tout `predict()` (machine chargée, bruit de l'ordre d'un facteur 2 à 3) :

| Extrapolation | `predict()` aujourd'hui | `predict()` avec le calcul exact | Écart du calcul actuel au calcul exact |
|---|--:|--:|--:|
| $q = 3$, 550 positions | 0,5 ms | 3 ms | 9e-8 |
| $q = 3$, 1 050 positions | 0,7 ms | 7 ms | 1,3e-6 |
| $q = 2$, 2 050 positions | 4 ms | 20 ms | 1e-9 |
| $q = 2$, 8 050 positions | 8 ms | 0,3 à 0,9 s | 8e-8 |

À $\lambda = 10^3$ fixé, une extrapolation au-delà de 1 000 positions environ est refusée comme trop lointaine pour la
double précision ; la 2.0.0 s'y arrêtait sur une erreur brute de LAPACK. Mesures : `dev/audit/point8_lignes.R`.
La correction est prête et testée (test rouge avant, vert après, 504 attentes vertes sous le R de production) sur
la branche `claude/wh21-point8`, qui n'atterrit qu'avec ton accord.

::: question
L'écart-type d'une extrapolation lointaine : calcul exact des lignes rendues (recommandé : précision de la 2.0.0,
`predict()` sous la seconde), ou calcul actuel, avec l'écart documenté ?
:::

### Deux réglages à confirmer d'une ligne

- **Le PIRLS revenu à son estimation précédente reste convergé quand le pas refusé est à l'arrondi.** Sur les
  1 229 pas des 34 ajustements de référence, 8 reviennent à l'estimation précédente, avec une hausse refusée de
  1e-16 à 1e-14 en relatif : des pas à l'arrondi autour de l'optimum. Un avertissement sur chaque retour aurait sonné
  à tort sur ces ajustements. La règle retenue : convergé si la hausse refusée est sous la tolérance de convergence,
  non convergé avec avertissement sinon.
- **Le départ de la sélection 2D plafonne le ratio visé à la moitié de la part de cellules observées.** Moyenner sur
  les seules cellules observées déplaçait le départ de toutes les sélections 2D à cellules vides, et donc leurs
  paramètres sélectionnés (écarts de 0,006 à 0,026 degré de liberté sur les ajustements de référence). Le plafond
  laisse le départ de la 2.0.0 inchangé dès que 40 % des cellules sont observées.
