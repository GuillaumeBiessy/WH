---
title: "WH 2.1 : ce que WHfull et ebmcd apportent depuis octobre, et le choix de l'optimiseur de λ"
subtitle: "Deux correctifs de WHfull ont leur pendant dans WH ; en 2D, Newton en stockage bande atteint le minimum du critère que Nelder-Mead manque de peu, sans ajustement mesurablement meilleur ni gain de temps systématique."
surtitre: "WH — note technique"
date: "28 novembre 2026"
pied: "WH 2.0.0.9000 — branche dev — prototypes sur claude/wh21-optim-lambda (6924f34) — novembre 2026"
---

## La question

Depuis l'inventaire du 26 octobre, WHfull et ebmcd ont reçu de nouvelles corrections et optimisations numériques.
Lesquelles valent pour WH, sont-elles déjà dans la version de développement, et que rapportent-elles ? Et faut-il
abandonner `optim` (Brent en 1D, Nelder-Mead en 2D) pour Fellner-Schall ou Newton dans la sélection des paramètres
de lissage, comme WHfull le fait ?

Le cadre est celui de la demande du 28 novembre, verbatim : « On peut améliorer WH mais il doit rester simple et
focalisé sur le lissage WH (pas d'autres lissages). On pourrait par contre rouvrir l'arbitrage de l'utilisation
d'optim (on pourrait passer sur FS ou Newton si justifié) ». S'y ajoute l'exigence du 26 octobre : stockage bande et
mémoire O(p·q), aucune matrice dense de la taille du problème.

Rien dans cette note n'est intégré à `dev` : les prototypes et leurs mesures vivent sur la branche
`claude/wh21-optim-lambda` (`dev/proto-lambda/`, sorties datées dans `resultats/`). Mesures sous R 4.6.2, BLAS de
référence, WH 2.0.0.9000 installé dans une bibliothèque privée.

## Inventaire des apports de WHfull et d'ebmcd

Périmètre lu : les commits de `R/`, `src/` et `DESCRIPTION` sur la base `dev` de chaque dépôt, depuis sa pointe au
26 octobre (WHfull `3fb07ce` → `0cf07ae`, 5 commits ; ebmcd `d618fd3` → `9b6fcc9`, 172 commits, dont 155 portent,
d'après leur sujet, sur Lee-Carter, la prévision, les graphiques, les modèles de température, la construction des
composantes ou la base B-spline brute, sans équivalent dans WH ; les 17 autres sont dans le tableau).

| Origine | Apport | Dans WH `dev` ? | Pertinent pour WH | Ce qu'il rapporte, mesuré | Coût d'intégration |
|---|---|---|---|---|---|
| WHfull `0843088` | refus d'un système pénalisé numériquement singulier (`BUG-CHOL-RANG`) | non | oui | voir § Deux correctifs : erreur silencieuse de 1e-2 évitée, messages LAPACK remplacés par un message lisible | une garde sur les pivots du Cholesky bande, un test : 30 min |
| WHfull `569afeb`, `2199fa2` | plancher d'arrondi de la déviance dans le test d'arrêt du PIRLS (`BUG-PLANCHER-DEV-NULLE`) | non | oui, sous une autre forme | voir § Deux correctifs : 200 itérations et un faux « non convergé » évités sur une déviance nulle | une ligne, un test : 15 min |
| WHfull `8199c6b` | `person()` non qualifié dans `Authors@R`, refusé sinon par R 4.6 | oui | — | — | — |
| WHfull `a075ce4`, `0cf07ae` | contrôle de la documentation roxygen au gate | oui (`dev/verifier_roxygen.R`) | — | — | — |
| ebmcd `e9c4a5d8`, `83250923`, `0bb764af`, `64a55d57` | noyaux X'WX plus rapides, accumulation de Li & Wood | — | non : WH n'a pas de matrice de modèle (X = I) | — | — |
| ebmcd `720a7569`, `b60b5b52`, `eedfb488` | prédiction sans bandes de confiance quand on ne les demande pas | non | possible | `predict` 2D, 100×40 étendu à 110×45 : 0,59 s, dont 0,57 s pour la variance et 3 ms pour la moyenne ; 60×30 → 70×35 : 0,11 s, presque tout en variance | un argument de `predict.WH_2d` : change l'interface publique, à décider |
| ebmcd `39af35ee`, `5e8e8eb7` | objet de sortie allégé (poids de travail non stockés) | — | non : l'objet de WH garde le facteur bande, 6,4 Mo sur 100×40 (4 000 × 201 réels) | — | — |
| ebmcd `f579bc81`, `a0927260`, `64b4bbba` | normalisation des λ de chaque groupe de pénalités | — | non : WH a une pénalité par dimension, et la normalisation changerait l'échelle des λ affichés | — | — |
| ebmcd `484be6ca` | intervalle de départ de λ et son repli | oui (`extendInt` de `find_starting_lambda`, 2.1) | — | — | — |
| ebmcd `5938f373`, `6272284e`, `b286fa91` | pas de Newton modifié quand l'information n'est pas définie positive (mode joint de Lee-Carter) | — | non : le système interne de WH, W + λP, est toujours défini positif | — | — |
| ebmcd `3fc57f53`, `e4695b66`, `5ee85b8c`, `9e4de4b9`, `1582f2f2` | Newton externe sur λ : règle de bord à la mgcv, seuil d'arrêt absolu, arrêt sur le décrément de Newton | — | seulement si WH adopte Newton | voir § Sélection de λ : c'est ce qui manque au prototype sur la grille 100×40 | à reprendre avec Newton |

## Deux correctifs de WHfull qui ont leur pendant dans WH

Les scénarios sont ceux des tests de WHfull, rejoués sur WH par `dev/proto-lambda/bugs_whfull.R`.

### Système pénalisé numériquement singulier

WHfull factorise avec pivot et lit le rang ; WH factorise sans pivot (`dpbtrf`, stockage bande), qui n'échoue
qu'au premier pivot négatif ou nul. Entre les deux, la solution se dégrade sans avertissement. Cas : log-taux
exactement linéaire sur 30 âges, λ = 1, poids multipliés par un facteur ; la cible est la droite elle-même.

| Poids × | Écart maximal de `y_hat` à la droite | Ce que voit l'utilisateur |
|---|--:|---|
| 1 | 9e-16 | rien |
| 1e-10 | 2,5e-7 | rien |
| 1e-15 | 1,1e-2 | rien : résultat faux en silence |
| 1e-20 | — | « LAPACK dpbtrf failed with info = 29 » |

Même scénario avec λ sélectionné et données bruitées, poids × 1e-20 : WH rend un ajustement à 3,99 de celui des
poids d'origine, avec pour seul signe « Inf replaced by maximum positive value ». En vraisemblance, décès et
expositions × 1e-20 : « LAPACK dpbtrf failed with info = 44 ».

::: piste
Correctif proposé : après la factorisation, comparer chaque pivot au carré à la diagonale du système, et refuser
sous un seuil de l'ordre de p·ε avec le message de WHfull (« the penalized system is numerically singular… ») ;
dans la sélection de λ, ce refus reste une évaluation à +∞, comme l'échec de `dpbtrf` aujourd'hui. Le seuil est à
caler pour ne refuser aucun des 34 ajustements de référence. Non prototypé.
:::

### Déviance nulle dans le test d'arrêt du PIRLS

Le symptôme de WHfull (un retour arrière du pas compté comme un échec sur un ajustement exact) ne se produit pas
dans WH : un retour arrière y vaut convergence. Ajustement exact à déviance d'ordre arrondi, λ = 1e3 : 4 itérations,
convergé. Mais le test d'arrêt de WH est purement relatif, `old_dev_pen - dev_pen < tol_dev * old_dev_pen` : une
déviance pénalisée **exactement nulle** ne le satisfait jamais. Cas : taux constant et décès égaux aux expositions,
λ = 1e3 : 200 itérations, « PIRLS stopped after 200 iterations without meeting its convergence criterion », champ
`converged = FALSE`, alors que l'ajustement est exact. Le cas est rare (log-taux exactement polynomial de degré
inférieur à q et décès qui tombent juste sur leur espérance), mesuré sous une seule BLAS.

::: piste
Correctif proposé : ajouter au seuil le plancher d'arrondi d'une déviance de Poisson, ε · Σd, comme WHfull.
:::

## Sélection de λ : optim, Fellner-Schall ou Newton

### Les cinq méthodes comparées

Toutes minimisent le même critère que WH (`compute_REML`, la vraisemblance marginale approchée en vraisemblance de
Poisson) et s'appuient sur les mêmes ajustements à λ fixé ; seul l'algorithme qui choisit λ change. Le bras `optim`
reproduit à l'identique les λ de `WH()` sur chacun des dix cas.

- **`optim`** : Brent en 1D, Nelder-Mead en 2D, la méthode actuelle.
- **Fellner-Schall** : la mise à jour multiplicative de WHfull. Elle ne demande que la trace de V·P, que l'inverse
  sélective de Takahashi fournit en bande.
- **Newton en bande** : gradient analytique du critère, en bande, et hessien par différences finies de ce gradient
  (une ou deux évaluations de plus par itération), avec repli sur Fellner-Schall si le hessien n'est pas défini
  positif. Mémoire O(p·q).
- **Nelder-Mead puis Newton** : la méthode actuelle, suivie de quelques pas de Newton en bande depuis son point.
- **L-BFGS-B** : quasi-Newton de `optim` avec le gradient analytique en bande.

Le Newton exact de WHfull, au hessien analytique, a été mesuré comme référence. Son hessien demande la matrice V
dense : mémoire O(p²), contraire à l'exigence de stockage bande, et 11 s sur la grille 60×30 contre 3 s pour
`optim`. Il sert ici à repérer le vrai minimum : sur chaque cas où il tourne, il atteint le critère le plus bas, à
1e-11 près.

::: definition
**Écart de critère** : critère atteint par la méthode, moins le meilleur critère atteint sur le cas, PIRLS serré
à 1e-13 ; 0 pour la meilleure. **Écart d'edf** : même différence sur les degrés de liberté totaux `sum(edf)`, la
mesure qu'utilise `test-reference.R`, qui tolère 1e-3.
:::

Instrument calibré avant la mesure : le gradient analytique s'accorde avec les différences centrées du critère à
4,5e-7 près au pire (relatif), le hessien exact avec les différences du gradient à 5,2e-6 près.

### Cas mesurés

`mort` est `portfolio_mort` (45 âges), en vraisemblance (`ml`), en régression (`reg`) et avec q = 3 ; `LTC` est
`portfolio_LTC` (30 × 15) en `ml`, `reg` et q = (1, 3), les trois sélections 2D de `test-reference.R`. S'y ajoutent
deux cas où λ doit partir au bord (log-taux linéaire en 1D, et en 2D linéaire dans les deux dimensions) et les deux
grilles simulées de `dev/bench/bench.R`, 60 × 30 et 100 × 40, dont la vraie surface est linéaire selon la première
dimension et non linéaire selon la seconde. Les λ sont donnés dans l'ordre de `WH()`.

### En 1D : rien à gagner

Brent atteint le minimum à 1,2e-5 degré de liberté près sur les trois cas réels, en 12 à 13 ajustements et
quelques millisecondes ; Newton en bande y fait 16 ajustements et 11 calculs de gradient. Au bord (log-taux
linéaire), toutes les méthodes finissent au bord, `sum(edf)` = 2,000. Fellner-Schall y fait 172 itérations.

### En 2D : la précision et la robustesse

| Cas | `optim` | Newton en bande | Nelder-Mead puis Newton | L-BFGS-B | Fellner-Schall |
|---|---|---|---|---|---|
| LTC `ml` | 9,2e-7 · −4,0e-3 | 7e-12 · 1e-7 | 0 · 0 | 3e-11 · 6e-6 | 4,1e-4 · +9,7e-2 |
| LTC `reg` | 2,6e-6 · +1,06e-2 | 8e-13 · −1e-9 | 2e-12 · −2e-7 | 6e-13 · 3e-7 | 7,2e-7 · +2,0e-3 |
| LTC `ml` q = (1, 3) | 1,5e-7 · −7,0e-4 | 6e-14 · 1e-6 | 1e-13 · 1e-6 | 2e-10 · −1,1e-4 | 5,7e-4 · −2,8e-1 |
| linéaire en 2D | 1,1e-4 · −6,7e-3 | 2,2e-7 · −5,0e-5 | 1,1e-4 · −8,5e-3 | 1,0e-4 · −3,2e-3 | 5,3e-5 · −1,4e-2 |
| simulé 60 × 30 | 5,1e-2 · −3,25 | 4e-9 · 3,3e-4 | 5,1e-2 · −3,25 | **14 · −9,0** | 4,3e-5 · +4,3e-2 |
| simulé 100 × 40 | 5e-6 · 1e-5 | 3,0e-3 · +5,7e-2 | 0 · 0 | 1,3e-4 · +1,8e-2 | 3,3e-4 · +2,4e-2 |

Chaque case donne l'écart de critère, puis l'écart d'edf. Source : `resultats/proto_lambda-2026-11-28.txt`.

Trois constats :

- **Nelder-Mead s'arrête trop tôt.** Sur les trois sélections 2D de la suite de tests, il laisse 4e-3, 1,06e-2 et
  7e-4 degré de liberté sur la table. Le gain de critère à finir le travail est minime (1e-6) ; mais passer au
  minimum exact déplacerait deux des trois attentes de `test-reference.R` au-delà de leur tolérance.
- **Sur la grille 60 × 30, Nelder-Mead manque le minimum du critère, sans dommage mesurable.** Il s'arrête au bord,
  λ₁ = 2,3e11 : ajustement linéaire selon la première dimension, 9,8 degrés de liberté. Le minimum du critère est
  intérieur (λ₁ = 4,8e5, 13,0 degrés de liberté), plus bas de 0,05. Or la vraie surface simulée est exactement
  linéaire selon cette dimension, et le point de Nelder-Mead en est le plus proche : écart quadratique moyen à la
  vraie surface de 0,0174, contre 0,0195 au minimum du critère. Les deux ajustements diffèrent d'au plus
  0,67 écart-type (0,17 en médiane). WH 2.0.0 suit le même chemin (177 évaluations sur cette grille dans les deux
  versions, `dev/bench/timings-*.txt`) ; la 2.1 avertit de ce λ au bord. Source :
  `resultats/checks_lambda-2026-11-28.txt`.
- **Fellner-Schall n'optimise pas le même critère en vraisemblance.** Mené à convergence serrée, il annule le
  gradient privé du terme qui dérive les poids de travail par rapport à λ (3e-9 sur `mort`, 1e-9 sur LTC), pas le
  gradient complet (9e-3 et 6e-2) : il vise une autre approximation de la vraisemblance marginale, et reste à 1e-2
  (`mort`) et 0,1 (LTC) degré de liberté du minimum. En régression, où ce terme n'existe pas, il rejoint Newton à
  2e-6 près. Le Fellner-Schall de WHfull 0.1.0 s'arrête lui aussi loin du minimum (LTC : λ = 1 229 / 0,84 contre
  1 211 / 1,09). Écarté pour cette raison. L-BFGS-B est écarté aussi : sur la grille 60 × 30, il part aux deux
  bords et s'y arrête, à 14 points de critère du minimum.

::: ecart
Sur la grille 100 × 40, le minimum est au bord (λ₁ → ∞) et Newton en bande s'arrête avant : 5,7e-2 degré de
liberté et 3e-3 en critère, après cinq replis sur Fellner-Schall ; les deux ajustements diffèrent de moins de
0,01 écart-type. C'est le cas que la règle de bord d'ebmcd, reprise de mgcv (`3fc57f53` : un λ dont le gradient et
la courbure sont négligeables ne bouge plus), traite. Elle n'est pas prototypée ici.
:::

### Le coût

Les nombres d'évaluations sont déterministes ; les temps sont indicatifs, car la machine était partagée avec la
session du banc CRAN. Un calcul de gradient coûte une inverse sélective de Takahashi : négligeable sur LTC
(450 cellules), environ cinq factorisations de Cholesky sur 100 × 40 (estimé sur ce run : 16 ms par factorisation,
90 ms par inverse sélective).

| Cas | `optim` | Newton en bande | Nelder-Mead puis Newton |
|---|---|---|---|
| LTC `ml` | 63 · 162 · 0 · 216 ms | 17 · 41 · 13 · 108 ms | 67 · 170 · 4 · 278 ms |
| LTC `reg` | 61 · 61 · 0 · 50 ms | 17 · 17 · 13 · 82 ms | 66 · 66 · 4 · 72 ms |
| LTC `ml` q = (1, 3) | 63 · 141 · 0 · 118 ms | 21 · 46 · 16 · 156 ms | 68 · 151 · 4 · 340 ms |
| linéaire en 2D | 71 · 176 · 0 · 500 ms | 57 · 119 · 43 · 632 ms | 108 · 250 · 10 · 850 ms |
| simulé 60 × 30 | 177 · 372 · 0 · 3,4 s | 37 · 81 · 28 · 3,3 s | 212 · 444 · 7 · 5,6 s |
| simulé 100 × 40 | 75 · 177 · 0 · 2,8 s | 81 · 169 · 61 · 13,6 s | 90 · 215 · 4 · 3,7 s |

Chaque case donne : ajustements à λ fixé · factorisations de Cholesky · inverses sélectives · temps.

Newton en bande divise par trois à cinq le nombre d'ajustements sur LTC et sur la grille 60 × 30, pour un temps de
0,5 à 1,6 fois celui d'`optim` : chaque itération ajoute des inverses sélectives. Sur la grille 100 × 40, où le
minimum est au bord, il coûte de 5 à 7 fois le temps d'`optim` (deux runs, 4,8 et 6,7).

### Ce qu'un changement emporterait

- **Le périmètre** : seulement le critère REML en 2D. AIC, BIC et GCV n'ont pas de gradient analytique dans ce
  prototype et garderaient `optim` ; le 1D garde Brent. WH aurait donc deux chemins de sélection au lieu d'un.
- **Les résultats des utilisateurs** : les λ sélectionnés en 2D changent, de 7e-4 à 1e-2 degré de liberté sur LTC
  et de 3,25 degrés de liberté sur la grille 60 × 30. Les attentes 2D REML de `test-reference.R` (trois ajustements
  et deux prédictions) se recaleraient sur le nouveau minimum.
- **Le code** : gradient en bande (environ 40 lignes R, sur l'inverse sélective déjà en place), hessien par
  différences, recherche linéaire, repli, règle de bord à la mgcv ; tests du gradient contre les différences
  finies. Estimation : une demi-journée de session, plus un passage du banc CRAN.

## Ce qui reste à décider

::: question
Remplace-t-on Nelder-Mead par Newton en stockage bande pour la sélection REML en 2D ?
:::

::: {.note .court titre="Décision de l'auteur, 28 novembre 2026"}
« Garder optim » : la 2.1 garde Brent en 1D et Nelder-Mead en 2D.
:::

| Option | Ce qu'elle apporte | Ce qu'elle coûte |
|---|---|---|
| **`optim` inchangé** (proposition de la session) | rien à reprendre : le minimum manqué l'est de 1e-6 en critère sur LTC, et sur la grille 60 × 30 l'ajustement de Nelder-Mead est le plus proche de la vraie surface | l'écart au minimum reste, comme en 2.0.0 |
| Newton en bande, après un second prototype de la règle de bord | le minimum exact du critère, en 3 à 5 fois moins d'ajustements sur les petites grilles | une session de prototype puis une d'intégration ; 5 à 7 fois plus lent sur 100 × 40 tant que la règle de bord n'est pas mesurée ; un second chemin de sélection ; recalage de jusqu'à cinq attentes de la suite |
| Nelder-Mead suivi de quelques pas de Newton | le minimum exact sur LTC, pas sur la grille 60 × 30 | 4 à 5 ajustements de plus sur LTC, 15 à 37 sur les autres grilles ; recalage des mêmes attentes |

Deux décisions plus petites, indépendantes de la première :

- intégrer à la 2.1 les deux correctifs de la section « Deux correctifs de WHfull qui ont leur pendant dans WH »
  (garde des pivots du Cholesky bande, plancher d'arrondi de la déviance), chacun avec son test ;
- ajouter à `predict.WH_2d` une option qui saute la variance d'extrapolation (97 % du temps de `predict` sur
  100 × 40), au prix d'un argument de plus dans l'interface publique.
