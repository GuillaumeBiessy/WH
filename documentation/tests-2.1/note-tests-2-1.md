---
title: "La suite de tests de WH 2.1 : ce qu'elle couvre et ce qu'en disent les contrôles du CRAN"
subtitle: "326 attentes en 47 blocs, une vingtaine de secondes, 92 % des lignes exécutées, 100 % du C++. Il reste quatre bouts de code mort hérités de la 2.0.0, un affichage par défaut jamais exercé et un test qui casse sur une copie installée."
surtitre: "WH — note technique"
date: "28 novembre 2026"
pied: "WH — novembre 2026"
---

## La question

Avant de soumettre la 2.1 au CRAN, deux questions : que vérifie réellement la suite de tests de la version de
développement (branche `dev`, version `2.0.0.9000`) et où sont ses trous ; et passe-t-elle les contrôles additionnels
du CRAN, ceux qui ont fait échouer WH sous MKL en 2023 et en 2024. Les verdicts déjà obtenus sur la 2.0.0
(note `documentation/cran-tests/note-cran-tests.html`, 25 octobre) ne se rejouent pas : seule la 2.1 passe au banc.

Les mesures portent sur `origin/dev` au commit `aa19b79`, sous R 4.6.2. Elles se relancent par
`dev/couverture/inventaire.R`, sous le verrou machine, en deux minutes environ.

## Ce que contient la suite

Chaque fichier de `tests/testthat/`, lancé sur le paquet compilé en `-O2` comme dans le gate. Les durées sont celles d'une
machine partagée : elles situent les fichiers entre eux, sans plus.

| Fichier | Ce qu'il exerce | Blocs | Attentes | Durée (s) |
|---|---|--:|--:|--:|
| `test-1D.R` | noyaux bande 1D (pénalité, Cholesky, résolutions, inverse, diagonale de la variance) contre l'algèbre dense écrite en base R ; ajustements en régression et en vraisemblance, puis prédiction | 8 | 37 | 2,2 |
| `test-2D.R` | les mêmes noyaux en 2D, plus les produits par la pénalité (`P_y`, `P_K`) ; ajustements et prédiction 2D | 10 | 39 | 5,7 |
| `test-bugs.R` | un bloc par bug de la 2.0.0, rouge sur elle : cellule sans décès, données sans noms, λ de départ selon l'échelle des poids, Cholesky en échec pendant la sélection, prédiction sur des positions non contiguës, log-déterminant 1D sur une longue série | 6 | 84 | 4,3 |
| `test-convergence.R` | champ `convergence` ; avertissements d'un λ au bord, d'un échec de Nelder-Mead et du plafond du PIRLS, émis même à `verbose = 0` | 4 | 20 | 1,9 |
| `test-inputs.R` | refus des observations manquantes, infinies ou négatives, des décès sans exposition, des λ, ordres et dimensions invalides | 4 | 16 | 0,5 |
| `test-kernels.R` | inverse sélective de Takahashi, variance d'extrapolation 2D, critère REML : version bande contre formule dense | 3 | 13 | 1,2 |
| `test-methods.R` | `print`, tous les types de `plot` avant et après prédiction, `output_to_df`, `vcov` | 4 | 26 | 1,3 |
| `test-reference.R` | 34 ajustements comparés à ceux de la 2.0.0 (`fixtures/ref-2.0.0.rds`) : à 1e-10 près à λ fixé, à 1e-3 degré de liberté près à λ sélectionné | 3 | 81 | 2,5 |
| `test-roxygen-exports.R` | contrôle statique des blocs roxygen contre le `NAMESPACE` committé ; n'exerce aucun code du paquet, sauté sur le CRAN | 5 | 10 | 0,9 |
| **Total** | | **47** | **326** | **20,5** |

Aucune attente ne compare deux flottants à l'identique : toutes passent par une tolérance (la seule `expect_identical`
porte sur le code entier de retour d'`optim`). C'est ce qui protège la suite des écarts d'arrondi entre BLAS.

Sous le CRAN, `skip_on_cran()` saute les 5 blocs de `test-roxygen-exports.R` : la suite y compte **316 attentes**.

## Couverture

Mesurée par `covr` 3.6.5 : la part des lignes exécutées au moins une fois par les tests, R et C++, les exemples et la
vignette n'étant pas comptés. `covr` installe le paquet dans sa propre bibliothèque temporaire, jamais par-dessus la
2.0.0 de production. Une ligne couverte n'est pas une branche couverte : le 100 % du C++ dit que chaque ligne a tourné,
pas que chaque cas d'un `if` a été vu.

| Fichier | Lignes couvertes |
|---|--:|
| `src/compact.cpp` | 100,0 % |
| `src/lapack.cpp` | 100,0 % |
| `R/tools.R` | 87,6 % |
| `R/main.R` | 86,9 % |
| **Paquet** | **91,7 %** |

Les fonctions sous 100 % : `get_omega_pos` (0 %), `print_fit_infos` (56 %), `WH` (72 %), `get_valid_beta` (78 %),
`output_to_df` (79 %), `check_finite_nonneg` et `plot.WH_2d` (83 %), `print.WH_1d` (88 %), `compute_K` et `print.WH_2d`
(89 %), `get_pred_grid` (90 %), `predict.WH_1d` (91 %), `plot.WH_1d` et `predict.WH_2d` (94 %),
`fit_WH_fixed_lambda_ml` (96 %), `WH_outer` (97 %). Les 80 lignes jamais exécutées se rangent en trois catégories.

### Du code que rien ne peut atteindre

Établi par lecture du code (appelants et gardes), pas par une exécution. Tout est déjà dans la 2.0.0.

| Où | Pourquoi rien ne l'atteint |
|---|---|
| `get_omega_pos`, `R/tools.R:165` | aucun appelant dans `R/`, ni dans la 2.0.0 |
| `R/main.R:906`, branche `dims == 1` | elle se trouve dans un bloc gardé par `dims == 2` |
| `R/main.R:725`, avertissement « PIRLS failed to improve » | il suit `while (!valid_candidate)`, dont on ne sort qu'avec `valid_candidate` vrai |
| `output_to_df`, colonnes `d` et `ec` (`R/main.R:481` à `485`, `507` à `511`) | l'objet que renvoie `WH_fixed_lambda` ne porte ni `d` ni `ec`, et la sélection finale des colonnes les écarterait de toute façon |

### Du code atteignable que rien ne teste

Classé par gravité : ce qu'un utilisateur rencontre en premier, puis les cas rares.

| Gravité | Ce qui n'est pas testé | Où |
|---|---|---|
| moyenne | l'affichage du chemin par défaut : `verbose = 1` est la valeur par défaut de `WH()`, mais aucun test n'ajuste à λ fixé avec `verbose ≥ 1`, ni ne sélectionne avec `verbose ≥ 2` (`print_fit_infos` à 56 %) | `R/main.R:716`, `763`, `945`, `959` ; `R/tools.R:256` à `273` |
| moyenne | le PIRLS qui atteint son diviseur de pas maximal et revient à l'estimation de départ : message jamais émis par les tests, et soumis à `verbose`, alors que les avertissements de convergence sont émis quel que soit `verbose` depuis la décision du 26 octobre | `R/main.R:723` |
| faible | le refus d'extrapoler sur des positions non équidistantes | `R/tools.R:195` |
| faible | le critère quand il y a autant d'observations que l'ordre de la pénalité (`p == q`) | `R/tools.R:112` |
| faible | l'avertissement d'un ordre `q > 3` | `R/main.R:216` |
| faible | environ 45 messages de validation (`stop`) de `WH`, `predict`, `plot`, `print`, `output_to_df` | `R/main.R:88` à `181`, `256`, `314`, `458`, `533` à `645` |

### Un test qui casse sur une copie installée

::: {.ecart titre="test-roxygen-exports.R échoue dès qu'on teste le paquet installé hors du CRAN"}
Sa garde, `skip_if_not(dir.exists("R") && file.exists("NAMESPACE"))`, doit le sauter quand les sources manquent. Mais un
paquet installé a lui aussi un dossier `R/` (sous forme compilée, sans fichiers `.R`) et un `NAMESPACE`. Lancé par `covr`
avec `NOT_CRAN=true`, le test lit zéro bloc roxygen et déclare perdus les exports du `NAMESPACE` : 1 échec, mesuré le 28 novembre.
Sur le CRAN, `skip_on_cran()` le saute, sans conséquence pour la soumission. Sous `R CMD check`, le dossier du test ne
contient pas de `R/` : il se saute aussi [hypothèse]{.pastille .hyp}, à constater dans la ligne testthat du banc. Le
fichier est une copie identique dans sept dépôts R : sa correction vaut pour les sept.
:::

### Doublons

Un seul, bénin : la diagonale de la variance (`diag_V_compact_cpp`) se vérifie trois fois contre la même formule dense,
dans `test-1D.R`, `test-2D.R` et `test-kernels.R`, pour moins de 0,2 s. Les ajustements de `test-1D.R` et `test-2D.R`
(contre l'algèbre dense) et ceux de `test-reference.R` (contre la 2.0.0) se complètent : ils ne vérifient pas la même
chose.

## Les contrôles du CRAN

Le banc rejoue sur `dev` les configurations qui peuvent faire échouer un paquet R avec du code compilé (choix et
substituts justifiés dans la note du 25 octobre). Ce qu'on attend, écrit avant de lire les verdicts :

- une seule NOTE partout, « Version contains large components (2.0.0.9000) », que `R CMD check --as-cran` émet pour
  toute version de développement ; la NOTE du `CLAUDE.md` de la 2.0.0 disparaît, ce fichier étant passé au
  `.Rbuildignore` ;
- la même ligne testthat dans chaque configuration, 316 attentes passées et les 5 blocs du contrôle roxygen sautés ;
- `Rlapack.dll`, et elle seule, importée par le paquet compilé sous Windows.

| Étage | Configuration | 2.1 | 2.0.0, 25 octobre (non re-mesuré) |
|---|---|---|---|
| banc local | R-oldrel, BLAS et LAPACK de R | [en attente]{.pastille .hyp} | — |
| banc local | R-release, BLAS et LAPACK de R | [en attente]{.pastille .hyp} | 1 NOTE, 76 / 76 |
| banc local | R-devel, BLAS et LAPACK de R | [en attente]{.pastille .hyp} | — |
| banc local | noSuggests | [en attente]{.pastille .hyp} | 1 NOTE, 76 / 76 |
| banc local | OpenBLAS 0.3.29, un fil | [en attente]{.pastille .hyp} | 1 NOTE, 76 / 76 |
| banc local | MKL 2026.1, série, AVX2 et AVX-512 | [en attente]{.pastille .hyp} | 1 NOTE, 76 / 76 |
| banc local | MKL 2023.2, série, AVX2 et AVX | [en attente]{.pastille .hyp} | 1 NOTE, 76 / 76 |
| R-hub | `gcc-asan`, `clang-asan`, `clang-ubsan` | [en attente]{.pastille .hyp} | aucun signalement, 76 / 76 |
| R-hub | `nold`, `macos-arm64`, `lto`, `clang23`, `gcc16` | [en attente]{.pastille .hyp} | 1 à 2 NOTE, 76 / 76 |
| R-hub | `valgrind` | [en attente]{.pastille .hyp} | sans verdict, annulé après 6 h |

Le banc porte sur `dev` tel qu'il est le 28 novembre. Ce que les sessions d'optimisation et d'audit changeront ensuite
dans `R/` ou `src/` impose de le rejouer sur l'archive finale, avant la soumission.

## Pour l'audit

Gestes proposés, à valider dans la session d'audit. Aucun ne touche au comportement du paquet, sauf le deuxième.

1. Retirer le code mort : `get_omega_pos`, la branche `dims == 1` de `R/main.R:906`, l'avertissement de `R/main.R:725`,
   les colonnes `d` et `ec` d'`output_to_df`. Ses 12 lignes retirées, la couverture du R passe d'environ 87 % à 89 %.
2. Trancher si le retour du PIRLS à l'estimation de départ (`R/main.R:723`) est un avertissement de convergence, donc
   émis quel que soit `verbose`, puis le tester.
3. Ajouter un bloc à `test-methods.R` : `WH()` à λ fixé et sélectionné, avec `verbose = 1` et `2`, sous
   `expect_output` ou `expect_message`. Environ 6 attentes, moins d'une seconde.
4. Ajouter à `test-inputs.R` un tableau de cas `expect_error` pour les messages de validation, l'extrapolation non
   équidistante, `p == q` et l'avertissement `q > 3`. Environ 30 attentes, moins d'une demi-seconde.
5. Dans `test-roxygen-exports.R`, faire porter la garde sur la présence de fichiers `R/*.R` et non du dossier `R/`,
   puis propager la correction aux sept dépôts qui en ont la copie.
