---
title: "La suite de tests de WH 2.1 : ce qu'elle couvre et ce qu'en disent les contrôles du CRAN"
subtitle: "À l'inventaire, avant l'audit : 326 attentes en 47 blocs, une vingtaine de secondes, 92 % des lignes exécutées, 100 % du C++. Il reste quatre bouts de code mort hérités de la 2.0.0, un affichage par défaut jamais exercé et un test qui casse sur une copie installée. L'audit a depuis retiré ce code mort, ajouté ces tests et corrigé l'échec sous R-devel qui bloquait la soumission : voir la note d'audit."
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
contient pas de `R/` : il se saute aussi, comme le montrent les 5 blocs sautés de chaque contrôle du banc. Le
fichier est une copie identique dans sept dépôts R : sa correction vaut pour les sept.
:::

### Doublons

Un seul, bénin : la diagonale de la variance (`diag_V_compact_cpp`) se vérifie trois fois contre la même formule dense,
dans `test-1D.R`, `test-2D.R` et `test-kernels.R`, pour moins de 0,2 s. Les ajustements de `test-1D.R` et `test-2D.R`
(contre l'algèbre dense) et ceux de `test-reference.R` (contre la 2.0.0) se complètent : ils ne vérifient pas la même
chose.

## Les contrôles du CRAN

Le banc rejoue les configurations qui peuvent faire échouer un paquet R avec du code compilé (choix et substituts
justifiés dans la note du 25 octobre), après mise à jour de ses copies le 28 novembre : R 4.6.2 en version stable et
4.6.1 en version précédente, R-devel du 17 novembre, MKL 2026.2, la version que le CRAN utilise aujourd'hui. Il porte
sur `dev` à `db35ad5`, qui inclut les deux correctifs de la session d'optimisation (`d6d844f`, `d3ead77`) : la suite y
compte 339 attentes, 329 hors du contrôle roxygen.

Ce qui était attendu, écrit avant de lire les verdicts : une seule NOTE partout, « Version contains large components
(2.0.0.9000) », que `R CMD check --as-cran` émet pour toute version de développement ; la même ligne testthat dans chaque
configuration, les 5 blocs du contrôle roxygen sautés ; `Rlapack.dll`, et elle seule, importée par le paquet compilé.
Les trois se vérifient, sauf la ligne testthat, qui diffère entre R stable et R-devel.

| Configuration | Bibliothèque annoncée | Statut | Tests |
|---|---|---|---|
| R-oldrel (4.6.1), BLAS et LAPACK de R | reference | 1 NOTE | 329 / 329 |
| R-release (4.6.2), BLAS et LAPACK de R | reference | 1 NOTE | 329 / 329 |
| R-devel, BLAS et LAPACK de R | reference | [1 ERROR]{.pastille .ko} | 328 / 329 |
| R-devel, noSuggests | reference | [1 ERROR]{.pastille .ko} | 328 / 329 |
| R-devel, OpenBLAS 0.3.29, un fil | Core: Haswell | [1 ERROR]{.pastille .ko} | 328 / 329 |
| R-devel, MKL 2026.2, série, AVX-512 | oneMKL 2026 Update 2 AVX-512 | [1 ERROR]{.pastille .ko} | 328 / 329 |
| R-devel, MKL 2026.2, série, AVX2 | oneMKL 2026 Update 2 AVX2 | [1 ERROR]{.pastille .ko} | 328 / 329 |
| R-devel, MKL 2023.2, série, AVX2 | oneMKL 2023.0 Update 2 AVX2 | [1 ERROR]{.pastille .ko} | 328 / 329 |
| R-devel, MKL 2023.2, série, AVX | oneMKL 2023.0 Update 2 AVX | [1 ERROR]{.pastille .ko} | 328 / 329 |

L'ERROR est partout le même test : `test-bugs.R:123`. Aucune bibliothèque d'algèbre linéaire ne fait échouer un test
qui passe sous le BLAS de référence : **sous MKL et OpenBLAS, la 2.1 se comporte comme sous le BLAS de référence.** Dans chaque contrôle,
le paquet compilé n'importe que `Rlapack.dll`.

::: {.ecart titre="Un test échouait sous R-devel : corrigé dans le code"}
Sur `db35ad5`, `test-bugs.R:123` échouait sous toutes les configurations R-devel :
`expect_equal(pred2$y_pred[as.character(70:99), as.character(0:14)], fit2$y_hat)`. `fit2$y_hat` portait des noms sur
ses dimensions (`names(dim())` valant `age`, `duration`), que la sous-matrice extraite n'a pas, et `expect_equal`
compare cet attribut ; les valeurs étaient égales. Ces noms viennent des données : `portfolio_LTC$d` a un `dim` nommé.
La sélection 2D transpose les données puis les remet dans leur sens ; `t()` de R 4.6.2 efface ces noms, celui de
R-devel (r90926) les permute et les garde, comme `aperm()` l'a toujours fait. Un ajustement à λ fixé, qui ne
transpose pas, les gardait sous toutes les versions de R : la sortie dépendait donc à la fois du chemin et de la
version. La NEWS de R-devel n'annonce pas le changement de `t()` (cherché : `t()`, `aperm`, `names(dim`) ; il est
mesuré. Correctif `d47f461` : les matrices rendues par un ajustement 2D ne portent plus de noms sur `dim()`, comme
celles de `predict()`, et un bloc de `test-bugs.R` vérifie que les chemins sélectionné, transposé ou non, à λ fixé et
en régression rendent les mêmes attributs. La suite passe sous R-devel, R 4.6.2 à LAPACK de référence et R 4.6.2 de
production (`dev/test_installed.R`, sur une copie installée).
:::

::: {.ecart titre="Le gate du dépôt ne voit pas la LAPACK de référence du CRAN"}
Le R de production de cette machine (`C:\Program Files\R\R-4.6.2`) a OpenBLAS à la place de **la LAPACK** autant que du
BLAS : ses `Rblas.dll` et `Rlapack.dll` sont la même DLL d'OpenBLAS 0.3.29 (même empreinte). Le gate
`dev/run_tests_staged.R`, l'inventaire et la couverture de cette note y ont tourné. Sur `dev` avant les correctifs
(`cc3c6c4`), le banc a fait échouer `test-bugs.R:56` sous la LAPACK de référence de R 4.6.1, 4.6.2 et R-devel
(« LAPACK dpbtrf failed with info = 449 » pendant la sélection), alors que le gate était vert. Le correctif `d6d844f`
l'a fait passer. Un gate vert ne vaut donc que pour OpenBLAS : seul le banc dit ce que voit le CRAN sous Windows et Debian.
:::

### La calibration du banc

Avant tout verdict, le banc vérifie qu'il voit un défaut connu : WH 1.0.6, refusé au CRAN sous MKL en 2023, doit
rater des tests sous MKL 2023.2 en AVX et les passer tous sous le MKL du jour. Le 28 novembre, ce contrôle automatique a
échoué, et le banc n'a rendu aucun verdict. Les bibliothèques annoncées étaient pourtant les bonnes : c'est le témoin
qui varie d'un passage à l'autre.

| WH 1.0.6 sous | Échecs mesurés le 28 novembre |
|---|--:|
| MKL 2023.2, série, AVX | 0, puis 4 au second passage |
| MKL 2023.2, série, AVX2 | 3 |
| MKL 2026.2, série, AVX2 (processeur du CRAN) | 0 |
| MKL 2026.2, série, AVX-512 (processeur de cette machine) | 7 |

Le banc voit bien les échecs que MKL provoque, et MKL 2026.2 sur le processeur du CRAN ne fait rien échouer, ce qui
est la réponse connue. Les configurations de la 2.1 ont donc été lancées sans la calibration automatique, celle-ci ayant
été refaite à la main ci-dessus. Le contrôle automatique est trop fragile : il ne fait qu'un tirage, et il juge le
« sans échec » sur les noyaux AVX-512 de cette machine, que le CRAN n'a pas.

### Sur R-hub

Lancé avec ton accord sur `dev` à `db35ad5` (exécution 46154578957 du flux `rhub.yaml`). Un premier passage, sur
`cc3c6c4`, avant les correctifs, avait rendu le même échec de `test-bugs.R` sous R-devel sur 7 plates-formes, et
aucun signalement des sanitizers ; il a été annulé.

| Plate-forme R-hub | Statut | Tests | Sanitizer |
|---|---|---|---|
| `gcc-asan`, `clang-asan`, `clang-ubsan` | [1 ERROR]{.pastille .ko} | 328 / 329 | aucun signalement |
| `nold`, `macos-arm64`, `clang23`, `gcc16` (R-devel) | [1 ERROR]{.pastille .ko} | 328 / 329 | — |
| `lto` (R stable) | 1 NOTE | 329 / 329 | — |
| `valgrind` | [en cours]{.pastille .hyp} : sans verdict à la rédaction | — | — |

L'ERROR est partout `test-bugs.R:123`, comme au banc local. Les sanitizers ne signalent rien dans le code C++.

Ce que le banc ne rejoue pas : BLIS, la LAPACK 3.12.0 de Fedora sous OpenBLAS, l'ordre d'installation de Fedora.

## Pour l'audit

Gestes proposés, à valider dans la session d'audit. Le premier conditionne la soumission. Le sort de chacun
est donné dans `documentation/audit-2.1/note-audit-wh-2-1.html`.

0. Faire passer `test-bugs.R:123` sous R-devel : comparer sans l'attribut des noms de dimensions, ou ne pas les
   poser sur `y_hat`, après avoir établi d'où R-devel les tire. Puis rejouer `/cran-tests` sur l'archive finale.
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
6. Faire tourner le gate du dépôt, ou au moins `test-bugs.R`, sous une LAPACK de référence (copie privée
   `R-prive/R-4.6.2-ref`), puisque le R de production a celle d'OpenBLAS.
