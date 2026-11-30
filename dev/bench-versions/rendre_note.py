"""Renders the note documentation/perf-3.0.0/note-perf-3-0-0.html from the bench results.

    python dev/bench-versions/rendre_note.py --principal <label> [<label> ...] [--secondaire <label>]
                                             [--provisoire]

<label> is a folder of dev/bench-versions/resultats/ holding essais.tsv and precision.tsv written by
banc.py. --principal : the runs under the R with the reference BLAS, the BLAS of an R installed from
CRAN (decision of the author, 2026-11-30) ; when several labels are given, a (version, case, task) is
taken from the first label that measured it. --secondaire : the run under the production R
(OpenBLAS), shown in an annex that is not for publication. --provisoire marks the timings as taken on a
loaded machine. The sentences quoted from NEWS.md are read from its first "Computational changes".
"""
import argparse
import csv
import os
import re
import statistics as st
import sys

sys.path.insert(0, os.path.join(os.path.expanduser("~"), ".claude", "skills", "livrable-html", "scripts"))
import livrable_html as L  # noqa: E402

ICI = os.path.dirname(os.path.abspath(__file__))
RACINE = os.path.dirname(os.path.dirname(ICI))
SORTIE = os.path.join(RACINE, "documentation", "perf-3.0.0", "note-perf-3-0-0.html")
VERSIONS = ["1.1.2", "2.0.0", "3.0.0"]
CAS = {
    "mort1d": ("portfolio_mort (1D)", "portfolio_mort, âges 50 à 94 ans", "45 âges",
               "âges 20 à 109 ans", "90 positions"),
    "ltc2d": ("portfolio_LTC (2D)", "portfolio_LTC, âges 70 à 99 ans × durées 0 à 14 ans", "450 cellules",
              "âges 60 à 109 ans × durées 0 à 19 ans", "1 000 cellules"),
    "hmd2d": ("Mortalité des femmes en France (2D)", "HMD France, femmes, âges 0 à 99 ans × années 1985 à 2024",
              "4 000 cellules", "âges 0 à 109 ans × années 1985 à 2044", "6 600 cellules"),
}
TACHES = {
    "sel": "sélection de λ, REML (vraisemblance)",
    "aic": "sélection de λ, AIC (vraisemblance)",
    "bic": "sélection de λ, BIC (vraisemblance)",
    "gcv": "sélection de λ, GCV (vraisemblance)",
    "fix": "λ fixé (vraisemblance)",
    "pred": "extrapolation, <code>predict()</code> seul",
    "rsel": "sélection de λ, REML (régression)",
    "rfix": "λ fixé (régression)",
    "rpred": "λ fixé et extrapolation (régression)",
}
# Grid of the selection a user of the witness would run by hand : 1e-4 to 1e8 by factors of 10, on each
# dimension (proposed by the author, 2026-11-30). The witness has no selection : its cost is estimated as the
# number of fits times the measured time of one fit at fixed lambda (a dense solve costs the same whatever
# lambda ; the trace needed by BIC comes from the inverse the witness computes anyway).
GRILLE = 13


def lire(etiquette):
    d = os.path.join(ICI, "resultats", etiquette)
    with open(os.path.join(d, "essais.tsv"), encoding="utf-8") as fh:
        essais = [r for r in csv.DictReader(fh, delimiter="\t")]
    prec = {}
    p = os.path.join(d, "precision.tsv")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                prec[(r["version"], r["cas"], r["tache"])] = r
    agr, echecs = {}, {}
    for r in essais:
        if r["tour"] == "0":
            continue
        k = (r["version"], r["cas"], r["tache"])
        if r["statut"] != "ok":
            echecs[k] = r.get("erreur", "")
            continue
        a = agr.setdefault(k, {"t": [], "m": [], "libre": []})
        a["t"].append(float(r["t_med"]))
        a["m"].append((int(r["pic1"]) - int(r["cur0"])) / 1e6)
        a["libre"].append(int(r["memlibre_mo"]))
    calib = [r for r in essais if r["tache"] == "calib" and r["statut"] == "ok"]
    meta = next((r for r in essais if r.get("R")), {})  # the calibration row carries R and its BLAS
    return {"agr": {k: {"t": st.median(v["t"]), "m": st.median(v["m"]), "n": len(v["t"]),
                        "libre": min(v["libre"])} for k, v in agr.items()},
            "echecs": echecs, "prec": prec, "calib": calib, "meta": meta, "essais": essais}


def fusion(etiquettes):
    """Merges several runs : a (version, case, task) comes from the first run that measured it."""
    runs = [lire(e) for e in etiquettes]
    out = {"agr": {}, "echecs": {}, "prec": {}, "calib": runs[0]["calib"], "meta": runs[0]["meta"],
           "essais": [], "source": {}}
    for e, r in zip(etiquettes, runs):
        for k, v in r["agr"].items():
            if k not in out["agr"]:
                out["agr"][k] = v
                out["source"][k] = e
                out["echecs"].pop(k, None)
                if k in r["prec"]:
                    out["prec"][k] = r["prec"][k]
        for k, v in r["echecs"].items():
            if k not in out["agr"]:
                out["echecs"].setdefault(k, v)
        out["essais"] += r["essais"]
    return out


def temps(t):
    if t is None:
        return "—"
    if t >= 3600:
        return L.nombre(t / 3600, 1, "h")
    if t >= 600:
        return L.nombre(t / 60, 0, "min")
    if t < 0.1:
        return L.nombre(t * 1000, 1 if t < 0.01 else 0, "ms")
    return L.nombre(t, 2 if t < 10 else 1, "s")


def memoire(m):
    if m is None:
        return "—"
    if m < 5:
        return "&lt;&nbsp;5&nbsp;Mo"
    return L.nombre(m, 0, "Mo")


def ratio(a, b):
    if a is None or b is None or b <= 0:
        return "—"
    x = a / b
    return L.nombre(x, 1 if x < 10 else 0, "×") if x >= 1 else L.nombre(x, 2, "×")


def lam(x):
    return " / ".join(L.nombre(float(v), 1 if float(v) < 100 else 0) for v in x.split("/"))


def ratio_mem(a, b):
    if a is None or b is None or a < 5 or b < 5:
        return "—"
    return ratio(a, b)


def tableau_cas(agr, echecs, cas, taches, versions, cle, fmt, titre):
    lignes = []
    for t in taches:
        vals = [agr.get((v, cas, t), {}).get(cle) for v in versions]
        if all(x is None for x in vals) and not any((v, cas, t) in echecs for v in versions):
            continue
        cells = []
        for v, x in zip(versions, vals):
            cells.append("échec" if x is None and (v, cas, t) in echecs else fmt(x))
        i3 = versions.index("3.0.0")
        ref = vals[i3]
        rr = ratio_mem if cle == "m" else ratio
        rats = [rr(x, ref) for j, x in enumerate(vals) if j != i3]
        lignes.append([TACHES[t]] + cells + rats)
    autres = [v for v in versions if v != "3.0.0"]
    cols = ["tâche"] + versions + ["%s / 3.0.0" % v for v in autres]
    return L.bandeau_tableau(titre, L.tableau(cols, lignes, numeriques=range(1, len(cols))))


def phrases_news():
    """Bullets of the first 'Computational changes' section of NEWS.md, as written."""
    with open(os.path.join(RACINE, "NEWS.md"), encoding="utf-8") as fh:
        txt = fh.read()
    m = re.search(r"## Computational changes\n(.*?)\n## ", txt, re.S)
    if not m:
        sys.exit("NEWS.md : no 'Computational changes' section")
    return [b.strip() for b in re.split(r"\n\* ", "\n" + m.group(1).strip()) if b.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--principal", nargs="+", required=True)
    ap.add_argument("--secondaire")
    ap.add_argument("--provisoire", action="store_true")
    a = ap.parse_args()
    P = fusion(a.principal)
    agr, echecs, prec, calib, meta, essais = P["agr"], P["echecs"], P["prec"], P["calib"], P["meta"], P["essais"]
    S = lire(a.secondaire) if a.secondaire else None
    tours = [int(r["tour"]) for r in essais]
    n_tours = max(tours)
    libre = min(int(r["memlibre_mo"]) for r in essais if r["tour"] != "0")
    corps = []
    statut = ("provisoires, mesurés pendant que d'autres calculs occupaient la machine") if a.provisoire \
        else "mesurés sur machine réservée (au moins %s de mémoire libre)" % L.nombre(libre, 0, "Mo")
    dates = sorted({r["debut"][:10] for r in essais})
    corps.append(L.entete(
        "WH 3.0.0 — temps de calcul et mémoire face aux versions 1.1.2 et 2.0.0 et au code de ressources actuarielles",
        "Ce que coûte un lissage de Whittaker-Henderson avec chaque version publiée du paquet, et avec le code "
        "dense que diffuse ressources-actuarielles.net, sur des tables de mortalité et de dépendance réelles, "
        "avec la BLAS de référence d'un R installé depuis le CRAN.",
        "WH — note technique", "Banc du %s · jusqu'à %d tours · BLAS de référence · temps %s"
        % (" et ".join(dates), n_tours, statut)))
    SECTIONS = []

    def sec(titre, ancre):
        SECTIONS.append((ancre, titre))
        corps.append(L.section(len(SECTIONS), titre, ancre))

    corps.append("__SOMMAIRE__")

    sec("La question", "question")
    corps.append(
        "<p>La version 3.0.0 de WH, prête à être soumise au CRAN, est-elle plus rapide et moins gourmande en "
        "mémoire que les versions publiées, la dernière 1.x (1.1.2, août 2024) et la 2.0.0 (juin 2025), et que le "
        "code R de lissage diffusé sur ressources-actuarielles.net, le seul que la communauté actuarielle "
        "française utilise couramment ? La note de version de la 3.0.0 affirme des gains de vitesse chiffrés, "
        "qu'il faut confirmer ou corriger avant la soumission. Tous les temps sont pris avec la BLAS de "
        "référence, celle d'un R installé depuis le CRAN, donc celle de la plupart des utilisateurs.</p>")

    def g(ag, v, c, t, k):
        return ag.get((v, c, t), {}).get(k)

    def ecart(pr, v, c, t, champ):
        e = pr.get((v, c, t), {}).get(champ, "")
        return ("%.1e" % float(e)).replace(".", ",").replace("e-", "e−") if e not in ("", "NA") else "—"

    def grille(c):
        t = g(agr, "RA", c, "rfix", "t")
        n = GRILLE if c == "mort1d" else GRILLE ** 2
        return (t * n, n) if t is not None else (None, n)

    # En bref : le plus grand exemple, 3.0.0 contre 2.0.0 et contre le témoin
    big = "hmd2d"
    paires = []
    for t, lib in (("sel", "sélection de λ (REML)"), ("bic", "sélection de λ (BIC)"), ("fix", "λ fixé"),
                   ("pred", "extrapolation")):
        a2, a3 = g(agr, "2.0.0", big, t, "t"), g(agr, "3.0.0", big, t, "t")
        if a2 and a3:
            paires.append((ratio(a2, a3), "%s : 2.0.0 / 3.0.0" % lib))
    for t, lib in (("rfix", "λ fixé"), ("rpred", "extrapolation")):
        r, a3 = g(agr, "RA", big, t, "t"), g(agr, "3.0.0", big, t, "t")
        if r and a3:
            paires.append((ratio(r, a3), "%s : témoin / 3.0.0" % lib))
    if paires:
        sec("En bref", "bref")
        corps.append("<p>Rapports de temps de calcul sur la mortalité des femmes en France (4&nbsp;000 cellules "
                     "observées, 6&nbsp;600 avec l'extrapolation), BLAS de référence%s.</p>"
                     % (", provisoires" if a.provisoire else ""))
        corps.append(L.compteurs(paires))

    sec("Ce qui est comparé", "compare")
    corps.append(
        "<p><b>Les versions de WH.</b> 1.1.2 (archive du CRAN, R pur, algèbre dense ; en 2D, la sélection de λ "
        "réduit par défaut le problème à 200 paramètres par décomposition propre, ce qui en fait une "
        "approximation), 2.0.0 (CRAN, première version en stockage bande) et 3.0.0 (branche <code>dev</code>). "
        "Chacune est installée depuis son archive source dans sa propre bibliothèque, avec le même compilateur.</p>"
        "<p><b>Le témoin.</b> Les fonctions <code>W_H</code> de <code>WH_1.r</code> et <code>WH_2.r</code> de la "
        "page « Ressources R pour les modèles de durée » de ressources-actuarielles.net, reprises à "
        "l'identique, à trois lignes de graphique près retirées de la version 1D. Elles résolvent la régression "
        "pondérée sur les taux bruts en matrices pleines : <code>M = W + h K'K</code>, puis "
        "<code>solve(M) %*% W %*% U</code>, soit l'inverse complète d'une matrice n × n, n étant le nombre de "
        "cellules. Elles n'ont ni vraisemblance de Poisson, ni sélection de λ, ni extrapolation : la comparaison "
        "se fait donc en régression, à λ fixé, l'extrapolation du témoin passe par des poids nuls sur les "
        "cellules à extrapoler, et sa sélection de λ est estimée (section consacrée au témoin).</p>")
    lignes = [[CAS[c][1], CAS[c][2], CAS[c][3], CAS[c][4]] for c in CAS]
    corps.append(L.tableau(["exemple", "observé", "extrapolé sur", "taille"], lignes, numeriques=[1, 3]))
    corps.append(
        "<p>Les données de mortalité sont celles de la Human Mortality Database pour la France, femmes ; portfolio_mort et portfolio_LTC sont les jeux livrés avec le paquet. En régression, "
        "y = log(d / ec) et les poids valent d, comme dans les exemples de la 1.1.2. Le λ fixé est celui que "
        "sélectionne la 3.0.0 sur chaque exemple, en vraisemblance ou en régression selon la tâche.</p>")

    sec("Comment on mesure", "mesure")
    cal = ", ".join(L.nombre((int(r["pic1"]) - int(r["cur0"])) / 1e6, 0, "Mo") for r in calib)
    corps.append(
        "<p>Chaque essai (une version, un exemple, une tâche) tourne dans un processus R neuf ; dans un tour, les "
        "versions d'une même tâche passent l'une après l'autre, dans un ordre qui tourne d'un tour à l'autre. "
        "<b>Temps</b> : médiane des appels qui suivent le premier (les appels de moins de 0,1 s sont chronométrés "
        "en boucle), puis médiane sur les tours. <b>Mémoire</b> : pic de la mémoire engagée par le processus R "
        "pendant la tâche, lu par Windows, moins la mémoire en usage juste avant ; il compte les allocations de "
        "R, du C++ et de la BLAS, ce que <code>gc()</code> ne voit pas. Calibration : une allocation connue de "
        "1&nbsp;000&nbsp;Mo est lue %s.</p>" % cal)
    corps.append(
        "<p>R %s avec la BLAS et la LAPACK de référence (BLAS de %s Mo), celles d'un R installé depuis le CRAN "
        "sous Windows. Trois tours pour les versions 2.0.0 et 3.0.0 et pour le témoin sur les petits exemples ; un "
        "tour pour la 1.1.2 et pour le témoin sur la mortalité des femmes en France, dont un essai dure de "
        "quelques minutes à un quart d'heure.</p>"
        % (meta.get("R", "?"), L.nombre(float(meta.get("rblas_mo", "0") or 0), 1)))

    for c in CAS:
        if not any(k[1] == c for k in agr):
            continue
        sec(CAS[c][0], c)
        corps.append("<p>%s (%s), extrapolé sur %s (%s). Tâches en vraisemblance de Poisson puis en régression ; "
                     "le rapport se lit « combien de fois plus que la 3.0.0 ». La 1.1.2 n'est pas mesurée en "
                     "sélection par AIC, BIC ou GCV.</p>"
                     % (CAS[c][1], CAS[c][2], CAS[c][3], CAS[c][4]))
        ts = [t for t in TACHES if t not in ("rfix", "rpred")]
        corps.append(tableau_cas(agr, echecs, c, ts, VERSIONS, "t", temps, "Temps de calcul"))
        corps.append(tableau_cas(agr, echecs, c, ts, VERSIONS, "m", memoire,
                                 "Mémoire (pic pendant la tâche, en plus de la session)"))
        e1 = ecart(prec, "1.1.2", c, "sel", "ecart_max_3.0.0")
        if CAS[c][0].endswith("(2D)") and e1 != "—":
            corps.append(L.callout("note", "La sélection de λ de la 1.1.2 réduit le problème à 200 paramètres : "
                                   "elle ne rend pas le même lissage (écart maximal à la 3.0.0 : %s sur le logarithme "
                                   "des taux, λ retenus %s contre %s)." % (e1, lam(prec[("1.1.2", c, "sel")]["lambda"]), lam(prec[("3.0.0", c, "sel")]["lambda"])),
                                   court=True))
        if c == "hmd2d" and ("1.1.2", c, "fix") not in agr:
            x_ref, x_ob = g(agr, "1.1.2", c, "sel", "t"), g(S["agr"], "1.1.2", c, "sel", "t") if S else None
            corps.append(L.callout(
                "note", "La 1.1.2 n'est pas mesurée ici à λ fixé ni en extrapolation : en plein rang, ce sont des "
                "calculs denses de 1 à 2 Go, laissés de côté pour borner le temps machine du banc.%s Leurs temps "
                "avec OpenBLAS figurent en annexe." % (
                    " Avec la BLAS de référence, sa sélection de λ sur cette table prend %s, contre %s avec OpenBLAS "
                    "(%s)." % (temps(x_ref), temps(x_ob), ratio(x_ref, x_ob)) if x_ref and x_ob else ""),
                court=True))

    sec("Face au code de ressources actuarielles", "ra")
    corps.append(
        "<p>Même problème des deux côtés : régression pondérée, même λ, différences d'ordre 2. Avant tout "
        "chronométrage, les valeurs lissées du témoin et de la 3.0.0 se comparent, sur l'échelle du logarithme "
        "des taux.</p>")
    for c in CAS:
        lignes = []
        for t in ("rfix", "rpred"):
            if (("RA", c, t) not in agr) and (("RA", c, t) not in echecs):
                continue
            lignes.append([TACHES[t], temps(g(agr, "RA", c, t, "t")), temps(g(agr, "3.0.0", c, t, "t")),
                           ratio(g(agr, "RA", c, t, "t"), g(agr, "3.0.0", c, t, "t")),
                           memoire(g(agr, "RA", c, t, "m")), memoire(g(agr, "3.0.0", c, t, "m")),
                           ratio_mem(g(agr, "RA", c, t, "m"), g(agr, "3.0.0", c, t, "m")),
                           ecart(prec, "RA", c, t, "ecart_max_3.0.0"), ecart(prec, "RA", c, t, "ecart_obs_3.0.0")])
        tg, n = grille(c)
        if tg is not None:
            lignes.append(["sélection de λ : grille BIC de %d ajustements (estimation) contre REML" % n,
                           temps(tg), temps(g(agr, "3.0.0", c, "rsel", "t")),
                           ratio(tg, g(agr, "3.0.0", c, "rsel", "t")), "—", "—", "—", "—", "—"])
        if lignes:
            corps.append(L.bandeau_tableau(CAS[c][0], L.tableau(
                ["tâche", "témoin, temps", "3.0.0, temps", "rapport", "témoin, mémoire", "3.0.0, mémoire",
                 "rapport", "écart max", "écart, cellules observées"], lignes, numeriques=range(1, 9))))
    corps.append(L.callout(
        "note", "Le témoin ne sélectionne pas λ. Un utilisateur qui le choisirait par BIC parcourrait une grille, "
        "de 10<sup>−4</sup> à 10<sup>8</sup> par facteur 10 : 13 valeurs en 1D, 13 × 13 = 169 couples en 2D. Le temps "
        "affiché est ce nombre d'ajustements multiplié par le temps mesuré d'un ajustement à λ fixé : la résolution "
        "dense coûte autant quel que soit λ, et la trace qu'exige le BIC se lit sur l'inverse que le témoin calcule "
        "déjà. C'est une estimation, sans essai. La 3.0.0 est mesurée en sélection REML en régression ; ses "
        "sélections AIC, BIC et GCV coûtent du même ordre (tableaux par exemple, en vraisemblance).",
        titre="Sélection de λ avec le témoin : une estimation", court=True))
    corps.append(L.callout(
        "ecart", "Sans extrapolation, le témoin et la 3.0.0 rendent le même lissage, à l'arrondi près. En "
        "extrapolation 2D, ils ne résolvent plus le même problème : avec des poids nuls, le témoin réestime toute "
        "la grille étendue, et les différences qui relient les cellules observées aux cellules ajoutées déplacent "
        "aussi les valeurs observées (dernière colonne) ; <code>predict()</code> garde l'ajustement sur les "
        "cellules observées, et les trois versions de WH concordent entre elles. En 1D, les deux approches "
        "coïncident.", titre="Extrapolation : deux définitions"))

    sec("La note de version", "news")
    a2, a3 = g(agr, "2.0.0", big, "pred", "t"), g(agr, "3.0.0", big, "pred", "t")
    mesures = []
    for t in ("fix", "sel", "aic", "bic", "gcv", "pred"):
        x2, x3 = g(agr, "2.0.0", big, t, "t"), g(agr, "3.0.0", big, t, "t")
        if x2 and x3:
            mesures.append([TACHES[t], temps(x2), temps(x3), ratio(x2, x3),
                            ratio(g(agr, "2.0.0", "ltc2d", t, "t"), g(agr, "3.0.0", "ltc2d", t, "t"))])
    corps.append("<p>La section « Computational changes » de <code>NEWS.md</code>, telle qu'elle sera soumise :</p>")
    for b in phrases_news():
        corps.append("<blockquote><code style=\"white-space:normal\">%s</code></blockquote>"
                     % b.replace("&", "&amp;").replace("<", "&lt;"))
    corps.append("<p>Ce que mesure ce banc sur la mortalité des femmes en France, 2.0.0 contre 3.0.0, avec la BLAS "
                 "de référence :</p>")
    corps.append(L.tableau(["tâche", "2.0.0", "3.0.0", "2.0.0 / 3.0.0", "portfolio_LTC : 2.0.0 / 3.0.0"],
                           mesures, numeriques=[1, 2, 3, 4]))
    corps.append(
        "<p>Sur l'extrapolation, <code>predict()</code> prend %s en 2.0.0 et %s en 3.0.0, soit un "
        "rapport de %s%s.</p>" % (temps(a2), temps(a3), ratio(a2, a3), " (provisoire)" if a.provisoire else ""))

    if S:
        sag = S["agr"]

        def bornes(v):
            r = [g(agr, v, "hmd2d", t, "t") / g(sag, v, "hmd2d", t, "t") for t in TACHES
                 if g(agr, v, "hmd2d", t, "t") and g(sag, v, "hmd2d", t, "t")]
            return (L.nombre(min(r), 1), L.nombre(max(r), 1)) if r else ("—", "—")

        sec("Annexe : avec OpenBLAS (non publié)", "openblas")
        corps.append(
            "<p>Le même banc, sous le R de la machine de développement, dont la BLAS est OpenBLAS limitée à un fil "
            "(R %s, BLAS de %s Mo), trois tours, %s. Ces chiffres ne servent pas à la communication : la plupart "
            "des utilisateurs calculent avec la BLAS de référence. Sur la mortalité des femmes en France, passer "
            "d'OpenBLAS à la BLAS de référence multiplie les temps de la 3.0.0 par %s à %s, ceux de la 2.0.0 par %s "
            "à %s, ceux du témoin par %s à %s et ceux de la 1.1.2 par %s à %s.</p>"
            % ((S["meta"].get("R", "?"), L.nombre(float(S["meta"].get("rblas_mo", "0") or 0), 1),
                S["essais"][0]["debut"][:10]) + bornes("3.0.0") + bornes("2.0.0") + bornes("RA") + bornes("1.1.2")))
        lignes = []
        for c in CAS:
            for t in TACHES:
                x = [g(sag, v, c, t, "t") for v in VERSIONS + ["RA"]]
                if all(y is None for y in x):
                    continue
                lignes.append([CAS[c][0], TACHES[t]] + [temps(y) for y in x] +
                              [ratio(x[1], x[2]), ratio(x[3], x[2])])
        corps.append(L.tableau(["exemple", "tâche", "1.1.2", "2.0.0", "3.0.0", "témoin", "2.0.0 / 3.0.0",
                                "témoin / 3.0.0"], lignes, numeriques=range(2, 8)))

    html = "".join(corps).replace("__SOMMAIRE__", L.sommaire(SECTIONS))
    os.makedirs(os.path.dirname(SORTIE), exist_ok=True)
    with open(SORTIE, "w", encoding="utf-8") as fh:
        fh.write(L.page("WH 3.0.0 — performances", html))
    print(SORTIE)


if __name__ == "__main__":
    main()
