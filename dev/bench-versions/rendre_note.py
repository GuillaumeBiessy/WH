"""Renders the note documentation/perf-3.0.0/note-perf-3-0-0.html from the bench results.

    python dev/bench-versions/rendre_note.py --principal <label> [--reference <label>] [--provisoire]

<label> is a folder of dev/bench-versions/resultats/ holding essais.tsv and precision.tsv written by
banc.py ; --principal is the run under the production R, --reference the run under the R with the
reference BLAS ; --provisoire marks the timings as taken on a loaded machine.
"""
import argparse
import csv
import os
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
    "sel": "sélection de λ (vraisemblance)",
    "fix": "λ fixé (vraisemblance)",
    "pred": "extrapolation, <code>predict()</code> seul",
    "rsel": "sélection de λ (régression)",
    "rfix": "λ fixé (régression)",
    "rpred": "λ fixé et extrapolation (régression)",
}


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
    meta = essais[1] if len(essais) > 1 else {}
    return {k: {"t": st.median(v["t"]), "m": st.median(v["m"]), "n": len(v["t"]),
                "libre": min(v["libre"])} for k, v in agr.items()}, echecs, prec, calib, meta, essais


def temps(t):
    if t is None:
        return "—"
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
        rats = [ratio(x, ref) for j, x in enumerate(vals) if j != i3]
        lignes.append([TACHES[t]] + cells + rats)
    autres = [v for v in versions if v != "3.0.0"]
    cols = ["tâche"] + versions + ["%s / 3.0.0" % v for v in autres]
    return L.bandeau_tableau(titre, L.tableau(cols, lignes, numeriques=range(1, len(cols))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--principal", required=True)
    ap.add_argument("--reference")
    ap.add_argument("--provisoire", action="store_true")
    a = ap.parse_args()
    agr, echecs, prec, calib, meta, essais = lire(a.principal)
    ref = lire(a.reference) if a.reference else None
    n_tours = max(int(r["tour"]) for r in essais)
    libre = min(int(r["memlibre_mo"]) for r in essais if r["tour"] != "0")
    corps = []
    statut = ("provisoires, mesurés sur machine chargée (au moins %s de mémoire libre seulement) ; les temps "
              "définitifs viennent de l'essai sur machine vide" % L.nombre(libre, 0, "Mo")) if a.provisoire \
        else "mesurés sur machine vide (au moins %s de mémoire libre)" % L.nombre(libre, 0, "Mo")
    corps.append(L.entete(
        "WH 3.0.0 — temps de calcul et mémoire face aux versions 1.1.2 et 2.0.0 et au code de ressources actuarielles",
        "Ce que coûte un lissage de Whittaker-Henderson avec chaque version publiée du paquet, et avec le code "
        "dense que diffuse ressources-actuarielles.net, sur des tables de mortalité et de dépendance réelles.",
        "WH — note technique", "Banc du %s · %d tours · temps %s" % (essais[0]["debut"][:10], n_tours, statut)))
    SECTIONS = []

    def sec(titre, ancre):
        SECTIONS.append((ancre, titre))
        corps.append(L.section(len(SECTIONS), titre, ancre))

    globals()["_sec"] = sec
    corps.append("__SOMMAIRE__")

    sec("La question", "question")
    corps.append(
        "<p>La version 3.0.0 de WH, prête à être soumise au CRAN, est-elle plus rapide et moins gourmande en "
        "mémoire que les versions publiées, la dernière 1.x (1.1.2, août 2024) et la 2.0.0 (juin 2025), et que le "
        "code R de lissage diffusé sur ressources-actuarielles.net, le seul que la communauté actuarielle "
        "française utilise couramment ? La note de version de la 3.0.0 affirme un gain de vitesse chiffré, qu'il "
        "faut confirmer ou corriger avant la soumission.</p>")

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
        "se fait donc en régression, à λ fixé, et l'extrapolation du témoin passe par des poids nuls sur les "
        "cellules à extrapoler.</p>")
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
        "<p>R %s, %s. Sur cette machine, la BLAS est OpenBLAS limitée à un fil "
        "(<code>OPENBLAS_NUM_THREADS=1</code>) ; un R installé depuis le CRAN sous Windows utilise la BLAS de "
        "référence, plus lente sur les produits de matrices pleines dont vit le témoin%s.</p>"
        % (meta.get("R", "?"), "BLAS de %s Mo" % L.nombre(float(meta.get("rblas_mo", "0") or 0), 1)
           if meta else "", " : la section consacrée au témoin donne aussi ses temps sous cette BLAS"
           if ref else ""))

    for c in CAS:
        if not any(k[1] == c for k in agr):
            continue
        sec(CAS[c][0], c)
        corps.append("<p>%s (%s), extrapolé sur %s (%s).</p>" % (CAS[c][1], CAS[c][2], CAS[c][3], CAS[c][4]))
        ts = [t for t in TACHES if t != "rfix" and t != "rpred"]
        corps.append(tableau_cas(agr, echecs, c, ts, VERSIONS, "t", temps, "Temps de calcul"))
        corps.append(tableau_cas(agr, echecs, c, ts, VERSIONS, "m", memoire, "Mémoire (pic, en plus de la session)"))

    sec("Face au code de ressources actuarielles", "ra")
    corps.append(
        "<p>Même problème des deux côtés : régression pondérée, même λ, même ordre de différences (2). Avant tout "
        "chronométrage, les valeurs lissées du témoin et de la 3.0.0 se comparent : l'écart maximal (échelle du "
        "logarithme des taux) figure en dernière colonne.</p>")
    vs = VERSIONS + ["RA"]
    for c in CAS:
        lignes = []
        for t in ("rfix", "rpred"):
            if (("RA", c, t) not in agr) and (("RA", c, t) not in echecs):
                continue
            g = lambda v, k: agr.get((v, c, t), {}).get(k)  # noqa: E731
            e = prec.get(("RA", c, t), {}).get("ecart_max_3.0.0", "")
            lignes.append([TACHES[t], temps(g("RA", "t")), temps(g("3.0.0", "t")), ratio(g("RA", "t"), g("3.0.0", "t")),
                           memoire(g("RA", "m")), memoire(g("3.0.0", "m")), ratio(g("RA", "m"), g("3.0.0", "m")),
                           ("%.1e" % float(e)).replace(".", ",") if e not in ("", "NA") else "—"])
        if lignes:
            corps.append(L.bandeau_tableau(CAS[c][0], L.tableau(
                ["tâche", "témoin, temps", "3.0.0, temps", "rapport", "témoin, mémoire", "3.0.0, mémoire",
                 "rapport", "écart max"], lignes, numeriques=range(1, 8))))

    html = "".join(corps).replace("__SOMMAIRE__", L.sommaire(SECTIONS))
    os.makedirs(os.path.dirname(SORTIE), exist_ok=True)
    with open(SORTIE, "w", encoding="utf-8") as fh:
        fh.write(L.page("WH 3.0.0 — performances", html))
    print(SORTIE)


if __name__ == "__main__":
    main()
