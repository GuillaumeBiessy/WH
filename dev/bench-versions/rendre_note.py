"""Renders the note documentation/perf-3.0.0/note-perf-3-0-0.html from the bench results.

    python dev/bench-versions/rendre_note.py --principal <label> [<label> ...] [--precis <label>]
                                             [--secondaire <label>] [--provisoire]

<label> is a folder of dev/bench-versions/resultats/ holding essais.tsv and precision.tsv written by
banc.py. --principal : the runs under the R with the reference BLAS, the BLAS of an R installed from
CRAN (decision of the author, 2026-11-30) ; when several labels are given, a (version, case, task) is
taken from the first label that measured it. --secondaire : the run under the production R
(OpenBLAS), shown in an annex that is not for publication. --provisoire marks the timings as taken on a
loaded machine. --precis : the run of banc_precis.py (bench::mark, the trials under one second) ; its
timings replace those of the principal runs for the cells it measured, with their quartiles, and its
decomposition/ folder feeds the section on the tasks where 3.0.0 is slower than 2.0.0. The sentences
quoted from NEWS.md are read from its first "Computational changes".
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
                        "lo": min(v["t"]), "hi": max(v["t"]), "libre": min(v["libre"])} for k, v in agr.items()},
            "echecs": echecs, "prec": prec, "calib": calib, "meta": meta, "essais": essais}


def lire_tsv(chemin):
    with open(chemin, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def lire_precis(etiquette):
    """Precise timings (banc_precis.py) : per cell, median over the rounds of the per-round medians, the
    per-round quartiles (median over the rounds) and the range of the per-round medians."""
    d = os.path.join(ICI, "resultats", etiquette)
    tous = lire_tsv(os.path.join(d, "precis.tsv"))
    par = {}
    for r in tous:
        if r["statut"] == "ok":
            par.setdefault((r["version"], r["cas"], r["tache"]), []).append(r)
    out = {}
    for k, rs in par.items():
        meds = [float(r["t_med"]) for r in rs]
        out[k] = {"t": st.median(meds), "q1": st.median(float(r["t_q1"]) for r in rs),
                  "q3": st.median(float(r["t_q3"]) for r in rs), "lo": min(meds), "hi": max(meds),
                  "n": len(rs), "itr": sum(int(r["n_itr"]) for r in rs),
                  "gc": sum(int(r["n_gc"]) for r in rs) / sum(int(r["n_itr"]) for r in rs)}
    echecs = {(r["version"], r["cas"], r["tache"]): r["erreur"] for r in tous if r["statut"] != "ok"}
    dec = os.path.join(d, "decomposition")
    decomp = {}
    if os.path.isdir(dec):
        for nom in ("comptes", "etapes", "profil"):
            decomp[nom] = sum((lire_tsv(os.path.join(dec, "%s_%s.tsv" % (nom, v))) for v in ("2.0.0", "3.0.0")
                               if os.path.exists(os.path.join(dec, "%s_%s.tsv" % (nom, v)))), [])
        c1 = os.path.join(dec, "comptes_1d_criteres.tsv")
        decomp["comptes_1d"] = lire_tsv(c1) if os.path.exists(c1) else []
    return {"agr": out, "echecs": echecs, "calib": lire_tsv(os.path.join(d, "calibration.tsv")),
            "decomp": decomp, "rows": tous}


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


def unite(t):
    """(divisor, unit, decimals) of a time : three significant digits under ten minutes."""
    if t >= 3600:
        return 3600, "h", 1
    if t >= 600:
        return 60, "min", 0
    if t >= 1:
        return 1, "s", 2 if t < 10 else 1
    if t >= 1e-3:
        x = t * 1e3
        return 1e-3, "ms", 2 if x < 10 else 1 if x < 100 else 0
    x = t * 1e6
    return 1e-6, "µs", 1 if x < 100 else 0


def temps(t):
    if t is None:
        return "—"
    k, u, d = unite(t)
    return L.nombre(t / k, d, u)


def temps_plage(e):
    """Time of a cell with its spread : quartiles of the iterations for a precise cell, range of the
    rounds otherwise (nothing for a single round)."""
    if not e or e.get("t") is None:
        return "—"
    t = e["t"]
    k, u, d = unite(t)
    if "q1" in e:
        lo, hi, quoi = e["q1"], e["q3"], "quartiles des répétitions"
    elif e.get("n", 1) > 1:
        lo, hi, quoi = e["lo"], e["hi"], "plus court et plus long des tours"
    else:
        return temps(t)
    return '%s <span style="color:#6b7280;font-size:0.85em" title="%s">(%s–%s)</span>' % (
        temps(t), quoi, L.nombre(lo / k, d), L.nombre(hi / k, d))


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
            cells.append("échec" if x is None and (v, cas, t) in echecs else
                         temps_plage(agr.get((v, cas, t))) if cle == "t" else fmt(x))
        i3 = versions.index("3.0.0")
        ref = vals[i3]
        rr = ratio_mem if cle == "m" else ratio
        rats = [rr(x, ref) for j, x in enumerate(vals) if j != i3]
        lignes.append([TACHES[t]] + cells + rats)
    autres = [v for v in versions if v != "3.0.0"]
    cols = ["tâche"] + versions + ["%s / 3.0.0" % v for v in autres]
    return L.bandeau_tableau(titre, L.tableau(cols, lignes, numeriques=range(1, len(cols))))


def section_ralentissements(sec, corps, agr, ancien, D):
    """Tasks where 3.0.0 is slower than 2.0.0, and why : same path (counts), dearer solve (steps, profile)."""
    def t(v, c, k):
        return agr.get((v, c, k), {}).get("t")

    cpt = {}
    for r in D["comptes"] + D["comptes_1d"]:
        cpt[(r["version"], r["cas"], r["tache"])] = (
            int(r["fit_WH_fixed_lambda_ml"]) + int(r["fit_WH_fixed_lambda_reg"]), int(r["fit_pen_reg"]))
    et = {(r["version"], r["cas"], r["cadre"], r["etape"]): r for r in D["etapes"]}

    def cout(v, c, cadre, etape):
        r = et.get((v, c, cadre, etape))
        return float(r["t_med"]) if r else None

    def delta(c, cadre):
        a, b = cout("2.0.0", c, cadre, "fit_pen_reg"), cout("3.0.0", c, cadre, "fit_pen_reg")
        return b - a if a is not None and b is not None else None

    prof = {}
    for r in D["profil"]:
        if r["genre"] == "total":
            prof.setdefault((r["version"], r["cas"], r["tache"]), {})[r["fonction"]] = float(r["pct"])

    sec("Là où la 3.0.0 est plus lente", "ralentissements")
    lents = [(c, k) for c in CAS for k in TACHES
             if t("2.0.0", c, k) and t("3.0.0", c, k) and t("3.0.0", c, k) > 1.02 * t("2.0.0", c, k)]
    corps.append(
        "<p>Sur la mortalité des femmes en France et sur portfolio_LTC, la 3.0.0 est plus rapide que la 2.0.0 sur "
        "toutes les tâches, sauf la sélection REML en vraisemblance de portfolio_LTC (%s contre %s). Sur "
        "portfolio_mort (45 âges), elle est plus lente sur presque toutes les tâches, de quelques dizaines de "
        "microsecondes à 1,5 ms : des écarts invisibles à l'usage, mais qu'il fallait comprendre.</p>"
        % (temps(t("3.0.0", "ltc2d", "sel")), temps(t("2.0.0", "ltc2d", "sel"))))

    # the gaps reported before the precise measurement
    revus = [("mort1d", "sel"), ("ltc2d", "sel"), ("ltc2d", "rsel"), ("mort1d", "pred")]
    lignes = []
    for c, k in revus:
        o2, o3 = ancien.get(("2.0.0", c, k), {}).get("t"), ancien.get(("3.0.0", c, k), {}).get("t")
        n2, n3 = t("2.0.0", c, k), t("3.0.0", c, k)
        if None in (o2, o3, n2, n3):
            continue
        verdict = (("confirmé, moindre" if n3 / n2 < 0.8 * o3 / o2 else "confirmé") if n3 > 1.05 * n2 else
                   "dans la dispersion" if n3 > 0.95 * n2 else "infirmé")
        lignes.append([CAS[c][0], TACHES[k], "%s → %s (%s)" % (temps(o2), temps(o3), ratio(o3, o2)),
                       "%s → %s (%s)" % (temps(n2), temps(n3), ratio(n3, n2)), verdict])
    if lignes:
        corps.append(L.bandeau_tableau(
            "Les écarts relevés le 30 novembre, revus par la mesure précise (2.0.0 → 3.0.0)",
            L.tableau(["exemple", "tâche", "30 novembre, 3 tours, chronométrage en boucle",
                       "mesure précise", "écart"], lignes, numeriques=[2, 3])))
        corps.append(
            "<p>Le 30 novembre, chacun de ces temps était la médiane de 7 mesures par tour, chacune une boucle "
            "d'appels d'environ 0,3 s chronométrée par l'horloge de R, après un seul appel préalable. Ces temps sont "
            "presque tous plus élevés que les temps précis, jusqu'à deux fois, et plus pour la 3.0.0 que pour la "
            "2.0.0. La cause de cet excès n'est pas établie (hypothèse : un échauffement trop court).</p>")

    # same path in both versions
    lignes = []
    for c, k in [("mort1d", "sel"), ("mort1d", "rsel"), ("mort1d", "aic"), ("mort1d", "bic"), ("mort1d", "gcv"),
                 ("ltc2d", "sel"), ("ltc2d", "rsel")]:
        a2, a3 = cpt.get(("2.0.0", c, k)), cpt.get(("3.0.0", c, k))
        if a2 and a3:
            lignes.append([CAS[c][0], TACHES[k], "%d / %d" % (a2[0], a3[0]), "%d / %d" % (a2[1], a3[1])])
    corps.append(L.bandeau_tableau(
        "Même chemin dans les deux versions : évaluations du critère et résolutions du système, 2.0.0 / 3.0.0",
        L.tableau(["exemple", "tâche", "évaluations du critère", "résolutions du système pénalisé"], lignes,
                  numeriques=[2, 3])))
    corps.append(
        "<p>Comptés sur un appel de chaque tâche : les deux versions essaient les mêmes λ, dans le même ordre, "
        "et l'algorithme itératif (PIRLS) fait le même nombre de pas à chaque évaluation. Les nombres de "
        "« evaluations » que rapporte la composante <code>convergence</code> de la 3.0.0 comptent une évaluation "
        "de moins : l'ajustement final, au λ retenu, n'y entre pas. L'écart de temps vient donc entièrement du coût "
        "de chaque résolution.</p>")

    # cost of one solve
    lignes = []
    nom = {"fit_pen_reg": "résolution complète", "cholesky": "dont factorisation de Cholesky (LAPACK)",
           "test_singularite": "dont test de pivot (3.0.0)", "inverse_selective": "inverse sélective (une fois par ajustement final)"}
    for c, cadre, lib in [("mort1d", "ml", "portfolio_mort, vraisemblance"), ("ltc2d", "ml", "portfolio_LTC, vraisemblance")]:
        for e in ("fit_pen_reg", "cholesky", "test_singularite", "inverse_selective"):
            x2, x3 = cout("2.0.0", c, cadre, e), cout("3.0.0", c, cadre, e)
            if x3 is None:
                continue
            lignes.append([lib, nom[e], temps(x2), temps(x3),
                           ("+" if x3 >= x2 else "−") + temps(abs(x3 - x2)) if x2 else "—"])
    r_m = et.get(("3.0.0", "mort1d", "ml", "fit_pen_reg")); r_l = et.get(("3.0.0", "ltc2d", "ml", "fit_pen_reg"))
    corps.append(L.bandeau_tableau(
        "Coût d'une résolution au λ retenu, médiane bench::mark",
        L.tableau(["système", "étape", "2.0.0", "3.0.0", "écart"], lignes, numeriques=[2, 3, 4])))
    d1 = delta("mort1d", "ml")
    test = cout("3.0.0", "mort1d", "ml", "test_singularite")
    corps.append(
        "<p>Une résolution de la 3.0.0 enchaîne trois contrôles ajoutés en 3.0.0 pour refuser "
        "un système numériquement singulier au lieu de rendre en silence un résultat faux : la finitude du "
        "système et de son facteur de Cholesky, l'interception d'un échec de LAPACK (<code>tryCatch</code>), et le "
        "test de pivot. Ce dernier commence par une borne gratuite (poids sur diagonale) et ne calcule l'inverse "
        "sélective que si elle passe sous le seuil, ce qui n'arrive sur aucun de ces exemples (borne de %s sur "
        "portfolio_mort et %s sur portfolio_LTC, pour un seuil de %s et %s). Le test de pivot coûte %s ; le reste de "
        "l'écart, environ %s, est par différence l'enrobage de la factorisation. Ces contrôles coûtent le même "
        "ordre de temps quelle que soit la taille du système : ils doublent presque une résolution de 45 âges "
        "(%s contre %s), et se perdent dans la dispersion d'une résolution de 450 cellules (%s).</p>"
        % (("%.1e" % float(r_m["borne_gratuite"])).replace(".", ",").replace("e-0", "e−").replace("e-", "e−"),
           ("%.1e" % float(r_l["borne_gratuite"])).replace(".", ",").replace("e-0", "e−").replace("e-", "e−"),
           ("%.0e" % float(r_m["seuil"])).replace("e-", "e−"), ("%.0e" % float(r_l["seuil"])).replace("e-", "e−"),
           temps(test), temps(d1 - test), temps(cout("3.0.0", "mort1d", "ml", "fit_pen_reg")),
           temps(cout("2.0.0", "mort1d", "ml", "fit_pen_reg")), temps(cout("2.0.0", "ltc2d", "ml", "fit_pen_reg"))))

    # how much of each gap the controls explain
    lignes = []
    for c, k in lents:
        a3 = cpt.get(("3.0.0", c, k))
        cadre = "reg" if k.startswith("r") else "ml"
        d = delta(c, cadre)
        gap = t("3.0.0", c, k) - t("2.0.0", c, k)
        if k in ("pred", "rpred") or not a3 or d is None:
            expl, part = "—", "autre algorithme"
        else:
            expl, part = temps(a3[1] * d), L.nombre(100 * a3[1] * d / gap, 0, "%")
        lignes.append([CAS[c][0], TACHES[k], temps(t("2.0.0", c, k)), temps(t("3.0.0", c, k)), temps(gap),
                       str(a3[1]) if a3 else "—", expl, part])
    corps.append(L.bandeau_tableau(
        "Tâches où la 3.0.0 est plus lente : part de l'écart qu'expliquent les contrôles",
        L.tableau(["exemple", "tâche", "2.0.0", "3.0.0", "écart", "résolutions",
                   "résolutions × surcoût d'une résolution", "part expliquée"], lignes, numeriques=range(2, 8))))
    dl = delta("ltc2d", "ml")
    i2, i3 = cout("2.0.0", "ltc2d", "ml", "inverse_selective"), cout("3.0.0", "ltc2d", "ml", "inverse_selective")
    corps.append(
        "<p>Sur portfolio_mort, le surcoût par résolution multiplié par le nombre de résolutions explique l'essentiel "
        "de l'écart des sélections REML, BIC et GCV et de l'ajustement à λ fixé ; une part au-delà de 100 %% reste "
        "dans l'incertitude du surcoût mesuré. Le reste, de 7 à 13 µs par évaluation du critère, tient aux ajouts de la 3.0.0 autour de chaque évaluation (interception des systèmes "
        "refusés, suivi de la convergence) ; il n'est pas chronométré séparément. La sélection par AIC fait "
        "exception : les contrôles n'expliquent qu'un gros tiers de son écart ; son profil place le reste dans les "
        "résolutions elles-mêmes, sans le localiser plus finement (non vérifié). Sur portfolio_LTC, la sélection "
        "REML en vraisemblance paie environ %s par résolution, mais l'inverse sélective qui donne les erreurs types "
        "finales est %s plus rapide (%s contre %s par appel) : le solde reste un écart de quelques pour cent. En "
        "régression, le gain l'emporte.</p>"
        % (temps(dl), ratio(i2, i3), temps(i3), temps(i2)))

    pw = prof.get(("3.0.0", "mort1d", "pred"), {})
    corps.append(
        "<p><b>Extrapolation 1D.</b> <code>predict()</code> sur portfolio_mort passe de %s à %s. La 3.0.0 ne résout "
        "plus le système étendu : elle prolonge l'ajustement depuis chaque bord par la marche aléatoire d'ordre q, "
        "valeurs et variances, ce qui corrige les extrapolations longues de la 2.0.0, fausses de 98 %% sur les "
        "valeurs à 1&nbsp;000 positions avec q = 3. Le profil répartit le temps entre la marche (%s), l'état au "
        "bord, qui refactorise le système retourné pour le bord gauche (%s), et la construction de la grille de "
        "prédiction (%s, dont le tri des positions) : du code R à petits pas, sans calcul lourd. L'extrapolation en "
        "régression (%s contre %s) cumule ce changement et le surcoût d'une résolution. En 2D, "
        "<code>predict()</code> de la 3.0.0 reste %s plus rapide sur portfolio_LTC.</p>"
        % (temps(t("2.0.0", "mort1d", "pred")), temps(t("3.0.0", "mort1d", "pred")),
           L.nombre(pw.get("extrapolate_walk", 0), 0, "%"), L.nombre(pw.get("boundary_state_1d", 0), 0, "%"),
           L.nombre(pw.get("get_pred_grid", 0), 0, "%"),
           temps(t("3.0.0", "mort1d", "rpred")), temps(t("2.0.0", "mort1d", "rpred")),
           ratio(t("2.0.0", "ltc2d", "pred"), t("3.0.0", "ltc2d", "pred"))))
    corps.append(L.callout(
        "note", "Faire ces contrôles dans le C++ de la factorisation (un code retour au lieu d'une erreur R "
        "interceptée, la borne gratuite calculée dans la même boucle) supprimerait l'essentiel du surcoût d'une "
        "résolution : de l'ordre de −0,5 ms (environ −12 %) sur une sélection REML de portfolio_mort, rien de "
        "visible en 2D. C'est une estimation, sans essai. Elle toucherait le code soumis au CRAN (R/ et src/) pour "
        "un gain de quelques dixièmes de milliseconde : elle n'est pas faite.",
        titre="Une correction possible, non faite", court=True))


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
    ap.add_argument("--precis")
    ap.add_argument("--provisoire", action="store_true")
    a = ap.parse_args()
    P = fusion(a.principal)
    agr, echecs, prec, calib, meta, essais = P["agr"], P["echecs"], P["prec"], P["calib"], P["meta"], P["essais"]
    Q = lire_precis(a.precis) if a.precis else None
    ancien = {k: dict(v) for k, v in agr.items()}
    if Q:
        for k, e in Q["agr"].items():
            agr[k] = dict(agr.get(k, {}), **e)
            echecs.pop(k, None)
    S = lire(a.secondaire) if a.secondaire else None
    tours = [int(r["tour"]) for r in essais]
    n_tours = max(tours)
    libre = min(int(r["memlibre_mo"]) for r in essais if r["tour"] != "0")
    corps = []
    statut = ("provisoires, mesurés pendant que d'autres calculs occupaient la machine") if a.provisoire \
        else "mesurés sur machine réservée (au moins %s de mémoire libre)" % L.nombre(libre, 0, "Mo")
    dates = sorted({r["debut"][:10] for r in essais} | ({r["debut"][:10] for r in Q["rows"]} if Q else set()))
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
        "versions d'une même tâche passent l'une après l'autre, dans un ordre qui tourne d'un tour à l'autre. Plus "
        "un calcul est court, plus son temps est sensible aux aléas de la machine (interruptions du système, "
        "ramasse-miettes de R, état des caches) : il est donc répété d'autant plus. Deux protocoles, selon la durée "
        "d'un appel.</p>")
    if Q:
        gc = sum(e["gc"] * e["itr"] for e in Q["agr"].values()) / sum(e["itr"] for e in Q["agr"].values())
        corps.append(L.tableau(
            ["durée d'un appel", "outil", "répétitions par tour", "tours", "temps publié"],
            [["moins de 1 ms", "<code>bench::mark</code>", "au moins 10 000, et au moins 1 s", "3",
              "médiane (quartiles des répétitions)"],
             ["1 à 10 ms", "<code>bench::mark</code>", "au moins 1 000, et au moins 1 s", "3", "idem"],
             ["10 à 100 ms", "<code>bench::mark</code>", "au moins 200, et au moins 1 s", "3", "idem"],
             ["0,1 à 1 s", "<code>bench::mark</code>", "au moins 30", "3", "idem"],
             ["plus de 1 s", "horloge de R autour de chaque appel", "3 à 7 sous 20 s, 2 sous 2 min, 1 au-delà",
              "3 ; 1 pour la 1.1.2 et le témoin sur la mortalité des femmes en France",
              "médiane des tours (plus court et plus long des tours)"]]))
        corps.append(
            "<p><b>Sous la seconde</b>, un premier appel donne le résultat contrôlé, puis un échauffement d'au moins "
            "trois appels et 0,5 s, puis <code>bench::mark</code> (paquet bench %s), qui chronomètre chaque répétition "
            "avec l'horloge haute résolution du système. Toutes les répétitions sont gardées, y compris celles où le "
            "ramasse-miettes de R s'est déclenché (%s des répétitions en moyenne) : il fait partie du coût que paie "
            "l'utilisateur. Le temps publié est la médiane, sur les trois tours, des médianes de chaque tour ; entre "
            "parenthèses, les quartiles des répétitions, qui disent la dispersion d'un appel à l'autre. L'écart "
            "entre tours (processus distincts) reste en général sous 5 %%.</p>"
            % (Q["rows"][0].get("bench", "?"), L.nombre(100 * gc, 0, "%")))
        att = [r for r in Q["calib"] if r["essai"] == "attente"]
        vide = next(r for r in Q["calib"] if r["essai"] == "vide")
        bou = next(r for r in Q["calib"] if r["essai"] == "calcul_vs_boucle")
        corps.append(
            "<p><b>Calibration de l'instrument</b>, sur la machine réservée, juste avant les mesures : une attente "
            "active réglée sur une autre horloge (celle de <code>Sys.time()</code>) de %s est retrouvée par "
            "<code>bench::mark</code> à %s près, l'excédent étant le coût d'un tour de la boucle d'attente ; un appel "
            "vide coûte %s. Un calcul fixe sans allocation de %s, chronométré d'une part en moyenne par "
            "<code>bench::mark</code>, d'autre part par une boucle d'appels autour de l'horloge de R, donne un écart de "
            "%s, non expliqué ; il touche de la même façon toutes les versions, mesurées avec le même instrument.</p>"
            % (", ".join(temps(float(r["cible_s"])) for r in att),
               ", ".join(L.nombre(100 * float(r["ecart_rel"]), 2 if abs(float(r["ecart_rel"])) < 0.01 else 1, "%")
                         for r in att),
               temps(float(vide["t_med"])), temps(float(bou["cible_s"])),
               L.nombre(100 * float(bou["ecart_rel"]), 0, "%").replace("-", "−")))
    corps.append(
        "<p><b>Au-dessus de la seconde</b>, l'appel est chronométré par l'horloge de R, répété selon sa durée, et le "
        "temps publié est la médiane des tours. <b>Mémoire</b> : pic de la mémoire engagée par le processus R "
        "pendant la tâche, lu par Windows, moins la mémoire en usage juste avant ; il compte les allocations de "
        "R, du C++ et de la BLAS, ce que <code>gc()</code> ne voit pas. Calibration : une allocation connue de "
        "1&nbsp;000&nbsp;Mo est lue %s.</p>" % cal)
    corps.append(
        "<p>R %s avec la BLAS et la LAPACK de référence (BLAS de %s Mo), celles d'un R installé depuis le CRAN "
        "sous Windows, sur machine réservée.</p>"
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
        if c == "hmd2d" and ("1.1.2", c, "pred") not in agr:
            x_ref, x_ob = g(agr, "1.1.2", c, "sel", "t"), g(S["agr"], "1.1.2", c, "sel", "t") if S else None
            corps.append(L.callout(
                "note", "La 1.1.2 n'est pas mesurée ici en extrapolation : en plein rang, ce sont des calculs denses "
                "de 1 à 2 Go et de plusieurs minutes, laissés de côté pour borner le temps machine du banc.%s Leurs "
                "temps avec OpenBLAS figurent en annexe." % (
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
            lignes.append([TACHES[t], temps_plage(agr.get(("RA", c, t))), temps_plage(agr.get(("3.0.0", c, t))),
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

    if Q and Q["decomp"]:
        section_ralentissements(sec, corps, agr, ancien, Q["decomp"])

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
    m6 = re.search(r"fixed smoothing parameters is about (\d+(?:\.\d+)?) times", " ".join(phrases_news()))
    f2, f3 = g(agr, "2.0.0", big, "fix", "t"), g(agr, "3.0.0", big, "fix", "t")
    if m6 and f2 and f3 and abs(f2 / f3 - float(m6.group(1))) >= 0.5:
        corps.append(L.callout(
            "ecart", "La phrase « a fit at fixed smoothing parameters is about %s times faster » ne correspond plus à "
            "la mesure : l'ajustement à λ fixé de la 3.0.0, désormais mesuré précisément, prend %s, soit un rapport de "
            "%s à la 2.0.0. La phrase est à revoir avant la soumission." % (m6.group(1), temps(f3), ratio(f2, f3)),
            titre="NEWS.md à revoir", court=True))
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
