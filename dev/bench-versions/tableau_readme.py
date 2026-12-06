"""Timing tables of the README performance section, read from the reference-BLAS runs.

Prints one Markdown table per example: four rows (regression / maximum likelihood, fixed
smoothing parameters / their selection, by REML in WH), four columns (ressources-actuarielles witness, 1.1.2,
2.0.0, 3.0.0). Each cell is the median over rounds of the per-trial median time (t_med).
Sources, in order of precedence: resultats/precis-2026-12-06/precis.tsv (bench::mark timings of the
sub-second trials, banc_precis.py, read as lire_precis of rendre_note.py does), then the essais.tsv of
resultats/ref-2026-12-06 (WH 1.1.2 on the HMD table), ref-final-2026-11-30 and ref-2026-11-30 (witness on
the HMD table, measured there only). No OpenBLAS run is ever read.

The witness has neither likelihood nor selection: its selection row is an estimate, the number of
fits of a BIC grid from 1e-4 to 1e8 by factors of 10 (13 in 1D, 13 x 13 in 2D) times its
measured fixed-lambda regression time. A cell measured on a single round is flagged with "¹".

    python dev/bench-versions/tableau_readme.py
"""
import csv
import os
import statistics
import sys

ICI = os.path.dirname(os.path.abspath(__file__))
PRECIS = "precis-2026-12-06"
SOURCES = ["ref-2026-12-06", "ref-final-2026-11-30", "ref-2026-11-30"]
SOURCE = {}
CAS = [("mort1d", "`portfolio_mort` (1D, 45 ages)", 13),
       ("ltc2d", "`portfolio_LTC` (2D, 30 ages x 15 durations, 450 cells)", 169),
       ("hmd2d", "HMD France, women (2D, 100 ages x 40 years, 4,000 cells)", 169)]
LIGNES = [("rfix", "Regression, fixed smoothing parameters"),
          ("rsel", "Regression, selection of the smoothing parameters"),
          ("fix", "Maximum likelihood, fixed smoothing parameters"),
          ("sel", "Maximum likelihood, selection of the smoothing parameters")]
COLONNES = [("RA", "ressources-actuarielles code"), ("1.1.2", "WH 1.1.2"),
            ("2.0.0", "WH 2.0.0"), ("3.0.0", "WH 3.0.0")]


def lire():
    """{(version, case, task): [t_med per round]}, first source that measures the key wins; the
    source of each key is kept in SOURCE."""
    mesures = {}
    for s, fichier in [(PRECIS, "precis.tsv")] + [(s, "essais.tsv") for s in SOURCES]:
        vus = {}
        with open(os.path.join(ICI, "resultats", s, fichier), encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["statut"] == "ok" and r["t_med"]:
                    vus.setdefault((r["version"], r["cas"], r["tache"]), []).append(float(r["t_med"]))
        for k, v in vus.items():
            if k not in mesures:
                mesures[k] = v
                SOURCE[k] = s
    return mesures


def fmt(t):
    if t < 0.001:
        return f"{t * 1e6:.0f} µs"
    if t < 0.01:
        return f"{t * 1000:.1f} ms"
    if t < 1:
        return f"{t * 1000:.0f} ms"
    if t < 100:
        return f"{t:.3g} s"
    if t < 3600:
        return f"{t / 60:.1f} min"
    return f"{t / 3600:.1f} h"


def cellule(mesures, v, cas, tache, grille):
    if v == "RA" and tache == "rsel":
        t = mesures.get((v, cas, "rfix"))
        if not t:
            return "—"
        return fmt(grille * statistics.median(t)) + "²"
    t = mesures.get((v, cas, tache))
    if not t:
        return "—"
    # the author's rule: a time under one second is only published from a precise (bench::mark) run
    if statistics.median(t) < 1 and SOURCE[(v, cas, tache)] != PRECIS:
        raise SystemExit(f"{v} {cas} {tache}: under 1 s but read from {SOURCE[(v, cas, tache)]}")
    return fmt(statistics.median(t)) + ("¹" if len(t) == 1 else "")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    mesures = lire()
    for cas, titre, grille in CAS:
        print(f"**{titre}**\n")
        print("| | " + " | ".join(n for _, n in COLONNES) + " |")
        print("|:--|" + "--:|" * len(COLONNES))
        for tache, nom in LIGNES:
            print(f"| {nom} | " + " | ".join(cellule(mesures, v, cas, tache, grille) for v, _ in COLONNES) + " |")
        print()


if __name__ == "__main__":
    main()
