"""Driver of the precise timing of the sub-second trials (un_essai_precis.R, bench::mark).

The cells are those of a reference run (essais.tsv of banc.py) whose median time is under one second ;
each is timed in a fresh R process, --tours times, alternating the versions within a round and their
order from one round to the next, as banc.py does. The lambdas are re-selected first by WH 3.0.0
(tache=prep of un_essai.R), as in banc.py. Launch on a reserved machine (gate-lock-r, heavy.sh --reserver),
from the package root :

    python dev/bench-versions/banc_precis.py --etiquette <label> --reference ref-final-2026-11-30 \
        --tours 3 --rscript <Rscript of the reference BLAS R> --lib <root of the private libraries> \
        --hmd <HMD France folder> --travail <scratch folder>

Writes dev/bench-versions/resultats/<label>/precis.tsv (one line per trial) and prep.tsv.
"""
import argparse
import csv
import datetime as dt
import os
import statistics
import subprocess
import sys

ICI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ICI)
import banc  # noqa: E402

ORDRE_CAS = ["mort1d", "ltc2d", "hmd2d"]
ORDRE_TACHES = ["sel", "fix", "pred", "rsel", "rfix", "rpred", "aic", "bic", "gcv"]
ORDRE_V = ["1.1.2", "2.0.0", "3.0.0", "RA"]
CHAMPS = ["tour", "debut", "statut", "version", "cas", "tache", "n_itr", "n_gc", "t_p05", "t_q1", "t_med", "t_q3",
          "t_p95", "t_min", "t_moy", "t_med_sans_gc", "t_1", "t_w", "n_min", "lambda", "memlibre_mo",
          "duree_processus_s", "R", "rblas_mo", "rhome", "bench", "erreur"]


def cellules(reference, seuil=1.0):
    """(version, case, task) of the reference run whose median over its rounds is under seuil seconds."""
    t = {}
    with open(os.path.join(ICI, "resultats", reference, "essais.tsv"), encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["statut"] == "ok" and r["t_med"] and r["tache"] not in ("calib", "prep"):
                t.setdefault((r["version"], r["cas"], r["tache"]), []).append(float(r["t_med"]))
    return sorted((k for k, v in t.items() if statistics.median(v) < seuil),
                  key=lambda k: (ORDRE_CAS.index(k[1]), ORDRE_TACHES.index(k[2]), ORDRE_V.index(k[0])))


def essai(a, v, cas, tache, tour, sortie):
    cmd = [a.rscript, os.path.join(ICI, "un_essai_precis.R"), f"version={v}", f"cas={cas}", f"tache={tache}",
           f"lib={a.lib}", f"hmd={a.hmd}", f"temoin={os.path.join(a.travail, 'temoin')}",
           f"valeurs={os.path.join(a.travail, 'valeurs-' + a.etiquette)}", f"racine={os.getcwd()}"]
    libre = banc.memoire_libre_mo()
    t0 = dt.datetime.now()
    p = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    ligne = [l for l in p.stdout.splitlines() if l.startswith("RESULT ")]
    row = {"tour": tour, "debut": t0.strftime("%Y-%m-%d %H:%M:%S"), "memlibre_mo": libre,
           "duree_processus_s": round((dt.datetime.now() - t0).total_seconds(), 1)}
    if p.returncode == 0 and ligne:
        row["statut"] = "ok"
        row.update(dict(kv.split("=", 1) for kv in ligne[-1][7:].split(";")))
    else:
        row.update({"statut": "echec", "version": v, "cas": cas, "tache": tache,
                    "erreur": " | ".join((p.stderr or p.stdout).strip().splitlines()[-3:])[:300]})
    sortie.writerow(row)
    print(f"{row['debut']} tour {tour} {v:6} {cas:7} {tache:6} {row['statut']} n={row.get('n_itr', '')} "
          f"t_med={row.get('t_med', '')} [{row.get('t_q1', '')} ; {row.get('t_q3', '')}]", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--etiquette", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--tours", type=int, default=3)
    ap.add_argument("--rscript", required=True)
    ap.add_argument("--lib", required=True)
    ap.add_argument("--hmd", required=True)
    ap.add_argument("--travail", required=True)
    ap.add_argument("--cas", nargs="*", default=None)
    a = ap.parse_args()
    cel = [c for c in cellules(a.reference) if not a.cas or c[1] in a.cas]
    print(f"{len(cel)} cells under one second in {a.reference}", flush=True)
    banc.temoin(os.path.join(a.travail, "temoin"))
    os.makedirs(os.path.join(a.travail, "valeurs-" + a.etiquette), exist_ok=True)
    out = os.path.join(ICI, "resultats", a.etiquette)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "prep.tsv"), "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["tour", "debut", "statut", "version", "cas", "tache", "lambda_ml",
                                           "lambda_reg", "memlibre_mo", "duree_processus_s", "erreur"],
                           delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for cas in sorted({c[1] for c in cel}, key=ORDRE_CAS.index):
            banc.essai(a, "3.0.0", cas, "prep", 0, w)
            fh.flush()
    chemin = os.path.join(out, "precis.tsv")
    neuf = not os.path.exists(chemin)
    groupes = {}
    for v, cas, tache in cel:
        groupes.setdefault((cas, tache), []).append(v)
    with open(chemin, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=CHAMPS, delimiter="\t", extrasaction="ignore")
        if neuf:
            w.writeheader()
        for tour in range(1, a.tours + 1):
            for (cas, tache), vs in groupes.items():
                k = (tour - 1) % len(vs)
                for v in vs[k:] + vs[:k]:
                    essai(a, v, cas, tache, tour, w)
                    fh.flush()
    print("BANC PRECIS FINI", flush=True)


if __name__ == "__main__":
    main()
