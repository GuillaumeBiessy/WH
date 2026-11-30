"""Driver of the performance comparison WH 1.1.2 / 2.0.0 / 3.0.0 / ressources actuarielles.

Runs dev/bench-versions/un_essai.R once per (version, case, task), each in a fresh R process,
alternating the versions within a round and their order from one round to the next, and appends
one line per trial to <out>/essais.tsv. Launch under gate-lock-r (heavy.sh), from the package root:

    python dev/bench-versions/banc.py --etiquette <label> --tours 2 [--sans-lourds] \
        --rscript "C:/Program Files/R/R-4.6.2/bin/Rscript.exe" \
        --lib "C:/Users/<user>/R-prive/lib-wh-bench" \
        --hmd "C:/Etudes/LinkMath/import/import_HMD/data/France" --travail <scratch folder>

The private libraries <lib>/WH-<version> are installed by dev/bench-versions/installer.sh.
The witness scripts are downloaded into <travail>/temoin and checked against their MD5 ; neither
they nor the HMD data are versioned here (third-party material).
"""
import argparse
import csv
import ctypes
import datetime as dt
import hashlib
import os
import subprocess
import sys
import urllib.request

ICI = os.path.dirname(os.path.abspath(__file__))
URL = ("https://www.ressources-actuarielles.net/EXT/ISFA/fp-isfa.nsf/34a14c286dfb0903c1256ffd00502d73/"
       "041c5a177d963c7fc12573b5002387b4/$FILE/")
MD5 = {"WH_1.r": "5df7f86f28f1160b7b5cb9bd2136e85e", "WH_2.r": "7096713f0b6e759c9c6613e2b219a365"}
VERSIONS = ["1.1.2", "2.0.0", "3.0.0"]
CAS = ["mort1d", "ltc2d", "hmd2d"]  # hmdpetit : --cas hmdpetit, trials on a loaded machine only
TACHES = {c: ["sel", "fix", "pred", "rsel", "rfix", "rpred", "aic", "bic", "gcv"] for c in CAS + ["hmdpetit"]}
CRITERES = ("aic", "bic", "gcv")  # selections by these criteria : 2.0.0 and 3.0.0 only


def lourd(v, cas, tache):
    """Dense trials of several GB or minutes : kept for the run on an idle machine."""
    if v in ("1.1.2", "RA") and cas == "hmd2d" and tache in ("fix", "pred", "rfix", "rpred"):
        return True
    return False


def memoire_libre_mo():
    class M(ctypes.Structure):
        _fields_ = [("l", ctypes.c_ulong), ("load", ctypes.c_ulong)] + \
                   [(n, ctypes.c_ulonglong) for n in ("tot", "av", "a", "b", "c", "d", "e")]
    m = M()
    m.l = ctypes.sizeof(M)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
    return round(m.av / 1e6)


def temoin(dossier):
    os.makedirs(dossier, exist_ok=True)
    for f, h in MD5.items():
        p = os.path.join(dossier, f)
        if not os.path.exists(p):
            urllib.request.urlretrieve(URL + f, p)
        with open(p, "rb") as fh:
            got = hashlib.md5(fh.read()).hexdigest()
        if got != h:
            sys.exit(f"witness {f} changed on the site : md5 {got}, expected {h} ; review it before use")


def essai(a, v, cas, tache, tour, sortie):
    cmd = [a.rscript, os.path.join(ICI, "un_essai.R"), f"version={v}", f"cas={cas}", f"tache={tache}",
           f"lib={a.lib}", f"hmd={a.hmd}", f"temoin={os.path.join(a.travail, 'temoin')}",
           f"valeurs={os.path.join(a.travail, 'valeurs-' + a.etiquette)}", f"racine={os.getcwd()}"]
    libre = memoire_libre_mo()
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
    print(f"{row['debut']} tour {tour} {v:6} {cas:9} {tache:6} {row['statut']} "
          f"t_med={row.get('t_med', '')} pic+={(int(row.get('pic1', 0) or 0) - int(row.get('cur0', 0) or 0)) / 1e6:.0f}Mo",
          flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--etiquette", required=True)
    ap.add_argument("--tours", type=int, default=2)
    ap.add_argument("--sans-lourds", action="store_true")
    ap.add_argument("--seulement-lourds", action="store_true")
    ap.add_argument("--cas", nargs="*", default=CAS)
    ap.add_argument("--taches", nargs="*", default=None)
    ap.add_argument("--versions", nargs="*", default=None)
    ap.add_argument("--rscript", required=True)
    ap.add_argument("--lib", required=True)
    ap.add_argument("--hmd", required=True)
    ap.add_argument("--travail", required=True)
    a = ap.parse_args()
    temoin(os.path.join(a.travail, "temoin"))
    os.makedirs(os.path.join(a.travail, "valeurs-" + a.etiquette), exist_ok=True)
    out = os.path.join(ICI, "resultats", a.etiquette)
    os.makedirs(out, exist_ok=True)
    champs = ["tour", "debut", "statut", "version", "cas", "tache", "n_mes", "inner", "t_med", "t_min", "t_1",
              "pic0", "cur0", "pic1", "ws0", "ws1", "rheap_mb", "lambda", "n_val", "lambda_ml", "lambda_reg",
              "memlibre_mo", "duree_processus_s", "R", "rblas_mo", "rhome", "openblas_threads", "erreur"]
    chemin = os.path.join(out, "essais.tsv")
    neuf = not os.path.exists(chemin)
    with open(chemin, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=champs, delimiter="\t", extrasaction="ignore")
        if neuf:
            w.writeheader()
        essai(a, "RA", "aucun", "calib", 0, w)
        for cas in a.cas:
            essai(a, "3.0.0", cas, "prep", 0, w)
            fh.flush()
        for tour in range(1, a.tours + 1):
            for cas in a.cas:
                for tache in TACHES[cas]:
                    if a.taches and tache not in a.taches:
                        continue
                    if tache in CRITERES:
                        vs = ["2.0.0", "3.0.0"]
                    else:
                        vs = VERSIONS + (["RA"] if tache in ("rfix", "rpred") else [])
                    k = (tour - 1) % len(vs)
                    for v in vs[k:] + vs[:k]:
                        if a.versions and v not in a.versions:
                            continue
                        if a.sans_lourds and lourd(v, cas, tache):
                            continue
                        if a.seulement_lourds and not lourd(v, cas, tache):
                            continue
                        essai(a, v, cas, tache, tour, w)
                        fh.flush()
    subprocess.run([a.rscript, os.path.join(ICI, "precision.R"), os.path.join(a.travail, "valeurs-" + a.etiquette),
                    os.path.join(out, "precision.tsv")], check=True)
    print("BANC FINI", flush=True)


if __name__ == "__main__":
    main()
