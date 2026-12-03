"""
TEST : moyenner plusieurs captures d'une même configuration fait-il disparaître le bruit ?

On fixe une configuration (sources + source centrale), et on laisse les capteurs mesurer
T fois. Chaque capture t a son propre bruit relatif indépendant :

    y_k^(t) = y_k^vrai (1 + σ ε_k^(t)),        ε_k^(t) ~ N(0, 1) i.i.d.

On moyenne les captures : ȳ_k = (1/T) Σ_t y_k^(t), dont l'écart type vaut σ |y_k^vrai| / √T.
On retire la source centrale (connue), puis on résout avec les méthodes du projet
(``localisation.methodes`` : blasso, ml_bic, prony ; écart type passé aux méthodes
σ |ȳ_k| / √T).

Cadre : σ = 10⁻³, source centrale I_c = 100 × S (100 fois la somme des sources cherchées),
N = 2, 4, 6, 10, capteurs cercle et grille, T = 1, 10, 100 captures, 50 tirages.
Les captures sont emboîtées : T = 10 utilise les 10 premières des 100 captures, T = 1 la première.
Toutes les méthodes voient exactement les mêmes sources et les mêmes captures.
Prony n'utilise que les 64 capteurs du cercle : il n'est lancé qu'avec « cercle ».

Détection mesurée à deux rayons de tolérance : 0,1 (celui du projet) et 0,5.

    python main_test_moyenne.py                                    (blasso, ml_bic, prony)
    python main_test_moyenne.py --methodes blasso --nom moyenne    (1re expérience, BLASSO seul)
    python main_test_moyenne.py --tirages 5 --N 4 --nom essai      (test rapide)

Sorties dans resultats/tests/<nom>/ (défaut « moyenne_comparaison ») :
    sources.jsonl   vraies sources et sources estimées de chaque tâche (pour recalculer
                    d'autres indicateurs sans relancer)
    tirages.csv     une ligne par tâche
    resume.csv      une ligne par (méthode, capteurs, N, T)
    figure.png      détection (0,1 et 0,5), N bien estimé et précision en fonction de T
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import csv  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402
from dataclasses import replace  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

from localisation import metrique  # noqa: E402
from localisation import probleme as P  # noqa: E402
from localisation.methodes import NOMS, lancer, nom_canonique  # noqa: E402

SIGMA = 1e-3
IC = 100.0               # I_c = IC × S
T_MAX = 100
SEUILS = (0.1, 0.5)      # rayons de tolérance de la détection
RESULTATS = Path(__file__).parent / "resultats" / "tests"
COULEURS = {"blasso": "#2a9d8f", "ml_bic": "#e76f51", "prony": "#264653",
            "descente": "#8d99ae", "gauss_newton": "#6a4fd6"}


def situation_moyennee(N: int, tirage: int, capteurs: str, T: int,
                       sigma: float = SIGMA, ic: float = IC) -> P.Situation:
    """Situation du projet où la mesure est la moyenne de T captures indépendantes."""
    base = P.situation(N, tirage, 0.0, ic, capteurs)          # mesures exactes (σ = 0)
    X = base.X
    yc = base.ic / ((X - P.CENTRE) ** 2).sum(1)
    y_vrai = P.champ(X, base.z, base.I) + yc
    # T_MAX captures, toujours les mêmes pour (N, tirage) : T plus petit = les T premières
    eps = P.rng_de(N, tirage, 3).standard_normal((T_MAX, P.N_CERCLE + P.GRILLE[0] * P.GRILLE[1]))
    eps = eps[:T, :len(X)]
    captures = y_vrai * (1 + sigma * eps)                      # (T, K)
    y_moy = captures.mean(0)
    s = np.maximum(sigma * np.abs(y_moy) / np.sqrt(T), 1e-12 * float(np.abs(y_moy).max()))
    return replace(base, m=y_moy - yc, s=s, y_brut=y_moy, sigma=sigma)


def tache(args):
    methode, N, tirage, capteurs, T = args
    sit = situation_moyennee(N, tirage, capteurs, T)
    r = lancer(methode, sit)
    ligne = {"methode": methode, "N": N, "tirage": tirage, "capteurs": capteurs, "T": T,
             "temps": r["temps"]}
    for seuil in SEUILS:
        e = metrique.erreur(sit.z, sit.I, r["z"], r["I"], seuil=seuil)
        suf = f"_{seuil:g}"
        ligne["detection" + suf] = e["detection"]
        ligne["precision" + suf] = e["d_det"]
    ligne.update({"E": e["E"], "masse_parasite": e["masse_parasite"],
                  "n_est": e["n_fusion"], "N_ok": int(e["n_fusion"] == e["N_fusion"])})
    sources = {"methode": methode, "N": N, "tirage": tirage, "capteurs": capteurs, "T": T,
               "z": sit.z.tolist(), "I": sit.I.tolist(),
               "z_est": r["z"].tolist(), "I_est": r["I"].tolist()}
    return ligne, sources


def resumer(lignes):
    groupes = {}
    for l in lignes:
        groupes.setdefault((l["methode"], l["capteurs"], l["N"], l["T"]), []).append(l)
    out = []
    for (meth, cap, N, T), ls in sorted(groupes.items()):
        moy = lambda c: float(np.nanmean([l[c] for l in ls])) if any(
            np.isfinite(l[c]) for l in ls) else float("nan")
        r = {"methode": meth, "capteurs": cap, "N": N, "T": T, "tirages": len(ls)}
        for seuil in SEUILS:
            r[f"detection_{seuil:g}"] = moy(f"detection_{seuil:g}")
            r[f"precision_{seuil:g}"] = moy(f"precision_{seuil:g}")
        r.update({"E_mediane": float(np.median([l["E"] for l in ls])),
                  "masse_parasite": moy("masse_parasite"), "N_bien_estime": moy("N_ok"),
                  "temps_median": float(np.median([l["temps"] for l in ls]))})
        out.append(r)
    return out


def ecrire_csv(chemin, lignes):
    with open(chemin, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(lignes[0]))
        w.writeheader()
        w.writerows(lignes)


def figure(resume, chemin, precision: bool = True):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    meths = list(dict.fromkeys(r["methode"] for r in resume))
    caps = sorted({r["capteurs"] for r in resume})
    Ns = sorted({r["N"] for r in resume})
    Ts = sorted({r["T"] for r in resume})
    indic = [("detection_0.5", "détection (à 0,5 près)", False),
             ("detection_0.1", "détection (à 0,1 près)", False),
             ("N_bien_estime", "N bien estimé", False)]
    if precision:
        indic.append(("precision_0.1", "précision (sources à 0,1 près)", True))
    styles = {"cercle": ("--", "o"), "grille": ("-", "s")}
    fig, ax = plt.subplots(len(indic), len(Ns), figsize=(3.6 * len(Ns), 2.9 * len(indic)),
                           squeeze=False, sharex=True)
    for i, (cle, titre, log) in enumerate(indic):
        for j, N in enumerate(Ns):
            a = ax[i, j]
            for meth in meths:
                for cap in caps:
                    pts = [(r["T"], r[cle]) for r in resume
                           if r["methode"] == meth and r["capteurs"] == cap and r["N"] == N]
                    if not pts:
                        continue
                    T, v = zip(*sorted(pts))
                    ls, mk = styles.get(cap, ("-", "o"))
                    a.plot(T, v, ls, marker=mk, color=COULEURS.get(meth),
                           label=f"{NOMS.get(meth, meth)} — {cap}")
            a.set_xscale("log")
            a.set_xticks(Ts, [str(t) for t in Ts])
            if log:
                a.set_yscale("log")
            else:
                a.set_ylim(-0.03, 1.03)
            a.grid(alpha=0.3)
            if i == 0:
                a.set_title(f"N = {N}")
            if j == 0:
                a.set_ylabel(titre)
            if i == len(indic) - 1:
                a.set_xlabel("T (captures moyennées)")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=min(len(l), 5), fontsize=9)
    fig.suptitle(f"Moyenne de T captures (σ = {SIGMA:g}, I_c = {IC:g} S)", fontsize=12)
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    fig.savefig(chemin, dpi=150)


def main():
    pa = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    pa.add_argument("--methodes", nargs="+", default=["blasso", "ml_bic", "prony"])
    pa.add_argument("--N", type=int, nargs="+", default=[2, 4, 6, 10])
    pa.add_argument("--capteurs", nargs="+", default=["cercle", "grille"])
    pa.add_argument("--T", type=int, nargs="+", default=[1, 10, 100])
    pa.add_argument("--tirages", type=int, default=50)
    pa.add_argument("--nom", default="moyenne_comparaison")
    pa.add_argument("--processus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = pa.parse_args()
    if max(a.T) > T_MAX:
        raise SystemExit(f"T ≤ {T_MAX}")
    meths = [nom_canonique(m) for m in a.methodes]

    taches = [(m, N, t, c, T) for m in meths for c in a.capteurs
              if not (m == "prony" and c != "cercle")          # Prony : cercle seulement
              for N in a.N for t in range(a.tirages) for T in a.T]
    print(f"{len(taches)} reconstructions à lancer sur {a.processus} processus...")
    t0 = time.perf_counter()
    with ProcessPoolExecutor(a.processus) as ex:
        res = list(ex.map(tache, taches, chunksize=2))
    print(f"terminé en {time.perf_counter() - t0:.0f} s")
    lignes = [r[0] for r in res]

    dossier = RESULTATS / a.nom
    dossier.mkdir(parents=True, exist_ok=True)
    with open(dossier / "sources.jsonl", "w", encoding="utf-8") as f:
        for _, s in res:
            f.write(json.dumps(s) + "\n")
    ecrire_csv(dossier / "tirages.csv", lignes)
    resume = resumer(lignes)
    ecrire_csv(dossier / "resume.csv", resume)
    figure(resume, dossier / "figure.png")

    print(f"\n{'méthode':8} {'capteurs':8} {'N':>3} {'T':>4} | {'dét 0,5':>7} {'dét 0,1':>7} "
          f"{'précision':>9} {'N ok':>5} {'temps':>6}")
    for r in resume:
        print(f"{r['methode']:8} {r['capteurs']:8} {r['N']:3d} {r['T']:4d} | "
              f"{r['detection_0.5']:7.2f} {r['detection_0.1']:7.2f} {r['precision_0.1']:9.4f} "
              f"{r['N_bien_estime']:5.2f} {r['temps_median']:6.2f}")
    print(f"\nrésultats : {dossier}")


if __name__ == "__main__":
    main()
