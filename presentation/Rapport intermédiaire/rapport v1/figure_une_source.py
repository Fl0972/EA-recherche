"""
Partie « Une source faible à côté de la source centrale » (résultats évalués par transport optimal).

Une seule source cherchée (intensité S = 100) et la source centrale connue, x fois plus intense
(I_c = x S, x = 0 à 1000), bruit σ = 10⁻³, cercle seul ou cercle + grille, 100 tirages.
Le score de transport (R = 0,5) ne porte que sur la source cherchée : la source centrale, connue et
retirée des mesures, n'y entre pas.

Calcul des reconstructions (depuis la racine du dépôt, ~7 min) :
    python main_test.py --methodes descente gauss_newton ml_bic blasso prony --N 1 \
        --ic 0 1 10 30 50 100 300 1000 --sigma 1e-3 --capteurs cercle grille --tirages 100 --nom une_source
    puis copie de resultats/tests/une_source/sources.jsonl vers resultats/sources/une_source.jsonl

Ce script (depuis le dossier rapport v1) :
    resultats/etudes/une_source/tirages.csv     score et décomposition de chaque reconstruction
    images/fig_ot_une_source.png                score et part manquée selon x
"""

import csv
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ICI = Path(__file__).resolve().parent
RACINE = ICI.parents[2]
sys.path.insert(0, str(RACINE))
from localisation.metrique import transport  # noqa: E402

R = 0.5
CHAMPS = ["score", "deplacement", "manque", "inutile", "distance"]
METH = ["descente", "gauss_newton", "prony", "blasso", "ml_bic"]
C = {"descente": "#e0a100", "gauss_newton": "#6a4fd6", "ml_bic": "#e2583e", "blasso": "#169f78", "prony": "#2a6fdb"}
M = {"descente": "D", "gauss_newton": "v", "ml_bic": "s", "blasso": "^", "prony": "o"}
NOM = {"descente": "Descente (industriel, N connu)", "gauss_newton": "Gauss–Newton (N connu)", "ml_bic": "ML + BIC",
       "blasso": "Frank–Wolfe", "prony": "Prony"}
RNG = np.random.default_rng(0)

# ---- scores ----------------------------------------------------------------------------------
derniere = {}
with open(RACINE / "resultats" / "sources" / "une_source.jsonl", encoding="utf-8") as f:
    for L in f:
        r = json.loads(L)
        derniere[(r["capteurs"], r["ic"], r["tirage"], r["methode"])] = r
lignes = []
for r in derniere.values():
    t = transport(r["z_vrai"], r["I_vrai"], r["z_est"] or [], r["I_est"] or [], R)
    lignes.append({"capteurs": r["capteurs"], "x": r["ic"], "tirage": r["tirage"], "methode": r["methode"],
                   "statut": r["statut"], **{c: t[c] for c in CHAMPS}})
dossier = RACINE / "resultats" / "etudes" / "une_source"
dossier.mkdir(parents=True, exist_ok=True)
with open(dossier / "tirages.csv", "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, list(lignes[0]))
    w.writeheader()
    w.writerows(lignes)
d = pd.DataFrame(lignes)

# ---- figure ----------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9.5, "legend.fontsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4",
                     "grid.linewidth": 0.6, "lines.linewidth": 1.8, "lines.markersize": 4.5,
                     "savefig.bbox": "tight"})
XS = sorted(d.x.unique())
XPOS = list(range(len(XS)))


def moyenne_ic(v):
    v = np.asarray(v, float)
    b = v[RNG.integers(0, len(v), (1000, len(v)))].mean(1)
    return v.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)


fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
for a, cap, cle, titre in [(ax[0], "cercle", "score", "(a) Score, cercle seul"),
                           (ax[1], "grille", "score", "(b) Score, cercle + grille"),
                           (ax[2], "cercle", "manque", "(c) Part de la source manquée, cercle seul")]:
    for m in METH:
        g = d[(d.methode == m) & (d.capteurs == cap)]
        y = np.array([moyenne_ic(g[g.x == x][cle]) for x in XS])
        a.fill_between(XPOS, y[:, 1], y[:, 2], color=C[m], alpha=0.12, lw=0)
        a.plot(XPOS, y[:, 0], "-", marker=M[m], color=C[m])
    a.axhline(1, color="k", lw=0.8, ls=":")
    a.axvline(XS.index(50.0), color="gray", lw=0.8, ls="-.")
    a.set_xticks(XPOS, [f"{x:g}" for x in XS])
    a.set(title=titre, xlabel="x = I_c / I (source centrale / source cherchée)", ylim=(-0.04, 1.65))
ax[0].set_ylabel("moyenne sur 100 tirages")
h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in METH]
h += [Line2D([], [], color="k", lw=0.8, ls=":", label="ne rien annoncer (score 1)"),
      Line2D([], [], color="gray", lw=0.8, ls="-.", label="cadre du projet (x = 50)")]
fig.legend(handles=h, loc="lower center", ncol=7, frameon=False, bbox_to_anchor=(0.5, -0.12))
fig.tight_layout()
fig.savefig(ICI / "images" / "fig_ot_une_source.png", dpi=220)
plt.close(fig)

# ---- chiffres pour le texte ----------------------------------------------------------------
pd.set_option("display.width", 200)
for cle in ["score", "manque", "inutile", "distance"]:
    print(f"\n== {cle} (moyenne)")
    print(d.pivot_table(index=["capteurs", "methode"], columns="x", values=cle, aggfunc="mean").round(3))
print("\ntaux d'échec (score > 1) :")
print(d.assign(e=d.score > 1).pivot_table(index=["capteurs", "methode"], columns="x", values="e").round(2))
