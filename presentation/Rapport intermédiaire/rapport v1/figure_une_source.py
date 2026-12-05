"""
Partie 4.2 « Deux sources » : une source inconnue (I = S = 100) à côté de la source centrale,
connue (position et intensité) et x fois plus intense (I_c = x S, x = 0 à 1000).
Bruit de Poisson (§ 3.1) : y_k = Φ_k + σ √Φ_k ε_k, σ = 0 (sans bruit), 0,01 (cadre du projet) ou 0,1 ; cercle seul ou
cercle + grille ; 100 tirages. Le score de transport (R = 0,5) ne porte que sur la source cherchée.

Calcul des reconstructions (depuis la racine du dépôt, ~20 min avec 3 processus) :
    python main_test.py --methodes descente gauss_newton ml_bic blasso prony --N 1 \
        --ic 0 1 10 30 50 100 300 1000 --sigma 0 0.01 0.1 --capteurs cercle grille --tirages 100 \
        --nom une_source_poisson --processus 3
    puis copie de resultats/tests/une_source_poisson/sources.jsonl vers
    resultats/sources/une_source_poisson.jsonl

Ce script (depuis le dossier rapport v1) :
    resultats/etudes/une_source/tirages.csv     score et décomposition de chaque reconstruction
    images/fig_ot_une_source.png                (a) sans bruit ; (b), (c) score selon x, σ = 0,01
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
SIGMA = 0.01
CHAMPS = ["score", "deplacement", "manque", "inutile", "distance"]
METH = ["descente", "gauss_newton", "prony", "blasso", "ml_bic"]
C = {"descente": "#e0a100", "gauss_newton": "#6a4fd6", "ml_bic": "#e2583e", "blasso": "#169f78", "prony": "#2a6fdb"}
M = {"descente": "D", "gauss_newton": "v", "ml_bic": "s", "blasso": "^", "prony": "o"}
NOM = {"descente": "Descente (industriel, N connu)", "gauss_newton": "Gauss–Newton (N connu)", "ml_bic": "ML + BIC",
       "blasso": "Frank–Wolfe", "prony": "Prony (cercle seul)"}
COURT = {"descente": "Descente", "gauss_newton": "Gauss–\nNewton", "ml_bic": "ML + BIC", "blasso": "Frank–\nWolfe",
         "prony": "Prony"}
RNG = np.random.default_rng(0)

# ---- scores ----------------------------------------------------------------------------------
derniere = {}
with open(RACINE / "resultats" / "sources" / "une_source_poisson.jsonl", encoding="utf-8") as f:
    for L in f:
        r = json.loads(L)
        derniere[(r["capteurs"], r["sigma"], r["ic"], r["tirage"], r["methode"])] = r
lignes = []
for r in derniere.values():
    t = transport(r["z_vrai"], r["I_vrai"], r["z_est"] or [], r["I_est"] or [], R)
    lignes.append({"capteurs": r["capteurs"], "sigma": r["sigma"], "x": r["ic"], "tirage": r["tirage"],
                   "methode": r["methode"], "statut": r["statut"], "temps": r.get("temps"),
                   "n_est": len(r["I_est"] or []), **{c: t[c] for c in CHAMPS}})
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


def moyenne_ic(v):
    v = np.asarray(v, float)
    b = v[RNG.integers(0, len(v), (1000, len(v)))].mean(1)
    return v.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)


fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.7), gridspec_kw={"width_ratios": [1, 1.25, 1.25]})

# (a) sans bruit : x ne joue aucun rôle (signal central retiré exactement) -> toutes valeurs de x
a = ax[0]
sb = d[d.sigma == 0]
larg = 0.38
for i, m in enumerate(METH):
    for j, (cap, hatch) in enumerate((("cercle", None), ("grille", "///"))):
        if m == "prony" and cap == "grille":
            continue
        moy, lo, hi = moyenne_ic(sb[(sb.methode == m) & (sb.capteurs == cap)]["score"])
        xpos = i + (j - 0.5) * larg
        a.bar(xpos, moy, larg * 0.9, color=C[m] if cap == "cercle" else "white", edgecolor=C[m], hatch=hatch, lw=1.2)
        a.errorbar(xpos, moy, [[moy - lo], [hi - moy]], color="k", lw=0.8, capsize=2)
a.axhline(1, color="k", lw=0.8, ls=":")
a.set_xticks(range(len(METH)), [COURT[m] for m in METH], fontsize=7.5)
a.set(title="(a) Sans bruit (tous x confondus)", ylabel="score de transport (moyenne)", ylim=(-0.04, 1.65))
a.grid(axis="x", visible=False)

XS = sorted(d[d.sigma == SIGMA].x.unique())
XPOS = list(range(len(XS)))
for a, cap, titre in [(ax[1], "cercle", f"(b) σ = {SIGMA:g}, cercle seul"),
                      (ax[2], "grille", f"(c) σ = {SIGMA:g}, cercle + grille")]:
    g0 = d[(d.sigma == SIGMA) & (d.capteurs == cap)]
    for m in METH:
        g = g0[g0.methode == m] if not (m == "prony" and cap == "grille") else d[(d.sigma == SIGMA) & (d.capteurs == "cercle") & (d.methode == m)]
        y = np.array([moyenne_ic(g[g.x == x]["score"]) for x in XS])
        ls = "-" if not (m == "prony" and cap == "grille") else ":"
        a.fill_between(XPOS, y[:, 1], y[:, 2], color=C[m], alpha=0.12, lw=0)
        a.plot(XPOS, y[:, 0], ls, marker=M[m], color=C[m])
    a.axhline(1, color="k", lw=0.8, ls=":")
    a.axvline(XS.index(50.0), color="gray", lw=0.8, ls="-.")
    a.set_xticks(XPOS, [f"{x:g}" for x in XS])
    a.set(title=titre, xlabel="x = I_c / I (source centrale / source cherchée)", ylim=(-0.04, 1.65))
h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in METH]
h += [Line2D([], [], color="k", lw=0.8, ls=":", label="ne rien annoncer (score 1)"),
      Line2D([], [], color="gray", lw=0.8, ls="-.", label="cadre du projet (x = 50)")]
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.16))
fig.text(0.155, -0.005, "plein : cercle seul   ·   hachuré : cercle + grille", ha="center", fontsize=7.5)
fig.tight_layout()
fig.savefig(ICI / "images" / "fig_ot_une_source.png", dpi=220)
plt.close(fig)

# ---- chiffres pour le texte ----------------------------------------------------------------
pd.set_option("display.width", 220)
print("\n== sans bruit (moyenne sur tous x) :")
print(sb.groupby(["capteurs", "methode"])[["score", "manque", "inutile", "deplacement", "distance"]].mean().round(3))
print("échec (score > 1) sans bruit :")
print(sb.assign(e=sb.score > 1).groupby(["capteurs", "methode"]).e.mean().round(2))
b = d[d.sigma == SIGMA]
for cle in ["score", "manque", "inutile", "distance", "n_est"]:
    print(f"\n== σ = {SIGMA} : {cle} (moyenne)")
    print(b.pivot_table(index=["capteurs", "methode"], columns="x", values=cle, aggfunc="mean").round(3))
print("\ntaux d'échec (score > 1) :")
print(b.assign(e=b.score > 1).pivot_table(index=["capteurs", "methode"], columns="x", values="e").round(2))
print("\ntemps moyen (s) :")
print(d.groupby(["capteurs", "methode"]).temps.mean().round(3))
