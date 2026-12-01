"""
Figure 1 du rapport intermédiaire : cas à deux sources (images/fig_deux_sources_fusion).

Aucune méthode n'est relancée :
  - taux de réussite : sources estimées déjà enregistrées dans resultats/sources/deux_sources.jsonl ;
  - conditionnement κ : valeurs enregistrées lors du calcul d'origine (fichier
    results/sources/deux_sources.jsonl du commit e384cec, lu dans l'historique git).

Un tirage est réussi si les deux vraies sources sont retrouvées à moins de 0,1 (en haut) ou de 0,5
(en bas), après fusion des sources estimées à moins de 0,1. Bandes : IC 95 % (bootstrap).

    python figure_deux_sources.py          (depuis le dossier rapport v1)
"""

import json
import subprocess
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ICI = Path(__file__).resolve().parent
RACINE = ICI.parents[2]
sys.path.insert(0, str(RACINE))
from localisation.metrique import erreur  # noqa: E402

XS = [1, 3, 10, 30, 100, 300]
INDUSTRIEL = {1: 0.95, 3: 0.85, 10: 0.55, 30: 0.20, 100: 0.05}   # résultats annoncés (à 0,1 près)
SANS_BRUIT = (0.0, 0.0)          # (σ, I_c / S)
AVEC_BRUIT = (1e-3, 50.0)

# ---- réussites par tirage -------------------------------------------------------------
lignes = [json.loads(L) for L in open(RACINE / "resultats" / "sources" / "deux_sources.jsonl", encoding="utf-8")]


def reussite(r, seuil):
    z_est = np.array(r["z_est"] or np.zeros((0, 2)), float).reshape(-1, 2)
    return erreur(r["z_vrai"], r["I_vrai"], z_est, r["I_est"] or [], seuil=seuil)["detection"] == 1.0


def serie(methode, cadre, capteurs, seuil):
    """Taux de réussite et IC 95 % (bootstrap) pour chaque x."""
    rng = np.random.default_rng(0)
    y, lo, hi = [], [], []
    for x in XS:
        v = np.array([reussite(r, seuil) for r in lignes
                      if r["methode"] == methode and r["capteurs"] == capteurs and float(r["x"]) == x
                      and (r["sigma"], r["ic"]) == cadre], float)
        b = v[rng.integers(0, len(v), (2000, len(v)))].mean(1)
        y.append(v.mean()); lo.append(np.percentile(b, 2.5)); hi.append(np.percentile(b, 97.5))
    return np.array(y), np.array(lo), np.array(hi)


# ---- conditionnement κ (valeurs enregistrées à l'origine) ---------------------------------
brut = subprocess.run(["git", "-C", str(RACINE), "show", "e384cec:results/sources/deux_sources.jsonl"],
                      capture_output=True, check=True).stdout.decode("utf-8")
kappa = {x: [] for x in XS}
for L in brut.splitlines():
    r = json.loads(L)
    if r["cadre"] == "orano" and r["config"] == "cercle":
        kappa[int(r["x"])].append(r["kappa"])

# ---- figure ------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "legend.fontsize": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4",
                     "grid.linewidth": 0.6, "lines.linewidth": 1.8, "lines.markersize": 5,
                     "savefig.bbox": "tight"})
C = {"descente": "#e0a100", "gauss_newton": "#6a4fd6", "ml_bic": "#e2583e", "blasso": "#169f78", "prony": "#2a6fdb"}
M = {"descente": "D", "gauss_newton": "v", "ml_bic": "s", "blasso": "^", "prony": "o"}
NOM = {"descente": "Descente de gradient (N connu)", "gauss_newton": "Gauss–Newton (N connu, même départ)",
       "ml_bic": "ML + BIC", "blasso": "Frank–Wolfe glissant", "prony": "Prony"}


def courbe(a, m, cadre, capteurs, seuil):
    y, lo, hi = serie(m, cadre, capteurs, seuil)
    plein = capteurs == "cercle"
    a.fill_between(XS, lo, hi, color=C[m], alpha=0.15 if plein else 0.10, lw=0)
    a.plot(XS, y, "-" if plein else "--", marker=M[m], color=C[m], mfc=C[m] if plein else "white")


fig = plt.figure(figsize=(11, 6.2))
grille = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.05])
for ligne, (seuil, txt) in enumerate([(0.1, "0,1"), (0.5, "0,5")]):
    a = fig.add_subplot(grille[ligne, 0])
    for m in ["descente", "prony", "blasso", "ml_bic", "gauss_newton"]:     # Gauss–Newton en dernier : visible à 100 %
        courbe(a, m, SANS_BRUIT, "cercle", seuil)
    a.scatter(list(INDUSTRIEL), list(INDUSTRIEL.values()), marker="x", s=45, color="k", lw=2, zorder=5)
    a.set(title=f"({'ad'[ligne]}) Sans bruit, à {txt} près", ylabel="taux de réussite")
    b = fig.add_subplot(grille[ligne, 1], sharey=a)
    for m in ["descente", "ml_bic", "blasso"]:
        for cap in ["cercle", "grille"]:
            courbe(b, m, AVEC_BRUIT, cap, seuil)
    b.set(title=f"({'be'[ligne]}) Avec bruit, à {txt} près")
    for ax in (a, b):
        ax.set(xscale="log", ylim=(-0.03, 1.04))
        if ligne == 1:
            ax.set_xlabel("rapport d'intensité x = I₁ / I₂")

c = fig.add_subplot(grille[:, 2])
med = np.array([np.median(kappa[x]) for x in XS])
c.fill_between(XS, [np.percentile(kappa[x], 25) for x in XS], [np.percentile(kappa[x], 75) for x in XS],
               color=C["descente"], alpha=0.18, lw=0)
c.plot(XS, med, marker="D", color=C["descente"], label="κ médian (quartiles)")
xx = np.array([1, 300])
c.plot(xx, med[2] * (xx / 10) ** 2, "k--", lw=1, label="pente 2 : κ ∝ x²")
c.set(xscale="log", yscale="log", title="(c) Conditionnement à la solution\n(sans bruit)",
      xlabel="rapport d'intensité x", ylabel="κ = λ_max / λ_min")
c.legend(loc="upper left", frameon=False)

h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in ["descente", "gauss_newton", "ml_bic", "blasso", "prony"]]
h += [Line2D([], [], color="k", marker="x", ls="none", label="Industriel (à 0,1 près)"),
      Line2D([], [], color="gray", label="cercle (64 capteurs)"),
      Line2D([], [], color="gray", ls="--", label="cercle + grille (576 capteurs)")]
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.07))
fig.tight_layout()
fig.savefig(ICI / "images" / "fig_deux_sources_fusion.png", dpi=220)
fig.savefig(ICI / "images" / "fig_deux_sources_fusion.pdf")
print("images/fig_deux_sources_fusion écrite")
