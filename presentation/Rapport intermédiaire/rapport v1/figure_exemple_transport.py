"""
Figure d'introduction de la partie « Résultats évalués par transport optimal » : un tirage à N = 6
dans le cadre du projet (σ = 10⁻³, I_c = 50 S, tirage 21), le même que la figure d'exemple de la
partie précédente, avec la tolérance du score (cercles de rayon 2R = 1) et le score de chaque méthode.
Lit resultats/sources/comparaison.jsonl ; ne relance rien.

    python figure_exemple_transport.py          (depuis le dossier rapport v1)
    -> images/fig_ot_exemple.png
"""

import json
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
from localisation.metrique import fusion, transport  # noqa: E402

R = 0.5
CLE = {"N": 6, "sigma": 1e-3, "ic": 50.0, "tirage": 21}
C = {"prony": "#2a6fdb", "ml_bic": "#e2583e", "blasso": "#169f78"}
M = {"prony": "o", "ml_bic": "s", "blasso": "^"}
NOM = {"prony": "Prony", "ml_bic": "ML + BIC", "blasso": "Frank–Wolfe"}

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "legend.fontsize": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "tight"})


def charge(capteurs):
    rec = {}
    with open(RACINE / "resultats" / "sources" / "comparaison.jsonl", encoding="utf-8") as f:
        for L in f:
            r = json.loads(L)
            if r["capteurs"] == capteurs and all(np.isclose(r[k], v) for k, v in CLE.items()):
                rec[r["methode"]] = r                      # la dernière ligne d'une tâche l'emporte
    return rec


def virgule(v):
    return f"{v:.2f}".replace(".", ",")


fig, ax = plt.subplots(1, 2, figsize=(10, 5.8))
rayon = np.sqrt(125)
th = np.linspace(0, 2 * np.pi, 64, endpoint=False)
for a, cap, titre in [(ax[0], "cercle", "(a) Cercle seul (64 capteurs)"),
                      (ax[1], "grille", "(b) Cercle + grille (576 capteurs)")]:
    rec = charge(cap)
    zv, Iv = fusion(rec["ml_bic"]["z_vrai"], rec["ml_bic"]["I_vrai"])
    a.plot(5 + rayon * np.cos(th), 10 + rayon * np.sin(th), ".", color="#9a9a9a", ms=3, zorder=1)
    if cap == "grille":
        gx, gy = np.meshgrid(np.linspace(10 / 32, 10 - 10 / 32, 16), np.linspace(20 / 64, 20 - 20 / 64, 32))
        a.plot(gx, gy, ".", color="#c8c8c8", ms=1.5, zorder=1)
    a.plot([0, 10, 10, 0, 0], [0, 0, 20, 20, 0], "k", lw=1)
    a.plot(5, 10, "*", color="k", ms=11, zorder=3)
    for z, I in zip(zv, Iv):
        a.add_patch(plt.Circle(z, 2 * R, fill=False, ls=":", color="k", lw=0.9, zorder=2))
        a.plot(*z, "o", mfc="none", mec="k", ms=3 + 0.9 * np.sqrt(I), mew=1.4, zorder=2)
        a.annotate(f"{I:.0f}", z, zorder=6, xytext=(9, 7), textcoords="offset points", fontsize=7.5)
    bilan = []
    for m in ["ml_bic", "blasso", "prony"]:
        r = rec[m]
        ze = np.asarray(r["z_est"] or np.zeros((0, 2)), float).reshape(-1, 2)
        Ie = np.asarray(r["I_est"] or [], float)
        t = transport(r["z_vrai"], r["I_vrai"], ze, Ie, R)
        bilan.append(f"{NOM[m]} : {virgule(t['score'])}")
        a.scatter(ze[:, 0], ze[:, 1], marker=M[m], s=18 + 3 * np.clip(Ie, 0, None), color=C[m], alpha=0.85,
                  zorder=4, edgecolor="white", lw=0.5)
    a.set(title=titre, aspect="equal", xlim=(-6.5, 16.5), ylim=(-1.6, 21.6))
    a.text(0.5, -0.12, "score de transport :  " + "   ·   ".join(bilan), transform=a.transAxes,
           ha="center", fontsize=8.5)

h = [Line2D([], [], marker="o", mfc="none", mec="k", ls="", ms=8, label="vraie source (nombre : intensité)"),
     Line2D([], [], color="k", ls=":", label=f"tolérance du score (rayon 2R = {2 * R:g})"),
     Line2D([], [], marker="*", color="k", ls="", ms=10, label="source centrale"),
     Line2D([], [], marker=".", color="#9a9a9a", ls="", label="capteurs")] + \
    [Line2D([], [], marker=M[m], color=C[m], ls="", ms=7, label=NOM[m]) for m in ["ml_bic", "blasso", "prony"]]
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.1))
fig.tight_layout()
for ext in ("png",):
    fig.savefig(ICI / "images" / f"fig_ot_exemple.{ext}", dpi=220)
print("figure écrite :", ICI / "images" / "fig_ot_exemple.png")
