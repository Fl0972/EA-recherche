"""
Figure de la section « Méthodes de mesure » : comment lire le score de transport (tolérance τ = 0,5, « R » dans le code).
Trois reconstructions de ML + BIC dans le cadre du projet (σ = 10⁻³, I_c = 50 S) :
    (a) bonne         N = 10, cercle + grille   (tirage 85, lu dans resultats/sources/comparaison.jsonl)
    (b) intermédiaire N = 5,  cercle seul       (tirage 4, ML + BIC relancé : N = 5 n'est pas enregistré)
    (c) mauvaise      N = 10, cercle seul       (tirage 85, mêmes sources que (a))
Les traits relient l'intensité appariée par le plan de transport ; sous chaque panneau, le score
et sa décomposition.

    python figure_lecture_score.py          (depuis le dossier rapport v1)
    -> images/fig_lecture_score.png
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
from localisation import ml_bic  # noqa: E402
from localisation import probleme as P  # noqa: E402
from localisation.metrique import transport  # noqa: E402

R = 0.5
ROUGE = "#e2583e"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "legend.fontsize": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "tight"})


def enregistre(N, tirage, capteurs):
    """Vraies sources et sources estimées par ML + BIC, lues dans comparaison.jsonl."""
    r = None
    with open(RACINE / "resultats" / "sources" / "comparaison.jsonl", encoding="utf-8") as f:
        for L in f:
            d = json.loads(L)
            if (d["methode"] == "ml_bic" and d["capteurs"] == capteurs and d["N"] == N and d["tirage"] == tirage
                    and np.isclose(d["sigma"], 1e-3) and np.isclose(d["ic"], 50.0)):
                r = d                                        # la dernière ligne d'une tâche l'emporte
    return r["z_vrai"], r["I_vrai"], r["z_est"], r["I_est"]


def relance(N, tirage, capteurs):
    s = P.situation(N, tirage, 1e-3, 50.0, capteurs)
    r = ml_bic.estimer(s)
    return s.z, s.I, r["z"], r["I"]


def pct(v):
    return f"{100 * v:.0f} %"


def virgule(v, n=2):
    return f"{v:.{n}f}".replace(".", ",")


cas = [("(a) Bon : N = 10, cercle + grille", "grille", enregistre(10, 85, "grille")),
       ("(b) Intermédiaire : N = 5, cercle seul", "cercle", relance(5, 4, "cercle")),
       ("(c) Mauvais : N = 10, cercle seul", "cercle", enregistre(10, 85, "cercle"))]

fig, ax = plt.subplots(1, 3, figsize=(14, 6.4))
rayon = np.sqrt(125)
th = np.linspace(0, 2 * np.pi, 64, endpoint=False)
for a, (titre, cap, (zv, Iv, ze, Ie)) in zip(ax, cas):
    zv, Iv = np.asarray(zv, float).reshape(-1, 2), np.asarray(Iv, float)
    ze, Ie = np.asarray(ze, float).reshape(-1, 2), np.clip(np.asarray(Ie, float), 0, None)
    t = transport(zv, Iv, ze, Ie, R)
    g = t["plan"]
    a.plot(5 + rayon * np.cos(th), 10 + rayon * np.sin(th), ".", color="#9a9a9a", ms=3, zorder=1)
    if cap == "grille":
        gx, gy = np.meshgrid(np.linspace(10 / 32, 10 - 10 / 32, 16), np.linspace(20 / 64, 20 - 20 / 64, 32))
        a.plot(gx, gy, ".", color="#d0d0d0", ms=1.5, zorder=1)
    a.plot([0, 10, 10, 0, 0], [0, 0, 20, 20, 0], "k", lw=1)
    a.plot(5, 10, "*", color="k", ms=11, zorder=3)
    # vraies sources : cercle plein si entièrement appariée, gris si (en partie) manquée
    for k, (z, I) in enumerate(zip(zv, Iv)):
        manque = I - g[k].sum() if len(g) else I
        a.add_patch(plt.Circle(z, 2 * R, fill=False, ls=":", color="k", lw=0.8, zorder=2))
        a.plot(*z, "o", mfc="#bdbdbd" if manque > 0.5 * I else "none", mec="k",
               ms=3 + 0.9 * np.sqrt(I), mew=1.3, zorder=2)
        a.annotate(f"{I:.0f}" if I >= 1 else virgule(I, 1), z, zorder=6, xytext=(8, 6), textcoords="offset points", fontsize=7.5)
    # plan de transport : un trait par paire appariée
    for k in range(len(zv)):
        for j in range(len(ze)):
            if g.size and g[k, j] > 0.05:
                a.plot([zv[k, 0], ze[j, 0]], [zv[k, 1], ze[j, 1]], "-", color="#555555",
                       lw=0.6 + 0.08 * np.sqrt(g[k, j]) * 4, zorder=3)
    # sources estimées : pleines si appariées, contour seul si l'essentiel est en trop
    for j, (z, I) in enumerate(zip(ze, Ie)):
        trop = I - (g[:, j].sum() if g.size else 0)
        plein = trop <= 0.5 * I
        a.scatter(*z, marker="s", s=18 + 3 * I, zorder=4, linewidths=1.4,
                  color=ROUGE if plein else "white", edgecolor=ROUGE, alpha=0.9 if plein else 1)
    a.set(title=titre, aspect="equal", xlim=(-6.5, 16.5), ylim=(-1.6, 21.6))
    a.text(0.5, -0.11, f"score = {virgule(t['score'], 3 if t['score'] < 0.01 else 2)}", transform=a.transAxes, ha="center",
           fontsize=11, weight="bold")
    a.text(0.5, -0.17, f"manqué {pct(t['manque'])}  ·  en trop {pct(t['inutile'])}  ·  déplacement "
           f"{virgule(t['deplacement'], 3 if t['deplacement'] < 0.01 else 2)}", transform=a.transAxes, ha="center", fontsize=8.5)

h = [Line2D([], [], marker="o", mfc="none", mec="k", ls="", ms=8, label="vraie source retrouvée (nombre : intensité)"),
     Line2D([], [], marker="o", mfc="#bdbdbd", mec="k", ls="", ms=8, label="vraie source manquée"),
     Line2D([], [], color="k", ls=":", label="tolérance (rayon 2τ = 1)"),
     Line2D([], [], marker="s", color=ROUGE, ls="", ms=7, label="source estimée par ML + BIC, appariée"),
     Line2D([], [], marker="s", mfc="white", mec=ROUGE, ls="", ms=7, label="source estimée en trop"),
     Line2D([], [], color="#555555", label="appariement (plan de transport)"),
     Line2D([], [], marker="*", color="k", ls="", ms=10, label="source centrale (connue)"),
     Line2D([], [], marker=".", color="#9a9a9a", ls="", label="capteurs")]
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.1))
fig.tight_layout()
fig.savefig(ICI / "images" / "fig_lecture_score.png", dpi=220)
print("figure écrite :", ICI / "images" / "fig_lecture_score.png")
for titre, _, (zv, Iv, ze, Ie) in cas:
    t = transport(zv, Iv, ze, Ie, R)
    print(titre, {k: round(float(v), 3) for k, v in t.items() if k != "plan"})
