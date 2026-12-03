"""
Figures de la partie « Résultats » évaluée par transport optimal (score E_R normalisé, R = 0,25).
Lit resultats/etudes/transport/tirages.csv (produit par calcul_transport.py) ; ne relance rien.

    images/fig_ot_deux_sources    score selon le rapport d'intensité x (sans bruit / avec bruit)
    images/fig_ot_nsources        score selon N, décomposition, bruit, source centrale

    python figures_transport.py          (depuis le dossier rapport v1)
"""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ICI = Path(__file__).resolve().parent
RACINE = ICI.parents[2]
R = "0.25"
d = pd.read_csv(RACINE / "resultats" / "etudes" / "transport" / "tirages.csv")

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9.5, "legend.fontsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4",
                     "grid.linewidth": 0.6, "lines.linewidth": 1.8, "lines.markersize": 4.5,
                     "savefig.bbox": "tight"})
C = {"descente": "#e0a100", "gauss_newton": "#6a4fd6", "ml_bic": "#e2583e", "blasso": "#169f78", "prony": "#2a6fdb"}
M = {"descente": "D", "gauss_newton": "v", "ml_bic": "s", "blasso": "^", "prony": "o"}
NOM = {"descente": "Descente (N connu)", "gauss_newton": "Gauss–Newton (N connu)", "ml_bic": "ML + BIC",
       "blasso": "Frank–Wolfe", "prony": "Prony"}
RNG = np.random.default_rng(0)


def moyenne_ic(v):
    v = np.asarray(v, float)
    b = v[RNG.integers(0, len(v), (1000, len(v)))].mean(1)
    return v.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)


def courbe(a, g, cle, xs, m, ls="-", xpos=None):
    y = np.array([moyenne_ic(g[g[cle] == x][f"score_{R}"]) for x in xs])
    xx = xs if xpos is None else xpos
    a.fill_between(xx, y[:, 1], y[:, 2], color=C[m], alpha=0.12 if ls == "-" else 0.08, lw=0)
    a.plot(xx, y[:, 0], ls, marker=M[m], color=C[m], mfc=C[m] if ls == "-" else "white")


def rien(a):
    a.axhline(1, color="k", lw=0.8, ls=":")


def save(fig, nom):
    fig.savefig(ICI / "images" / f"{nom}.png", dpi=220)
    fig.savefig(ICI / "images" / f"{nom}.pdf")
    plt.close(fig)


# ---- Figure A : deux sources --------------------------------------------------------------
ds = d[d.fichier == "deux_sources"]
XS = [1, 3, 10, 30, 100, 300]
cas = [("(a) Sans bruit, cercle", 0.0, "cercle"), ("(b) Avec bruit, cercle", 1e-3, "cercle"),
       ("(c) Avec bruit, cercle + grille", 1e-3, "grille")]
fig, ax = plt.subplots(1, 3, figsize=(11, 3.3), sharey=True)
for a, (titre, s, cap) in zip(ax, cas):
    g = ds[(ds.sigma == s) & (ds.capteurs == cap)]
    for m in ["descente", "prony", "blasso", "ml_bic", "gauss_newton"]:
        courbe(a, g[g.methode == m], "x", XS, m)
    rien(a)
    a.set(xscale="log", title=titre, xlabel="rapport d'intensité x = I₁ / I₂", ylim=(-0.04, 1.3))
ax[0].set_ylabel("score de transport (moyenne)")
h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in ["descente", "gauss_newton", "ml_bic", "blasso", "prony"]]
h.append(Line2D([], [], color="k", lw=0.8, ls=":", label="ne rien annoncer (score 1)"))
fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.1))
fig.tight_layout()
save(fig, "fig_ot_deux_sources")

# ---- Figure B : plus de deux sources -------------------------------------------------------
c = d[d.fichier == "comparaison"]
defaut = c[np.isclose(c.sigma, 1e-3) & (c.ic == 50)]
METH = ["prony", "blasso", "ml_bic"]
fig, ax = plt.subplots(2, 2, figsize=(10, 6.4))
a = ax[0, 0]
for m in METH:
    for cap, ls in (("cercle", "-"), ("grille", "--")):
        if m == "prony" and cap == "grille":
            continue
        courbe(a, defaut[(defaut.methode == m) & (defaut.capteurs == cap)], "N", [2, 4, 6, 10], m, ls)
rien(a)
a.set(title="(a) Selon le nombre de sources (cadre du projet)", xlabel="nombre de sources N",
      ylabel="score de transport (moyenne)", xticks=[2, 4, 6, 10], ylim=(-0.05, 2.1))

a = ax[0, 1]                                   # décomposition à N = 4 et N = 10
barres = [(cap, m) for cap in ["cercle", "grille"] for m in METH if not (cap == "grille" and m == "prony")]
largeur = 0.38
for i, N in enumerate([4, 10]):
    for j, (cap, m) in enumerate(barres):
        g = defaut[(defaut.methode == m) & (defaut.capteurs == cap) & (defaut.N == N)]
        parts = [g[f"manque_{R}"].mean(), g[f"inutile_{R}"].mean(), g[f"deplacement_{R}"].mean()]
        xpos = j + (i - 0.5) * largeur
        bas = 0
        for p, coul in zip(parts, ["#5a5a5a", "#a8a8a8", "#dcdcdc"]):
            a.bar(xpos, p, largeur * 0.92, bottom=bas, color=coul, edgecolor=C[m], lw=1.2)
            bas += p
        a.text(xpos, bas + 0.03, f"N={N}", ha="center", fontsize=6.5, rotation=90)
a.set_xticks(range(len(barres)), [f"{NOM[m]}\n{'cercle' if cap == 'cercle' else 'grille'}" for cap, m in barres],
             fontsize=7.5)
a.set(title="(b) Décomposition du score (N = 4 à gauche, N = 10 à droite)", ylim=(0, 2.3))
a.legend(handles=[Patch(color="#5a5a5a", label="plutonium manqué"), Patch(color="#a8a8a8", label="intensité en trop"),
                  Patch(color="#dcdcdc", label="déplacement")], loc="upper right", frameon=False)
rien(a)

a = ax[1, 0]
b = c[(c.ic == 50) & (c.N == 10)]
sig = sorted(b.sigma.unique())
for m in METH:
    for cap, ls in (("cercle", "-"), ("grille", "--")):
        if m == "prony" and cap == "grille":
            continue
        courbe(a, b[(b.methode == m) & (b.capteurs == cap)], "sigma", sig, m, ls)
rien(a)
a.axvline(1e-3, color="gray", lw=0.8, ls="-.")
a.set(xscale="log", title="(c) Selon le bruit (N = 10)", xlabel="bruit relatif σ",
      ylabel="score de transport (moyenne)", ylim=(-0.05, 2.2))

a = ax[1, 1]
s = c[np.isclose(c.sigma, 1e-3) & (c.N == 4)]
ics = sorted(s.ic.unique())
for m in METH:
    for cap, ls in (("cercle", "-"), ("grille", "--")):
        if m == "prony" and cap == "grille":
            continue
        courbe(a, s[(s.methode == m) & (s.capteurs == cap)], "ic", ics, m, ls, xpos=list(range(len(ics))))
rien(a)
a.axvline(ics.index(50.0), color="gray", lw=0.8, ls="-.")
a.set_xticks(range(len(ics)), [f"{v:g}" for v in ics])
a.set(title="(d) Selon la source centrale (N = 4)", xlabel="I_c / S", ylim=(-0.05, 2.0))
h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in METH]
h += [Line2D([], [], color="gray", label="cercle (64 capteurs)"), Line2D([], [], color="gray", ls="--", label="cercle + grille"),
      Line2D([], [], color="k", lw=0.8, ls=":", label="ne rien annoncer"), Line2D([], [], color="gray", lw=0.8, ls="-.", label="cadre du projet")]
fig.legend(handles=h, loc="lower center", ncol=7, frameon=False, bbox_to_anchor=(0.5, -0.04))
fig.tight_layout()
save(fig, "fig_ot_nsources")
print("figures écrites dans", ICI / "images")
