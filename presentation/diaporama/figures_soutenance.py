"""
Figures de la soutenance (diapo_v3.typ), faites pour la projection : une idée par figure,
textes de 15 pt au moins, pleine largeur. Bruit de comptage, σ = 1,6·10⁻³ (cadre du projet).

    fig_s_probleme.png     le hangar, la source centrale, les capteurs, des sources cherchées
    fig_s_difficile.png    une source ou deux sources proches : mêmes mesures, à la précision du bruit
    fig_s_cadre.png        les deux cas étudiés (2 et 5 sources), cercle et grille
    fig_s_score.png        lire le score de transport : 0, 1, entre les deux
    fig_s_sans_bruit.png   score sans bruit, par méthode
    fig_s_cadre_res.png    score dans le cadre du projet, par méthode, cercle / cercle + grille
    fig_s_exemple5.png     un tirage à 5 sources : descente, ML + BIC cercle, ML + BIC grille
    fig_s_robustesse.png   5 sources : score selon la durée de mesure

Données : resultats/sources/*.jsonl (voir figures_resultats_comptage.py du rapport).
    python figures_soutenance.py          (depuis n'importe où)
"""

import json
import sys
from pathlib import Path

import matplotlib
import matplotlib.ticker
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ICI = Path(__file__).resolve().parent
RACINE = ICI.parents[1]
sys.path.insert(0, str(RACINE))
from localisation import probleme as P  # noqa: E402
from localisation.methodes import lancer  # noqa: E402
from localisation.metrique import transport  # noqa: E402

IMAGES = ICI / "images"
SRC = RACINE / "resultats" / "sources"
R = 0.5
SIGMA = 1.6e-3
TIRAGE_5 = 94                    # tirage proche des moyennes : descente cercle 1,09 (moy. 1,18), ML + BIC cercle 0,67 (0,87), grille 0,00
METH = ["descente", "gauss_newton", "ml_bic", "blasso", "prony"]
C = {"descente": "#e0a100", "gauss_newton": "#6a4fd6", "ml_bic": "#e2583e", "blasso": "#169f78", "prony": "#2a6fdb"}
M = {"descente": "D", "gauss_newton": "v", "ml_bic": "s", "blasso": "^", "prony": "o"}
NOM = {"descente": "Descente", "gauss_newton": "Gauss–Newton", "ml_bic": "ML + BIC", "blasso": "BLASSO",
       "prony": "Prony"}
VRAI, ESTIME = "#1b9e77", "#d95f02"

plt.rcParams.update({"font.size": 16, "axes.titlesize": 18, "axes.labelsize": 16, "legend.fontsize": 15,
                     "xtick.labelsize": 15, "ytick.labelsize": 15, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "tight", "lines.linewidth": 2.6,
                     "lines.markersize": 9})


def virg(v, n=2):
    return f"{v:.{n}f}".replace(".", ",")


def virgules(a):
    a.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",")))


def score(z, I, ze, Ie):
    return transport(z, I, ze, Ie, R)["score"]


# ---- dessin du hangar --------------------------------------------------------------------------
def hangar(a, grille=False, etoile=26):
    a.plot([0, 10, 10, 0, 0], [0, 0, 20, 20, 0], color="k", lw=1.5)
    Xc = P.capteurs_cercle()
    a.plot(Xc[:, 0], Xc[:, 1], "o", color="0.35", ms=5)
    if grille:
        Xg = P.capteurs_grille()
        a.plot(Xg[:, 0], Xg[:, 1], "o", color="0.75", ms=2.2)
    a.plot(*P.CENTRE, marker="*", ms=etoile, color="gold", mec="k", mew=1, ls="none", zorder=5)
    a.set(xlim=(-6.6, 16.6), ylim=(-1.6, 21.6), aspect="equal")
    a.axis("off")


def vraies(a, z, I, label="vraies sources"):
    a.scatter(z[:, 0], z[:, 1], s=60 + 9 * I, facecolors="none", edgecolors=VRAI, lw=3, label=label, zorder=6)


def estimees(a, z, I, label="sources annoncées"):
    if len(I):
        a.scatter(z[:, 0], z[:, 1], s=60 + 9 * np.maximum(I, 0), marker="X", color=ESTIME, edgecolors="k",
                  lw=0.8, label=label, zorder=7)


# ---- 1. le problème ----------------------------------------------------------------------------
def fig_probleme():
    s = P.situation(4, TIRAGE_5, SIGMA, 25, "cercle", bruit="comptage")
    fig, a = plt.subplots(figsize=(7, 7))
    hangar(a, etoile=34)
    vraies(a, s.z, s.I)
    a.annotate("source centrale\nconnue, très forte", xy=P.CENTRE, xytext=(5, 7.2), ha="center", va="top",
               fontsize=16)
    a.annotate("sources faibles\ncherchées", xy=s.z[np.argmax(s.z[:, 1])] + [0.5, 0.3], xytext=(11.5, 20.5), ha="left", fontsize=16,
               color=VRAI, arrowprops=dict(arrowstyle="->", color=VRAI, lw=1.5))
    a.text(5, 0.8, "hangar 10 m × 20 m", ha="center", fontsize=14)
    a.annotate("capteurs", xy=P.capteurs_cercle()[56], xytext=(13.2, 1.2), fontsize=16, color="0.3",
               arrowprops=dict(arrowstyle="->", color="0.3", lw=1.5))
    fig.savefig(IMAGES / "fig_s_probleme.png", dpi=200)
    plt.close(fig)


# ---- 2. pourquoi c'est difficile --------------------------------------------------------------------
def fig_difficile():
    X = P.capteurs_cercle()
    ang = np.degrees(np.arctan2(X[:, 1] - P.CENTRE[1], X[:, 0] - P.CENTRE[0])) % 360
    o = np.argsort(ang)
    ic = 25 * P.S_TOTAL
    a_ = 1.0 / (SIGMA**2 * P.Y_REF)
    sk = np.sqrt(ic / ((X - P.CENTRE) ** 2).sum(1) / a_)
    une = P.champ(X, [[3.0, 14.0]], [25.0])
    deux = P.champ(X, [[2.6, 13.4], [3.4, 14.6]], [12.5, 12.5])
    fig, a = plt.subplots(figsize=(12, 5))
    a.fill_between(ang[o], -sk[o], sk[o], color="0.85", lw=0, label="bruit de la source centrale (± 1 écart type)")
    a.plot(ang[o], une[o], "-", color=VRAI, label="1 source d'intensité 25")
    a.plot(ang[o], deux[o], "--", color=ESTIME, label="2 sources d'intensité 12,5, à 1,4 m l'une de l'autre")
    a.plot(ang[o], (une - deux)[o], ":", color="k", lw=2, label="différence entre les deux")
    a.set(xlabel="position du capteur sur le cercle (degrés)", ylabel="signal (unité arbitraire)", xlim=(0, 360))
    a.set_xticks(range(0, 361, 90))
    a.axhline(0, color="k", lw=0.6)
    a.legend(loc="upper left", frameon=False, fontsize=14)
    a.set_ylim(top=max(une.max(), deux.max()) * 1.55)
    virgules(a)
    fig.savefig(IMAGES / "fig_s_difficile.png", dpi=200)
    plt.close(fig)
    print(f"difficile : écart max {np.abs(une - deux).max():.4f}, bruit min {sk.min():.4f}, signal max {une.max():.3f}")


# ---- 3. le cadre -------------------------------------------------------------------------------
def fig_cadre():
    s2 = P.situation(1, 1, SIGMA, 100, "cercle", bruit="comptage")
    s5 = P.situation(4, TIRAGE_5, SIGMA, 25, "cercle", bruit="comptage")
    fig, ax = plt.subplots(1, 3, figsize=(14, 6.4))
    for a, s, titre in [(ax[0], s2, "2 sources\ncentrale = 100 × la source"),
                        (ax[1], s5, "5 sources\ncentrale = 100 × leur moyenne")]:
        hangar(a)
        vraies(a, s.z, s.I)
        for z, I in zip(s.z, s.I):
            a.text(z[0] + 1.0, z[1], f"{I:.0f}", fontsize=15, color=VRAI, va="center")
        a.set_title(titre, fontsize=17)
    hangar(ax[2], grille=True)
    vraies(ax[2], s5.z, s5.I)        # mêmes sources que le panneau central
    ax[2].set_title("cercle (64 capteurs)\n+ grille (512 capteurs)", fontsize=17)
    fig.tight_layout()
    fig.savefig(IMAGES / "fig_s_cadre.png", dpi=200)
    plt.close(fig)


# ---- 4. lire le score -----------------------------------------------------------------------------
def fig_score():
    z = np.array([[2.0, 16.0], [7.5, 15.0], [3.0, 5.0], [8.0, 4.0]])
    I = np.array([40.0, 25.0, 20.0, 15.0])
    cas = [("presque parfait", z + [[0.03, -0.02], [-0.02, 0.03], [0.02, 0.02], [-0.03, 0.0]], I),
           ("une source manquée,\nune en trop", np.vstack([z[:3] + 0.03, [[3.5, 11.5]]]), np.array([40, 25, 20, 15.0])),
           ("rien annoncé", np.zeros((0, 2)), np.zeros(0))]
    fig, ax = plt.subplots(1, 3, figsize=(14, 6.6))
    for a, (titre, ze, Ie) in zip(ax, cas):
        hangar(a)
        vraies(a, z, I)
        estimees(a, ze, Ie)
        a.set_title(titre, fontsize=17)
        a.text(5, -4.2, f"score = {virg(score(z, I, ze, Ie))}", ha="center", fontsize=20, weight="bold")
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.07), markerscale=0.7)
    fig.tight_layout()
    fig.savefig(IMAGES / "fig_s_score.png", dpi=200)
    plt.close(fig)


# ---- lecture des résultats -----------------------------------------------------------------------
def lire(fichier, cas, garder=lambda r: True, ratio=1.0):
    derniere = {}
    with open(SRC / fichier, encoding="utf-8") as f:
        for L in f:
            r = json.loads(L)
            if garder(r):
                derniere[(r["capteurs"], r["sigma"], r["ic"], r["tirage"], r["methode"])] = r
    lignes = []
    for r in derniere.values():
        t = transport(r["z_vrai"], r["I_vrai"], r["z_est"] or [], r["I_est"] or [], R)
        lignes.append({"cas": cas, "capteurs": r["capteurs"], "sigma": r["sigma"], "x": r["ic"] * ratio,
                       "methode": r["methode"], "score": t["score"]})
    return lignes


def donnees():
    d = pd.DataFrame(lire("une_source_comptage.jsonl", 2, lambda r: r["ic"] == 100.0)
                     + lire("deux_sources_bruit.jsonl", 2)
                     + lire("quatre_sources_comptage.jsonl", 5, ratio=4.0, garder=lambda r: r["ic"] == 25.0))
    return d[d.x == 100.0]


def barres(d, sig, nom, titre_y="score de transport moyen", ylim=1.5):
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.4), sharey=True)
    larg = 0.4
    for a, cas in zip(ax, (2, 5)):
        g = d[(d.cas == cas) & (d.sigma == sig)]
        for i, m in enumerate(METH):
            for j, cap in enumerate(("cercle", "grille")):
                if m == "prony" and cap == "grille":
                    continue
                v = g[(g.methode == m) & (g.capteurs == cap)]["score"].mean()
                xp = i + (j - 0.5) * larg
                a.bar(xp, v, larg * 0.92, color=C[m] if cap == "cercle" else "white", edgecolor=C[m],
                      hatch=None if cap == "cercle" else "///", lw=2)
                a.text(xp, min(v, ylim - 0.12) + 0.03, "0" if v < 5e-4 else virg(v, 2 if v >= 0.01 else 3), ha="center",
                       va="bottom", fontsize=13, rotation=90)
        a.axhline(1, color="k", lw=1.2, ls=":")
        a.set_xticks(range(len(METH)), [NOM[m].replace("–", "–\n") for m in METH], fontsize=15)
        a.set(title=f"{cas} sources", ylim=(0, ylim))
    ax[0].set_ylabel(titre_y)
    virgules(ax[0])
    fig.legend(handles=[Patch(color="0.45", label="cercle seul"),
                        Patch(facecolor="white", edgecolor="0.45", hatch="///", label="cercle + grille"),
                        Line2D([], [], color="k", lw=1.2, ls=":", label="ne rien annoncer (score 1)")],
               loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.08))
    fig.tight_layout()
    fig.savefig(IMAGES / nom, dpi=200)
    plt.close(fig)


def fig_robustesse(d):
    rob = ["ml_bic", "blasso", "prony"]
    g = d[(d.cas == 5) & (d.sigma > 0)]
    fig, a = plt.subplots(figsize=(12, 5.4))
    for m in rob:
        for cap, ls in (("cercle", "-"), ("grille", "--")):
            if m == "prony" and cap == "grille":
                continue
            gm = g[(g.methode == m) & (g.capteurs == cap)]
            sig = np.array(sorted(gm.sigma.unique()))
            y = [gm[gm.sigma == s]["score"].mean() for s in sig]
            a.plot((SIGMA / sig) ** 2, y, ls, marker=M[m], color=C[m], mfc=C[m] if ls == "-" else "white", mew=2)
    a.set_xscale("log")
    a.axvline(1, color="0.5", lw=1.2, ls="-.")
    a.axhline(1, color="k", lw=1.2, ls=":")
    a.text(1.1, 1.75, "projet", color="0.4", fontsize=14)
    a.text(0.011, 1.02, "ne rien annoncer", va="bottom", fontsize=13)
    virgules(a)
    a.set_xticks([0.01, 0.1, 1, 10, 100], ["÷ 100", "÷ 10", "× 1", "× 10", "× 100"])
    a.set(xlabel="durée de la mesure (par rapport au projet)", ylabel="score moyen, 5 sources", ylim=(0, 1.9))
    h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in rob] + [
        Line2D([], [], color="0.4", label="cercle seul"), Line2D([], [], color="0.4", ls="--", label="cercle + grille")]
    fig.legend(handles=h, loc="center left", frameon=False, bbox_to_anchor=(0.92, 0.55))
    fig.savefig(IMAGES / "fig_s_robustesse.png", dpi=200)
    plt.close(fig)


# ---- 5. exemple à 5 sources ------------------------------------------------------------------------
def fig_exemple5():
    fig, ax = plt.subplots(1, 3, figsize=(14, 6.0))
    for a, m, cap, titre in [(ax[0], "descente", "cercle", "Descente, cercle\n(N = 4 donné)"),
                             (ax[1], "ml_bic", "cercle", "ML + BIC, cercle"),
                             (ax[2], "ml_bic", "grille", "ML + BIC, cercle + grille")]:
        s = P.situation(4, TIRAGE_5, SIGMA, 25, cap, bruit="comptage")
        r = lancer(m, s)
        hangar(a, grille=cap == "grille")
        vraies(a, s.z, s.I)
        estimees(a, r["z"], r["I"])
        n = int((r["I"] > 0.5).sum())
        sc = score(s.z, s.I, r["z"], r["I"])
        a.set_title(titre, fontsize=17)
        a.text(5, -4.2, f"{n} sources annoncées · score {virg(sc)}", ha="center", fontsize=16, weight="bold")
        print(f"exemple5 : {m} {cap} score {sc:.2f}, {n} sources")
    h, l = ax[1].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.02), markerscale=0.7)
    fig.tight_layout()
    fig.savefig(IMAGES / "fig_s_exemple5.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    fig_probleme()
    fig_difficile()
    fig_cadre()
    fig_score()
    d = donnees()
    barres(d, 0.0, "fig_s_sans_bruit.png")
    barres(d, SIGMA, "fig_s_cadre_res.png")
    if "--sans-exemple" not in sys.argv:
        fig_exemple5()
