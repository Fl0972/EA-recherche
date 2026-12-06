"""
Figures de la partie Résultats, bruit de comptage (localisation/probleme.py, bruit="comptage").

Deux cas, la source centrale étant toujours 100 fois plus intense qu'une source cherchée moyenne :
  « 2 sources » : source centrale + 1 source (I = S = 100), I_c = 100 S
                  resultats/sources/une_source_comptage.jsonl (ic = 100) et deux_sources_bruit.jsonl
  « 5 sources » : source centrale + 4 sources (simplexe, somme S), I_c = 25 S
                  resultats/sources/quatre_sources_comptage.jsonl
Calculs : bash resultats/calculs_poisson.sh, puis bash resultats/calculs_resultats_comptage.sh.

Ce script (depuis n'importe où) écrit :
    images/fig_sans_bruit.png     score sans bruit, 5 méthodes, cercle / cercle + grille
    images/fig_cadre.png          décomposition du score dans le cadre du projet (σ = 1,6·10⁻³)
    images/fig_robustesse.png     score selon le bruit et selon la source centrale
et affiche les chiffres du texte et du tableau de synthèse.
"""

import json
import sys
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
sys.path.insert(0, str(RACINE))
from localisation.metrique import erreur, transport  # noqa: E402

R = 0.5
SIGMA = 0.0016
METH = ["descente", "gauss_newton", "ml_bic", "blasso", "prony"]
C = {"descente": "#e0a100", "gauss_newton": "#6a4fd6", "ml_bic": "#e2583e", "blasso": "#169f78", "prony": "#2a6fdb"}
M = {"descente": "D", "gauss_newton": "v", "ml_bic": "s", "blasso": "^", "prony": "o"}
NOM = {"descente": "Descente (industriel, N connu)", "gauss_newton": "Gauss–Newton (N connu)", "ml_bic": "ML + BIC",
       "blasso": "Frank–Wolfe", "prony": "Prony (cercle seul)"}
COURT = {"descente": "Descente", "gauss_newton": "Gauss–\nNewton", "ml_bic": "ML + BIC", "blasso": "Frank–\nWolfe",
         "prony": "Prony"}
PART = {"manque": ("plutonium manqué", "#4a5a78"), "inutile": ("intensité en trop", "#e08a3c"),
        "deplacement": ("déplacement", "#b9bec7")}
RNG = np.random.default_rng(0)
SRC = RACINE / "resultats" / "sources"


# ---- lecture : une ligne par reconstruction ---------------------------------------------------
def lire(fichier, cas, garder=lambda r: True, ratio=1.0):
    """ratio : I_c / (intensité moyenne d'une source cherchée) = ratio × ic."""
    derniere = {}
    with open(SRC / fichier, encoding="utf-8") as f:
        for L in f:
            r = json.loads(L)
            if garder(r):
                derniere[(r["capteurs"], r["sigma"], r["ic"], r["tirage"], r["methode"])] = r
    lignes = []
    for r in derniere.values():
        z, I = r["z_est"] or [], r["I_est"] or []
        t = transport(r["z_vrai"], r["I_vrai"], z, I, R)
        e = erreur(r["z_vrai"], r["I_vrai"], z, I)
        lignes.append({"cas": cas, "capteurs": r["capteurs"], "sigma": r["sigma"], "x": r["ic"] * ratio,
                       "methode": r["methode"], "statut": r["statut"], "temps": r.get("temps"),
                       "detection": e["detection"], "n_ok": e["n_fusion"] == e["N_fusion"],
                       **{c: t[c] for c in ["score", "manque", "inutile", "deplacement"]}})
    return lignes


d = pd.DataFrame(lire("une_source_comptage.jsonl", 2, lambda r: r["ic"] == 100.0)
                 + lire("une_source_comptage.jsonl", 2, lambda r: r["sigma"] == SIGMA and r["ic"] != 100.0)
                 + lire("deux_sources_bruit.jsonl", 2)
                 + lire("quatre_sources_comptage.jsonl", 5, ratio=4.0,
                        # I_c = 100 S : seul le balayage de la source centrale (σ = 1,6·10⁻³) ; les autres
                        # lignes viennent d'un calcul interrompu et ne sont pas utilisées.
                        garder=lambda r: r["ic"] != 100.0 or (r["sigma"] == SIGMA
                                                              and r["methode"] in ("ml_bic", "blasso", "prony"))))
CADRE = d.x == 100.0          # source centrale 100 fois une source cherchée moyenne

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9.5, "legend.fontsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4",
                     "grid.linewidth": 0.6, "lines.linewidth": 1.8, "lines.markersize": 4.5,
                     "savefig.bbox": "tight"})


def moyenne_ic(v):
    v = np.asarray(v, float)
    b = v[RNG.integers(0, len(v), (1000, len(v)))].mean(1)
    return v.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)


def legende_methodes(fig, meths, extra=(), ncol=4, y=-0.12):
    h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in meths] + list(extra)
    fig.legend(handles=h, loc="lower center", ncol=ncol, frameon=False, bbox_to_anchor=(0.5, y))


# ---- 1. sans bruit ------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4), sharey=True)
larg = 0.38
for a, cas, titre in [(ax[0], 2, "(a) 2 sources : source centrale + 1 source"),
                      (ax[1], 5, "(b) 5 sources : source centrale + 4 sources")]:
    sb = d[(d.cas == cas) & (d.sigma == 0) & CADRE]
    for i, m in enumerate(METH):
        for j, (cap, hatch) in enumerate((("cercle", None), ("grille", "///"))):
            if m == "prony" and cap == "grille":
                continue
            moy, lo, hi = moyenne_ic(sb[(sb.methode == m) & (sb.capteurs == cap)]["score"])
            xpos = i + (j - 0.5) * larg
            a.bar(xpos, moy, larg * 0.9, color=C[m] if cap == "cercle" else "white", edgecolor=C[m], hatch=hatch, lw=1.2)
            a.errorbar(xpos, moy, [[moy - lo], [hi - moy]], color="k", lw=0.8, capsize=2)
    a.axhline(1, color="k", lw=0.8, ls=":")
    a.set_xticks(range(len(METH)), [COURT[m] for m in METH], fontsize=8)
    a.set(title=titre, ylim=(-0.03, 1.3))
    a.grid(axis="x", visible=False)
ax[0].set_ylabel("score de transport (moyenne)")
fig.legend(handles=[Patch(color="gray", label="cercle seul"),
                    Patch(facecolor="white", edgecolor="gray", hatch="///", label="cercle + grille"),
                    Line2D([], [], color="k", lw=0.8, ls=":", label="ne rien annoncer (score 1)")],
           loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.08))
fig.tight_layout()
fig.savefig(ICI / "images" / "fig_sans_bruit.png", dpi=220)
plt.close(fig)

# ---- 2. cadre du projet : décomposition du score ---------------------------------------------------
fig, ax = plt.subplots(2, 2, figsize=(11, 5.6), sharey=True)
for li, cas in enumerate((2, 5)):
    for co, cap in enumerate(("cercle", "grille")):
        a = ax[li, co]
        g = d[(d.cas == cas) & (d.sigma == SIGMA) & CADRE & (d.capteurs == cap)]
        meths = [m for m in METH if not (m == "prony" and cap == "grille")]
        for i, m in enumerate(meths):
            gm = g[g.methode == m]
            bas = 0.0
            for p, (_, coul) in PART.items():
                v = gm[p].mean()
                a.bar(i, v, 0.6, bottom=bas, color=coul, edgecolor="white", lw=1.5)
                bas += v
            a.text(i, bas + 0.03, f"{bas:.2f}".replace(".", ","), ha="center", va="bottom", fontsize=8)
        a.axhline(1, color="k", lw=0.8, ls=":")
        a.set_xticks(range(len(meths)), [COURT[m] for m in meths], fontsize=8)
        a.grid(axis="x", visible=False)
        a.set(ylim=(0, 1.5), title=f"({'abcd'[2 * li + co]}) {cas} sources, "
                                    + ("cercle seul" if cap == "cercle" else "cercle + grille"))
    ax[li, 0].set_ylabel("score de transport")
fig.legend(handles=[Patch(color=c, label=n) for n, c in PART.values()]
           + [Line2D([], [], color="k", lw=0.8, ls=":", label="ne rien annoncer (score 1)")],
           loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.05))
fig.tight_layout()
fig.savefig(ICI / "images" / "fig_cadre.png", dpi=220)
plt.close(fig)

# ---- 3. robustesse : bruit et source centrale ----------------------------------------------------
ROB = ["ml_bic", "blasso", "prony"]
fig, ax = plt.subplots(2, 2, figsize=(11, 6.2), sharey=True)
for co, cas in enumerate((2, 5)):
    for li, (var, fixe) in enumerate((("sigma", CADRE), ("x", d.sigma == SIGMA))):
        a = ax[li, co]
        g = d[(d.cas == cas) & fixe & ((d.sigma > 0) if var == "sigma" else True)]
        for m in ROB:
            for cap, ls in (("cercle", "-"), ("grille", "--")):
                if m == "prony" and cap == "grille":
                    continue
                gm = g[(g.methode == m) & (g.capteurs == cap)]
                xs = sorted(gm[var].unique())
                y = np.array([moyenne_ic(gm[gm[var] == x]["score"]) for x in xs])
                xp = xs if var == "sigma" else range(len(xs))
                a.fill_between(xp, y[:, 1], y[:, 2], color=C[m], alpha=0.12, lw=0)
                a.plot(xp, y[:, 0], ls, marker=M[m], color=C[m], mfc=C[m] if ls == "-" else "white")
        a.axhline(1, color="k", lw=0.8, ls=":")
        if var == "sigma":
            a.set_xscale("log")
            a.axvline(SIGMA, color="gray", lw=0.8, ls="-.")
            a.set(xlabel="niveau de bruit σ (mesure plus courte →)")
        else:
            a.set_xticks(range(len(xs)), [f"{x:g}" for x in xs])
            a.axvline(xs.index(100.0), color="gray", lw=0.8, ls="-.")
            a.set(xlabel="I_c / intensité moyenne d'une source cherchée")
        a.set(title=f"({'abcd'[2 * li + co]}) {cas} sources, selon " + ("le bruit" if var == "sigma" else
                                                                       "la source centrale"), ylim=(-0.03, 1.8))
    ax[0, 0].set_ylabel("score de transport (moyenne)")
    ax[1, 0].set_ylabel("score de transport (moyenne)")
legende_methodes(fig, ROB, [Line2D([], [], color="gray", label="traits pleins : cercle seul"),
                            Line2D([], [], color="gray", ls="--", label="pointillés : cercle + grille"),
                            Line2D([], [], color="gray", lw=0.8, ls="-.", label="cadre du projet"),
                            Line2D([], [], color="k", lw=0.8, ls=":", label="ne rien annoncer (score 1)")],
                 ncol=4, y=-0.07)
fig.tight_layout()
fig.savefig(ICI / "images" / "fig_robustesse.png", dpi=220)
plt.close(fig)

# ---- chiffres -----------------------------------------------------------------------------------
pd.set_option("display.width", 220)
for cas in (2, 5):
    for sig in (0.0, SIGMA, 0.016):
        g = d[(d.cas == cas) & (d.sigma == sig) & CADRE]
        print(f"\n== {cas} sources, σ = {sig}")
        t = g.groupby(["capteurs", "methode"]).agg(score=("score", "mean"), manque=("manque", "mean"),
                                                    inutile=("inutile", "mean"), dep=("deplacement", "mean"),
                                                    det=("detection", "mean"), n_ok=("n_ok", "mean"),
                                                    echec=("score", lambda s: (s > 1).mean()),
                                                    temps=("temps", "median"), to=("statut", lambda s: (s != "ok").sum()))
        print(t.round(3))
for cas in (2, 5):
    g = d[(d.cas == cas) & CADRE & (d.sigma > 0)]
    print(f"\n== {cas} sources, selon σ")
    print(g.pivot_table(index=["capteurs", "methode"], columns="sigma", values="score").round(3))
    g = d[(d.cas == cas) & (d.sigma == SIGMA)]
    print(f"\n== {cas} sources, selon I_c / source moyenne")
    print(g.pivot_table(index=["capteurs", "methode"], columns="x", values="score").round(3))
