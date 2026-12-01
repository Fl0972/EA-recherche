"""
Figures de la partie « Plus de deux sources » du rapport intermédiaire (point 7 : l'ancienne
figure à 8 panneaux, fig_comparaison, est coupée en deux figures, un message chacune).

    images/fig_comparaison_bruit       détection et erreur de position en fonction du bruit
    images/fig_comparaison_faibles     détection selon l'intensité de la source, et temps de calcul

Aucune méthode n'est relancée : on relit les sources estimées déjà enregistrées dans
resultats/sources/comparaison.jsonl. Mêmes conventions que le reste du rapport : sources à moins
de 0,1 fusionnées, appariement hongrois, source détectée si la source appariée est à moins de 0,5.

    python figures_resultats.py          (depuis le dossier rapport v1)
"""

import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.cluster.hierarchy import fcluster, linkage  # noqa: E402
from scipy.optimize import linear_sum_assignment  # noqa: E402

ICI = Path(__file__).resolve().parent
SOURCES = ICI.parents[2] / "resultats" / "sources" / "comparaison.jsonl"
OUT = ICI / "images"
DELTA, SEUIL = 0.1, 0.5


def fusion(z, I):
    z = np.asarray(z, float).reshape(-1, 2)
    I = np.asarray(I, float)
    if len(z) < 2:
        return z, I
    lab = fcluster(linkage(z, "single"), DELTA, criterion="distance")
    zz, II = [], []
    for g in np.unique(lab):
        m = lab == g
        w = I[m]
        s = w.sum()
        zz.append((z[m] * w[:, None]).sum(0) / s if s > 0 else z[m].mean(0))
        II.append(s)
    return np.array(zz), np.array(II)


# ---- une ligne par vraie source : distance à la source estimée appariée -------------------
lignes = []
with open(SOURCES, encoding="utf-8") as f:
    for L in f:
        r = json.loads(L)
        zv, Iv = fusion(r["z_vrai"], r["I_vrai"])
        ze, Ie = fusion(r["z_est"], r["I_est"]) if r["z_est"] else (np.zeros((0, 2)), np.zeros(0))
        dist = np.full(len(zv), np.inf)
        if len(ze):
            Cd = np.linalg.norm(zv[:, None] - ze[None], axis=2)
            a, b = linear_sum_assignment(Cd)
            dist[a] = Cd[a, b]
        for i in range(len(zv)):
            lignes.append(dict(capteurs=r["capteurs"], N=r["N"], sigma=round(r["sigma"], 12), ic=r["ic"],
                               tirage=r["tirage"], methode=r["methode"], temps=r["temps"],
                               statut=r["statut"], I=Iv[i], S=Iv.sum(), d=dist[i], det=dist[i] < SEUIL))
df = pd.DataFrame(lignes)

# ---- style (celui des autres figures du rapport) -----------------------------------------
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9.5, "legend.fontsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4",
                     "grid.linewidth": 0.6, "lines.linewidth": 1.8, "lines.markersize": 4.5,
                     "savefig.bbox": "tight"})
C = {"prony": "#2a6fdb", "ml_bic": "#e2583e", "blasso": "#169f78"}
M = {"prony": "o", "ml_bic": "s", "blasso": "^"}
NOM = {"prony": "Prony", "ml_bic": "ML + BIC", "blasso": "Frank–Wolfe"}
METH = ["prony", "blasso", "ml_bic"]


def save(fig, nom):
    fig.savefig(OUT / f"{nom}.png", dpi=220)
    fig.savefig(OUT / f"{nom}.pdf")
    plt.close(fig)


def legende(fig, y):
    h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in METH]
    h += [Line2D([], [], color="gray", label="cercle (64 capteurs)"),
          Line2D([], [], color="gray", ls="--", label="cercle + grille (576 capteurs)"),
          Line2D([], [], color="gray", lw=0.8, ls="-.", label="cadre du projet")]
    fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, y))


def courbe(a, x, y, m, cap):
    if cap == "grille" and m == "prony":
        return                                   # Prony n'utilise que le cercle : même courbe
    a.plot(x, y, marker=M[m], color=C[m], ls="-" if cap == "cercle" else "--",
           mfc=C[m] if cap == "cercle" else "white")


# ---- Figure A : détection et erreur de position en fonction du bruit ----------------------
b = df[df.ic == 50]
fig, ax = plt.subplots(2, 3, figsize=(10, 5.2), sharex=True)
for j, n in enumerate([4, 6, 10]):
    for cap in ["cercle", "grille"]:
        for m in METH:
            s = b[(b.capteurs == cap) & (b.methode == m) & (b.N == n)]
            det = s.groupby("sigma").det.mean()
            err = s[s.det].groupby("sigma").d.median()
            courbe(ax[0, j], det.index, det.values, m, cap)
            courbe(ax[1, j], err.index, err.values, m, cap)
    ax[0, j].set(title=f"({'abc'[j]}) Détection, N = {n}", ylim=(-0.03, 1.03))
    ax[1, j].set(title=f"({'def'[j]}) Erreur de position, N = {n}", xscale="log", yscale="log",
                 xlabel="bruit relatif σ", ylim=(2e-5, 0.5))
    for a in ax[:, j]:
        a.axvline(1e-3, color="gray", lw=0.8, ls="-.")
ax[0, 0].set_ylabel("part des sources détectées\n(à moins de 0,5)")
ax[1, 0].set_ylabel("erreur de position e\n(médiane des sources détectées)")
legende(fig, -0.06)
fig.tight_layout()
save(fig, "fig_comparaison_bruit")

# ---- Figure B : sources faibles et temps de calcul (cadre du projet) ----------------------
d = df[(np.isclose(df.sigma, 1e-3)) & (df.ic == 50)]
bins = [0, 0.02, 0.05, 0.1, 0.2, 1]
lab = ["< 2 %", "2–5 %", "5–10 %", "10–20 %", "> 20 %"]
d4 = d[d.N >= 4].assign(classe=lambda t: pd.cut(t.I / t.S, bins, labels=lab))
t = d.drop_duplicates(["capteurs", "methode", "N", "tirage"])
t = t[t.statut == "ok"]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.1))
for cap in ["cercle", "grille"]:
    for m in METH:
        s = d4[(d4.capteurs == cap) & (d4.methode == m)]
        courbe(ax[0], range(5), s.groupby("classe", observed=False).det.mean().values, m, cap)
        s = t[(t.capteurs == cap) & (t.methode == m)]
        tm = s.groupby("N").temps.median()
        courbe(ax[1], tm.index, tm.values, m, cap)
ax[0].set(title="(a) Détection selon l'intensité de la source (N = 4 à 10)",
          xlabel="intensité de la source / intensité totale S", ylabel="part des sources détectées",
          ylim=(-0.03, 1.03))
ax[0].set_xticks(range(5), lab)
ax[1].set(title="(b) Temps de calcul par tirage (médiane)", xlabel="nombre de sources N",
          ylabel="temps (s)", yscale="log", xticks=[2, 4, 6, 10])
h = [Line2D([], [], color=C[m], marker=M[m], label=NOM[m]) for m in METH]
h += [Line2D([], [], color="gray", label="cercle (64 capteurs)"),
      Line2D([], [], color="gray", ls="--", label="cercle + grille (576 capteurs)")]
fig.legend(handles=h, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.12))
fig.tight_layout()
save(fig, "fig_comparaison_faibles")

# ---- contrôle : les chiffres cités dans le texte ------------------------------------------
cle = d4[(d4.methode == "ml_bic")].groupby(["capteurs", "classe"], observed=False).det.mean()
print(f"ML + BIC, détection des sources < 2 % de S : cercle {100 * cle['cercle', '< 2 %']:.0f} %, "
      f"grille {100 * cle['grille', '< 2 %']:.0f} % ; sources > 20 % sur le cercle : "
      f"{100 * cle['cercle', '> 20 %']:.0f} %")
print("figures écrites dans", OUT)
