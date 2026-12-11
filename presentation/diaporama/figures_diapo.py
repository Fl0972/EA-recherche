"""
Figures du diaporama (images/*.png). Bruit de comptage, σ = 1,6·10⁻³ (cadre du projet), cercle seul.

    fig_precision.png   précision atteignable (Cramér–Rao), cercle seul puis cercle + grille
                        (cas à 5 sources du rapport : I_c = 25 S, source d'intensité moyenne I = 25)
    fig_dur.png         problème dur : I_c = 100 S, 8 sources de somme S ; descente, BLASSO, ML + BIC
    fig_descente.png    une source cherchée (I = S) + source centrale I_c = 100 S : trajectoire, perte
    fig_blasso.png      même situation : η(z) à la première itération, source ajoutée, résultat
    fig_mlbic.png       même situation : résultat et critère C(N)

    python figures_diapo.py          (depuis n'importe où)
"""

import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

ICI = Path(__file__).resolve().parent
RACINE = ICI.parents[1]
sys.path.insert(0, str(RACINE))
from localisation import descente as D  # noqa: E402
from localisation import ml_bic as ML  # noqa: E402
from localisation import probleme as P  # noqa: E402
from localisation.methodes import lancer  # noqa: E402
from localisation.metrique import transport  # noqa: E402
from localisation.optimisation import certificate  # noqa: E402

SIGMA = 1.6e-3
TIRAGE_1, TIRAGE_8 = 1, 0          # tirages représentatifs (scores proches de la moyenne)
IMAGES = ICI / "images"
IMAGES.mkdir(exist_ok=True)

plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "legend.fontsize": 14,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight"})
VRAI, ESTIME = "#1b9e77", "#d95f02"


def hangar(a, capteurs="cercle", lim=True):
    """Hangar, capteurs, source centrale."""
    X = P.capteurs(capteurs)
    a.plot([0, 10, 10, 0, 0], [0, 0, 20, 20, 0], color="k", lw=1)
    a.plot(X[:, 0], X[:, 1], ".", color="0.6", ms=3 if capteurs == "cercle" else 1.5)
    a.plot(*P.CENTRE, marker="*", ms=18, color="gold", mec="k", mew=0.8, ls="none", zorder=5)
    if lim:
        a.set(xlim=(-6.6, 16.6), ylim=(-1.6, 21.6), aspect="equal")
    a.axis("off")


def sources(a, s, r, label_est="estimées"):
    """Vraies sources (ronds verts) et sources estimées (croix orange), taille ∝ intensité."""
    a.scatter(s.z[:, 0], s.z[:, 1], s=20 + 4 * s.I, facecolors="none", edgecolors=VRAI, lw=2,
              label="vraies sources", zorder=6)
    if len(r["I"]):
        a.scatter(r["z"][:, 0], r["z"][:, 1], s=20 + 4 * np.maximum(r["I"], 0), marker="X",
                  color=ESTIME, edgecolors="k", lw=0.5, label=label_est, zorder=7)


def score(s, r):
    return transport(s.z, s.I, r["z"], r["I"])["score"]


# ---- 1. précision atteignable (Cramér–Rao) --------------------------------------------------
def precision(X, Z, IC=25 * P.S_TOTAL, I=25.0):
    A = 1.0 / (SIGMA**2 * P.Y_REF)
    d = X[None, :, :] - Z[:, None, :]
    r2 = (d ** 2).sum(-1)
    sk = np.sqrt((IC / ((X - P.CENTRE) ** 2).sum(1)[None, :] + I / r2) / A)
    g = np.concatenate([2 * I * d / r2[..., None] ** 2, (1 / r2)[..., None]], -1) / sk[..., None]
    Finv = np.linalg.inv(np.einsum("pki,pkj->pij", g, g))
    return np.sqrt(Finv[:, 0, 0] + Finv[:, 1, 1])


def fig_precision():
    h = 0.05
    xs, ys = np.arange(h / 2, 10, h), np.arange(h / 2, 20, h)
    XX, YY = np.meshgrid(xs, ys)
    Z = np.stack([XX.ravel(), YY.ravel()], 1)
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 5.4), constrained_layout=True)
    for a, nom, titre in [(ax[0], "cercle", "Cercle seul\n(64 capteurs)"),
                          (ax[1], "grille", "Cercle + grille\n(576 capteurs)")]:
        X = P.capteurs(nom)
        c = np.concatenate([precision(X, Z[i:i + 4000]) for i in range(0, len(Z), 4000)]).reshape(XX.shape)
        im = a.pcolormesh(XX, YY, np.clip(c, 1e-3, 1), cmap="Blues", norm=LogNorm(1e-3, 1), shading="auto")
        cs = a.contour(XX, YY, c, levels=[0.01, 0.1], colors="k", linewidths=0.9, linestyles=[":", "--"])
        a.clabel(cs, fmt={0.01: "1 cm", 0.1: "10 cm"}, fontsize=14)
        hangar(a, nom)
        a.set_title(titre)
    ax[0].annotate("source centrale\nconnue", xy=P.CENTRE, xytext=(5, 7.0), fontsize=14, color="w", ha="center")
    cb = fig.colorbar(im, ax=ax, shrink=0.8, label="écart type de la position")
    cb.set_ticks([1e-3, 1e-2, 1e-1, 1], labels=["1 mm", "1 cm", "10 cm", "1 m"])
    fig.savefig(IMAGES / "fig_precision.png", dpi=200)
    plt.close(fig)


# ---- 2. problème dur : 8 sources -----------------------------------------------------------
def fig_dur():
    s = P.situation(8, TIRAGE_8, SIGMA, 100, "cercle", bruit="comptage")
    fig, ax = plt.subplots(1, 3, figsize=(12, 4.8), constrained_layout=True)
    for a, m, titre in [(ax[0], "descente", "Descente (N = 8 donné)"),
                        (ax[1], "blasso", "BLASSO"), (ax[2], "ml_bic", "ML + BIC")]:
        r = lancer(m, s)
        hangar(a)
        sources(a, s, r)
        n = int((r["I"] > 0.5).sum())
        a.set_title(f"{titre}\n{n} source(s) annoncée(s), score {score(s, r):.2f}".replace(".", ","))
        print(f"dur : {m} score {score(s, r):.2f}, {n} sources")
    fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, -0.06))
    fig.savefig(IMAGES / "fig_dur.png", dpi=200)
    plt.close(fig)


# ---- 3. une source cherchée : descente, BLASSO, ML + BIC ------------------------------------
def situation_1():
    return P.situation(1, TIRAGE_1, SIGMA, 100, "cercle", bruit="comptage")


def fig_descente():
    s = situation_1()
    pb = D.Probleme(s.X, P.LO, P.HI, s.m)
    u0, a0 = D._depart(s)
    r = D.descente_projetee(pb, u0, a0, trajectoire=True)
    # perte au fil des itérations : la descente est déterministe, on la rejoue avec des plafonds croissants
    hist = []
    for n in [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 20000]:
        rr = D.descente_projetee(pb, u0, a0, iter_max=n)
        hist.append((rr["iterations"], rr["perte"]))
        if rr["iterations"] < n:
            break
    res = {"z": r["p"], "I": r["I"]}
    fig = plt.figure(figsize=(5.2, 6.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.1])
    a = fig.add_subplot(gs[0])
    hangar(a)
    tr = r["trajectoire"].reshape(len(r["trajectoire"]), -1, 2)[:, 0]
    a.plot(tr[:, 0], tr[:, 1], "-", color=ESTIME, lw=1.2, alpha=0.8, label="trajectoire")
    a.plot(*tr[0], "o", color="0.3", ms=6, label="départ (hasard)")
    sources(a, s, res, "estimée")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=2, frameon=False, fontsize=9)
    a.set_title(f"{r['iterations']} itérations, score {score(s, res):.2f}".replace(".", ","))
    b = fig.add_subplot(gs[1])
    it, L = np.array(hist).T
    b.loglog(it, L, "o-", color=ESTIME, ms=4)
    b.set(xlabel="itérations", ylabel="perte L")
    fig.savefig(IMAGES / "fig_descente.png", dpi=200)
    plt.close(fig)
    print(f"descente : {r['iterations']} itérations, score {score(s, res):.2f}")


def fig_blasso():
    s = situation_1()
    S0, g = ML.setup_et_grille("cercle")
    S = S0.with_weights(1.0 / s.s)
    lam = 1.5 * np.sqrt(len(s.m))
    h = 0.05
    xs, ys = np.arange(h / 2, 10, h), np.arange(h / 2, 20, h)
    XX, YY = np.meshgrid(xs, ys)
    eta = certificate(S.whiten(s.m), lam, np.stack([XX.ravel(), YY.ravel()], 1), S).reshape(XX.shape)
    r = lancer("blasso", s)
    fig, a = plt.subplots(figsize=(5.4, 5.6), constrained_layout=True)
    im = a.pcolormesh(XX, YY, eta, cmap="viridis", shading="auto")
    k = np.unravel_index(np.argmax(eta), eta.shape)
    a.plot(XX[k], YY[k], "P", color="w", mec="k", mew=1, ms=13, zorder=9, label=f"max η = {eta.max():.0f} > 1 : on ajoute ici")
    hangar(a)
    sources(a, s, r, "résultat")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=2, frameon=False, fontsize=9)
    fig.colorbar(im, ax=a, shrink=0.8, label="η(z) à la 1re itération")
    a.set_title(f"{len(r['I'])} source, score {score(s, r):.2f}".replace(".", ","))
    fig.savefig(IMAGES / "fig_blasso.png", dpi=200)
    plt.close(fig)
    print(f"blasso : max η {eta.max():.1f}, score {score(s, r):.2f}")


def fig_mlbic():
    s = situation_1()
    S, g = ML.setup_et_grille("cercle")
    r = ML.greedy_ml(s.m, s.s, setup=S, grid=g, k_max=ML.K_MAX)
    res = {"z": np.asarray(r["z"]).reshape(-1, 2), "I": np.asarray(r["I"])}
    fig = plt.figure(figsize=(5.2, 6.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.1])
    a = fig.add_subplot(gs[0])
    hangar(a)
    sources(a, s, res, "estimée")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=2, frameon=False, fontsize=9)
    a.set_title(f"{r['K']} source, score {score(s, res):.2f}".replace(".", ","))
    b = fig.add_subplot(gs[1])
    H = r["history"]
    K = [h["K"] for h in H]
    C = [h["criterion"] for h in H]
    b.semilogy(K, C, "o-", color=ESTIME)
    b.plot(K[int(np.argmin(C))], min(C), "o", ms=12, mfc="none", mec="k")
    b.set(xlabel="nombre de sources N", ylabel="C(N)", xticks=K)
    fig.savefig(IMAGES / "fig_mlbic.png", dpi=200)
    plt.close(fig)
    print("ml_bic : C(N) =", [round(c, 1) for c in C], f"score {score(s, res):.2f}")


if __name__ == "__main__":
    fig_precision()
    fig_descente()
    fig_blasso()
    fig_mlbic()
    fig_dur()
