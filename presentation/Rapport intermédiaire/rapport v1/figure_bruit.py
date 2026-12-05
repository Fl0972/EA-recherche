"""
Figure « Où est le bruit ? » (images/fig_bruit_carte.png), cadre du projet (bruit de comptage σ = 1,6·10⁻³, I_c = 50 S).

Bruit de comptage (localisation/probleme.py) : exposition a = 1 / (σ² Y_REF), variance du capteur k
égale à (signal reçu) / a.
(a) Écart type du bruit σ_k de chaque capteur, sans autre source que la source centrale :
    σ_k = sqrt(I_c / |s_k − c|² / a).
(b, c) Précision de localisation atteignable pour UNE source d'intensité I = 25 (S / 4) placée
    en z, avec le cercle seul puis le cercle + la grille : borne de Cramér–Rao sur la position,
    sqrt(Var x + Var y), paramètres (x, y, I), bruit σ_k = sqrt((I_c / |s_k − c|² + I / |s_k − z|²) / a).
    Aucune méthode n'est lancée : c'est une propriété des mesures, pas d'un algorithme.

    python figure_bruit.py          (depuis le dossier rapport v1)
"""

import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

ICI = Path(__file__).resolve().parent
RACINE = ICI.parents[2]
sys.path.insert(0, str(RACINE))
from localisation import probleme as P  # noqa: E402

SIGMA, IC, I = 1.6e-3, 50 * P.S_TOTAL, 25.0
A = 1.0 / (SIGMA**2 * P.Y_REF)                           # exposition (coups par unité de signal)


def precision(X, Z):
    """Borne de Cramér–Rao sur la position (écart type, en unités du hangar) en chaque point de Z."""
    d = X[None, :, :] - Z[:, None, :]                    # (P, K, 2) : s_k − z
    r2 = (d ** 2).sum(-1)
    mu = I / r2                                          # signal de la source
    sk = np.sqrt((IC / ((X - P.CENTRE) ** 2).sum(1)[None, :] + mu) / A)
    g = np.concatenate([2 * I * d / r2[..., None] ** 2, (1 / r2)[..., None]], -1) / sk[..., None]
    F = np.einsum("pki,pkj->pij", g, g)                  # information de Fisher (P, 3, 3)
    Finv = np.linalg.inv(F)
    return np.sqrt(Finv[:, 0, 0] + Finv[:, 1, 1])


h = 0.05
xs = np.arange(P.LO[0] + h / 2, P.HI[0], h)
ys = np.arange(P.LO[1] + h / 2, P.HI[1], h)
XX, YY = np.meshgrid(xs, ys)
Z = np.stack([XX.ravel(), YY.ravel()], 1)
cartes = {}
for nom in ["cercle", "grille"]:
    X = P.capteurs(nom)
    cartes[nom] = np.concatenate([precision(X, Z[i:i + 4000]) for i in range(0, len(Z), 4000)]).reshape(XX.shape)
    c = cartes[nom]
    print(f"{nom} : précision médiane {np.median(c):.3g}, au centre {c[len(ys) // 2, len(xs) // 2]:.3g}, "
          f"min {c.min():.2g}, max {c.max():.3g}, part > 0,1 : {np.mean(c > 0.1):.0%}")

# ---- figure ------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "legend.fontsize": 8.5,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight"})
fig, ax = plt.subplots(1, 3, figsize=(11, 4.4), constrained_layout=True)
cadre = dict(color="k", lw=1)

# (a) bruit de chaque capteur
X = P.capteurs("grille")   # les 64 premiers sont ceux du cercle
sk = np.sqrt(IC / ((X - P.CENTRE) ** 2).sum(1) / A)
a = ax[0]
sc = a.scatter(X[:, 0], X[:, 1], c=sk, s=9, cmap="Oranges", norm=LogNorm(1e-2, sk.max()), edgecolors="none")
a.plot(*P.CENTRE, marker="*", ms=11, color="k", ls="none")
fig.colorbar(sc, ax=a, shrink=0.75, label="écart type du bruit σ_k")
a.set_title("(a) Bruit de chaque capteur")

# (b, c) précision atteignable
norm = LogNorm(1e-3, 1)
for a, nom, titre in [(ax[1], "cercle", "(b) Précision atteignable, cercle seul"),
                      (ax[2], "grille", "(c) Précision atteignable, cercle + grille")]:
    im = a.pcolormesh(XX, YY, np.clip(cartes[nom], 1e-3, 1), cmap="Blues", norm=norm, shading="auto")
    cs = a.contour(XX, YY, cartes[nom], levels=[0.01, 0.1], colors="k", linewidths=0.8,
                   linestyles=[":", "--"])
    a.clabel(cs, fmt=lambda v: f"{v:g}".replace(".", ","), fontsize=7.5)
    Xs = P.capteurs(nom)
    a.plot(Xs[:, 0], Xs[:, 1], ".", color="0.55", ms=2)
    a.plot(*P.CENTRE, marker="*", ms=11, color="k", ls="none")
    a.set_title(titre)
fig.colorbar(im, ax=ax[1:], shrink=0.75, label="écart type de la position (unités du hangar)")

for a in ax:
    a.plot([0, 10, 10, 0, 0], [0, 0, 20, 20, 0], **cadre)
    a.set(xlim=(-6.6, 16.6), ylim=(-1.6, 21.6), aspect="equal", xticks=[-5, 0, 5, 10, 15], yticks=[0, 5, 10, 15, 20])
    for s in ("top", "right"):
        a.spines[s].set_visible(False)

fig.savefig(ICI / "images" / "fig_bruit_carte.png", dpi=220)
print("images/fig_bruit_carte.png écrite")
