"""
Figures nouvelles du diaporama v4 (diapo_v4.typ), faites pour la projection.

    fig_v4_eda_tep.png     état de l'art : tomographie (anneau dense de détecteurs, sources diffuses)
    fig_v4_eda_fuku.png    état de l'art : Fukushima (centrale nucléaire)
    fig_v4_eda_mobile.png  état de l'art : détecteur mobile qui s'approche des sources (Hellfeld)
    fig_v4_score.png       évaluer une reconstruction : 4 cas, appariement et décomposition du score
    fig_v4_tache.png       ouverture : une tache dans le hangar (centre, rayon, demi-droite depuis c)
    fig_v4_anneau.png      ouverture : un anneau = un point (anneaux de même signal)
    fig_v4_segment.png     ouverture : disque = anneaux = segment de points sur la demi-droite
    fig_v4_segment_seul.png  le même sans légende (slide « Et si les sources sont des taches ? »)
    fig_v4_rayon.png       ouverture : gain de χ² apporté par le rayon, face au seuil du BIC
    fig_v4_centrale.png    ouverture : fausse source créée par une source centrale étendue

Les autres figures viennent de figures_soutenance.py, figures_diapo.py et figures_methodes.py.
Les calculs des sources surfaciques reprennent figures_surfaciques.py (rapport v1).
    python figures_v4.py          (depuis n'importe où)
"""

import sys
from pathlib import Path

import matplotlib
import matplotlib.ticker
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Arc  # noqa: E402
from scipy.optimize import brentq, least_squares  # noqa: E402

ICI = Path(__file__).resolve().parent
sys.path.insert(0, str(ICI))
try:
    import pandas  # noqa: F401  (utilisé par figures_soutenance, pas ici)
except ImportError:
    import types
    sys.modules["pandas"] = types.ModuleType("pandas")
import figures_soutenance as FS  # noqa: E402  (styles, hangar, transport)

IMAGES = ICI / "images"
VRAI, ESTIME = FS.VRAI, FS.ESTIME
B, O, G = "#1f4e79", "#c55a11", "#7f7f7f"
plt.rcParams.update({"mathtext.fontset": "dejavusans"})


# ---- état de l'art : trois pictogrammes de même format -------------------------------------------
def _picto(nom, dessin):
    fig, a = plt.subplots(figsize=(4.2, 3.2))
    dessin(a)
    a.set_aspect("equal")
    a.axis("off")
    fig.savefig(IMAGES / nom, dpi=200, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def _tep(a):
    t = np.linspace(0, 2 * np.pi, 120, endpoint=False)
    a.plot(4.2 * np.cos(t), 4.2 * np.sin(t), "s", color="0.35", ms=3.2)
    from matplotlib.patches import Ellipse
    a.add_patch(Ellipse((0, 0), 5.6, 4.0, fc="#f3e6d8", ec="0.4", lw=1.5))
    rng = np.random.default_rng(3)
    for c, n in [((-1.0, 0.4), 160), ((1.1, -0.5), 110)]:
        p = np.array(c) + 0.45 * rng.standard_normal((n, 2))
        a.plot(p[:, 0], p[:, 1], ".", color=VRAI, ms=3, alpha=0.7)
    a.set(xlim=(-4.8, 4.8), ylim=(-4.8, 4.8))


def _fuku(a):
    """Centrale nucléaire : deux tours de refroidissement fumantes et un bâtiment réacteur à dôme."""
    from matplotlib.patches import Polygon, Rectangle, Wedge
    y = np.linspace(0, 1, 60)

    def tour(x0, h, w):
        demi = w * (0.5 - 0.2 * np.sin(np.pi * y * 0.92))      # profil hyperbolique
        g = np.column_stack([x0 - demi, h * y])
        d = np.column_stack([x0 + demi, h * y])[::-1]
        a.add_patch(Polygon(np.vstack([g, d]), closed=True, fc="#c9d3dc", ec="#37474f", lw=2))
        for k, (dx, dy, r) in enumerate([(0, 0.25, 0.32), (0.3, 0.55, 0.36), (0.7, 0.85, 0.42)]):
            a.add_patch(Circle((x0 + dx * w, h + dy * w), r * w, fc="#dde3e8", ec="none", zorder=1))

    tour(1.6, 3.0, 1.9)
    tour(3.9, 3.4, 2.1)
    # bâtiment réacteur : cylindre + dôme
    a.add_patch(Rectangle((5.6, 0), 1.8, 1.6, fc="#e9edf0", ec="#37474f", lw=2))
    a.add_patch(Wedge((6.5, 1.6), 0.9, 0, 180, fc="#e9edf0", ec="#37474f", lw=2))
    a.add_patch(Rectangle((7.4, 0), 1.6, 1.0, fc="#dfe5ea", ec="#37474f", lw=2))
    a.plot([-0.2, 9.4], [0, 0], color="#37474f", lw=2.5)
    a.set(xlim=(-0.3, 9.5), ylim=(-0.2, 6.2))


def _mobile(a):
    a.plot([0, 9, 9, 0, 0], [0, 0, 6, 6, 0], color="k", lw=1.3)
    z = np.array([[2.5, 4.3], [6.8, 1.8]])
    a.scatter(z[:, 0], z[:, 1], s=200, facecolors="none", edgecolors=VRAI, lw=3, zorder=5)
    s = np.linspace(0, 1, 200)
    x = 0.6 + 7.8 * s
    y = 3 + 1.6 * np.sin(2 * np.pi * s * 1.05 + 0.2)
    a.plot(x, y, "--", color=ESTIME, lw=2)
    a.annotate("", xy=(x[-1], y[-1]), xytext=(x[-8], y[-8]),
               arrowprops=dict(arrowstyle="-|>", color=ESTIME, lw=2))
    a.plot(x[0], y[0], "o", color=ESTIME, ms=10, mec="k")
    a.set(xlim=(-0.3, 9.3), ylim=(-0.3, 6.3))


def fig_eda():
    _picto("fig_v4_eda_tep.png", _tep)
    _picto("fig_v4_eda_fuku.png", _fuku)
    _picto("fig_v4_eda_mobile.png", _mobile)


# ---- évaluer une reconstruction ------------------------------------------------------------------
def fig_score():
    z = np.array([[2.0, 16.0], [7.5, 15.0], [3.0, 5.0], [8.0, 4.0]])
    I = np.array([40.0, 25.0, 20.0, 15.0])
    d = 0.03
    cas = [("presque parfait", z + d, I),
           ("une source manquée,\nune en trop", np.vstack([z[:3] + d, [[3.5, 11.5]]]), I),
           ("la plus forte décalée\nde 0,8 m", np.vstack([z[0] + [0.8, 0], z[1:] + d]), I),
           ("rien annoncé", np.zeros((0, 2)), np.zeros(0))]
    coul = {"manqué": VRAI, "en trop": ESTIME, "déplacement": "#7570b3"}
    fig = plt.figure(figsize=(17, 7.2))
    gs = fig.add_gridspec(2, 4, height_ratios=[5, 1.0], hspace=0.0, wspace=0.05)
    for k, (titre, ze, Ie) in enumerate(cas):
        a = fig.add_subplot(gs[0, k])
        FS.hangar(a)
        t = FS.transport(z, I, ze, Ie, FS.R)
        for i, j in zip(*np.nonzero(t["plan"] > 1e-9)):
            a.plot([z[i, 0], ze[j, 0]], [z[i, 1], ze[j, 1]], color="k", lw=1.5, zorder=8)
        FS.vraies(a, z, I)
        FS.estimees(a, ze, Ie)
        a.set_title(titre, fontsize=18)
        b = fig.add_subplot(gs[1, k])
        parts = [("manqué", t["manque"]), ("en trop", t["inutile"]), ("déplacement", t["deplacement"])]
        x0 = 0
        for nom, v in parts:
            b.barh(0, v, left=x0, color=coul[nom], height=0.55)
            x0 += v
        b.set_xlim(0, 1.05)
        b.set_ylim(-0.6, 1.1)
        b.axvline(1, color="k", ls=":", lw=1.2)
        b.text(1.0, -0.55, "1", ha="center", va="top", fontsize=14)
        b.text(0.5, 0.62, f"score = {FS.virg(t['score'])}", ha="center", fontsize=21, weight="bold")
        b.axis("off")
    h = [plt.Line2D([], [], marker="o", ls="none", mfc="none", mec=VRAI, mew=3, ms=13, label="vraies sources"),
         plt.Line2D([], [], marker="X", ls="none", color=ESTIME, mec="k", ms=14, label="sources annoncées"),
         plt.Line2D([], [], color="k", lw=1.5, label="appariement")]
    h += [matplotlib.patches.Patch(color=c, label=n) for n, c in coul.items()]
    fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.04), fontsize=16)
    fig.savefig(IMAGES / "fig_v4_score.png", dpi=200)
    plt.close(fig)


# ---- une tache dans le hangar --------------------------------------------------------------------
def fig_tache():
    fig, a = plt.subplots(figsize=(7, 7))
    FS.hangar(a, etoile=30)
    c = np.array(FS.P.CENTRE, float)
    z0, rho = np.array([3.0, 16.0]), 1.6
    u = (z0 - c) / np.linalg.norm(z0 - c)
    fin = c + u * 11.18
    a.plot([c[0], fin[0]], [c[1], fin[1]], ":", color=G, lw=1.6, zorder=2)
    for r in np.linspace(rho, 0.05, 30):   # profil en cloche : plus dense au centre
        a.add_patch(Circle(z0, r, color=O, alpha=0.06, lw=0, zorder=3))
    a.add_patch(Circle(z0, rho, fill=False, ec=O, lw=2, zorder=4))
    a.plot(*z0, "+", color="k", ms=14, mew=2.2, zorder=5)
    a.annotate("", z0 + [rho, 0], z0, arrowprops=dict(arrowstyle="<->", color="k", lw=1.4), zorder=6)
    a.text(z0[0] + rho / 2, z0[1] + 0.3, "ρ", fontsize=18, ha="center")
    a.text(z0[0] - 0.3, z0[1] - 0.5, "$z_0$", fontsize=18, ha="right", va="top")
    a.text(z0[0] + rho + 0.5, z0[1] - 1.6, "tache,\nintensité M", fontsize=17, color=O, ha="left", va="top")
    pts = np.array([[7.5, 5.0], [8.2, 9.0]])
    FS.vraies(a, pts, np.array([20.0, 15.0]))
    a.text(7.5, 3.4, "sources\nponctuelles", fontsize=15, color=VRAI, ha="center", va="top")
    a.text(c[0] + 0.6, c[1] - 1.2, "c", fontsize=18)
    fig.savefig(IMAGES / "fig_v4_tache.png", dpi=200)
    plt.close(fig)


# ---- sources surfaciques (d'après figures_surfaciques.py, polices de projection) -----------------
def lam(A, rho, R):
    q = R**2 + A**2 - rho**2
    return (q - np.sqrt(q * q - 4 * R * R * A * A)) / (2 * A * A)


def capteurs(ax, R, n=32, arc=None):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    if arc is not None:
        th = th[(np.cos(th) > arc)]
        ax.add_patch(Arc((0, 0), 2 * R, 2 * R, theta1=-np.degrees(np.arccos(arc)),
                         theta2=np.degrees(np.arccos(arc)), color="k", lw=1.6))
    else:
        ax.add_patch(Circle((0, 0), R, fill=False, ec="k", lw=1.6))
    ax.plot(R * np.cos(th), R * np.sin(th), "s", ms=6, color="k")


def fig_anneau():
    R = 10
    fig, ax = plt.subplots(figsize=(7, 7))
    capteurs(ax, R)
    u = np.array([np.cos(0.5), np.sin(0.5)])
    ap = 7.0
    ax.plot([0, u[0] * R], [0, u[1] * R], ":", color=G, lw=1.4)
    ax.plot(0, 0, "*", ms=22, color="gold", mec="k")
    ax.text(0.4, -1.3, "c", fontsize=18)
    cols = plt.cm.Blues(np.linspace(0.45, 0.95, 4))
    for k, rho in enumerate([1.0, 2.0, 3.0, 3.8]):
        A = brentq(lambda A: lam(A, rho, R) * A - ap, 0.3, R - rho - 1e-7)
        ax.add_patch(Circle(A * u, rho, fill=False, ec=cols[k], lw=2.6))
        ax.plot(*(A * u), "+", color=cols[k], ms=12, mew=2.2)
    ax.plot(*(ap * u), "o", color=O, ms=13, zorder=5)
    ax.text(-7.6, -4.2, "4 anneaux,\nmême signal aux capteurs", color=B, fontsize=17)
    ax.annotate("= un point, un peu\nplus loin de c,\nun peu plus intense", ap * u, (-1.5, -8.2), color=O,
                fontsize=17, arrowprops=dict(arrowstyle="->", color=O, lw=1.6))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-R * 1.08, R * 1.08)
    ax.set_ylim(-R * 1.08, R * 1.08)
    fig.savefig(IMAGES / "fig_v4_anneau.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig_segment(legende=True, nom="fig_v4_segment.png"):
    R, A, rho = 10.0, 6.2, 3.6
    fig, ax = plt.subplots(figsize=(9, 5.4))
    capteurs(ax, R, n=48, arc=0.55)
    ax.plot([0, R], [0, 0], ":", color=G, lw=1.4)
    ax.plot(0, 0, "*", ms=22, color="gold", mec="k")
    ax.text(-0.2, -1.0, "c", fontsize=18)
    qs = np.linspace(0, rho**2, 8)[1:]
    cm = plt.cm.viridis(np.linspace(0, 0.9, len(qs)))
    for q, col in zip(qs, cm):
        r = np.sqrt(q)
        ax.add_patch(Circle((A, 0), r, fill=False, ec=col, lw=2.4))
        ax.plot(lam(A, r, R) * A, 0, "o", color=col, ms=10, mec="k", mew=0.6, zorder=6)
    ax.plot(A, 0, "+", color="k", ms=14, mew=2.2, zorder=7)
    ax.text(A - 0.15, -0.75, "$z_0$", fontsize=18, ha="right")
    nu = np.linspace(0, rho**2, 400)
    ms = np.mean(lam(A, np.sqrt(nu), R)) * A
    ax.annotate("point apparent", (ms, 0.25), (ms - 1.2, rho + 0.6), color=O, fontsize=17, ha="center",
                arrowprops=dict(arrowstyle="->", color=O, lw=1.8), zorder=8)
    if legende:
        ax.text(A - 2.4, -rho - 0.85, "chaque anneau  ↦  un point de la demi-droite", fontsize=16, ha="center", color="0.2")
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-0.8, R + 0.6)
    ax.set_ylim(-rho - 1.3, rho + 1.3)
    fig.savefig(IMAGES / nom, dpi=200, bbox_inches="tight")
    plt.close(fig)


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)


def fig_rayon():
    R, S, K = np.sqrt(125.0), 100.0, 64
    s = R * np.exp(1j * 2 * np.pi * np.arange(K) / K)
    aexp = 1 / (1.6e-3**2 * 50 * S / R**2)
    disk = lambda a, M, rho: M / rho**2 * np.log(np.abs(s - a)**2 / (np.abs(s - a)**2 - rho**2))  # noqa: E731
    point = lambda a, M: M / np.abs(s - a)**2  # noqa: E731
    fig, ax = plt.subplots(figsize=(7.5, 5))
    rhos = np.array([0.25, 0.35, 0.5, 0.7, 1, 1.4, 2])
    for A, col in [(2, "#9ecae1"), (5, "#4292c6"), (8, B)]:
        d = []
        for rho in rhos:
            y = disk(1j * A, S, rho)
            w = 1 / np.sqrt((1e4 / R**2 + y) / aexp)
            r = least_squares(lambda p: (point(p[0] + 1j * p[1], p[2]) - y) * w, [0, A, S],
                              xtol=1e-15, ftol=1e-15, gtol=1e-15)
            d.append(np.sum(r.fun**2))
        ax.loglog(rhos, d, "o-", color=col, ms=6, lw=2.6, label=f"tache à {A} m de c")
    ax.axhline(np.log(K), color=O, ls="--", lw=2)
    ax.text(0.26, np.log(K) * 1.8, "seuil du BIC : une source de plus", color=O, fontsize=15)
    ax.fill_between([0.2, 2.3], 1e-15, np.log(K), color=G, alpha=0.08, lw=0)
    ax.set_ylim(1e-14, 200)
    ax.set_xlim(0.22, 2.3)
    ax.set_xlabel("rayon de la tache ρ (m)", fontsize=16)
    ax.set_ylabel("gain de χ² dû au rayon", fontsize=16)
    ax.set_xticks([0.25, 0.5, 1, 2])
    ax.set_xticklabels(["0,25", "0,5", "1", "2"])
    ax.minorticks_off()
    ax.tick_params(labelsize=14)
    ax.legend(fontsize=14, frameon=False, loc="lower right")
    _style(ax)
    fig.savefig(IMAGES / "fig_v4_rayon.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig_centrale():
    R, S = np.sqrt(125.0), 100.0
    fig, ax = plt.subplots(figsize=(7.5, 5))
    rcs = np.array([0.1, 0.25, 0.5, 0.75, 1, 1.5, 2])
    for lab, Ic, col in [("1 source cherchée", 1e4, B), ("4 sources cherchées", 2500.0, O)]:
        fs = [(Ic / rc**2 * np.log(R**2 / (R**2 - rc**2)) - Ic / R**2) * R**2 / S * 100 for rc in rcs]
        ax.plot(rcs, fs, "o-", color=col, ms=6, lw=2.6, label=lab)
    ax.set_xlabel("rayon de la source centrale (m)", fontsize=16)
    ax.set_ylabel("fausse source au centre\n(% du plutonium cherché)", fontsize=16)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:g}".replace(".", ",")))
    ax.tick_params(labelsize=14)
    ax.legend(fontsize=14, frameon=False)
    ax.grid(alpha=0.3)
    _style(ax)
    fig.savefig(IMAGES / "fig_v4_centrale.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig_eda()
    fig_score()
    fig_tache()
    fig_anneau()
    fig_segment()
    fig_segment(legende=False, nom="fig_v4_segment_seul.png")
    fig_rayon()
    fig_centrale()
