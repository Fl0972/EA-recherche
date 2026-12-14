"""
Figures des diapositives « méthodes » : une même situation dure à deux sources,
traitée par la descente de gradient, le BLASSO et ML + BIC.

    N = 2 sources (intensités 10 et 90, à 2,7 l'une de l'autre), source centrale I_c = 100 S,
    bruit de comptage σ = 1,6·10⁻³ (cadre du projet), 64 capteurs sur le cercle.

    images/fig_m_descente.png   trajectoires des deux sources et perte au fil des itérations
    images/fig_m_conditionnement.png   κ en fonction du rapport d'intensité x (panneau (c) de la
                                figure fig_deux_sources_fusion du rapport : 100 tirages, sans bruit)
    images/fig_m_gauss_newton.png   idem pour Gauss–Newton (annexe), perte comparée à la descente
    images/fig_m_blasso.png     η(z) avant tout ajout, puis à l'arrêt (η ≤ 1)
    images/fig_m_mlbic.png      résultat et critère C(N)
    images/fig_m_prony.png      résultat et valeurs singulières de la matrice de Hankel, seuil du bruit

    python figures_methodes.py
"""
import json

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from figures_diapo import IMAGES, ESTIME, RACINE, hangar, sources, score, SIGMA
from localisation import descente as D
from localisation import ml_bic as ML
from localisation import probleme as P
from localisation.blasso import LAMBDA_FACTEUR, MAX_ITER, sliding_frank_wolfe
from localisation.methodes import lancer
from localisation.noyau import Grid
from localisation.optimisation import certificate

# textes lisibles en projection
plt.rcParams.update({"font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15, "legend.fontsize": 14,
                     "xtick.labelsize": 13, "ytick.labelsize": 13})

N, TIRAGE, IC = 2, 3, 100          # tirage choisi : une source faible (10) près d'une forte (90)


def situation():
    return P.situation(N, TIRAGE, SIGMA, IC, "cercle", bruit="comptage")


def titre(a, r):
    n = len(r["I"])
    a.set_title(f"{n} source{'s' if n > 1 else ''} annoncée{'s' if n > 1 else ''}")


def fig_descente():
    s = situation()
    pb = D.Probleme(s.X, P.LO, P.HI, s.m)
    u0, a0 = D._depart(s)
    r = D.descente_projetee(pb, u0, a0, trajectoire=True)
    hist = []
    for n in [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]:
        rr = D.descente_projetee(pb, u0, a0, iter_max=n)
        hist.append((rr["iterations"], rr["perte"]))
        if rr["iterations"] < n:
            break
    res = {"z": np.asarray(r["p"]).reshape(-1, 2), "I": np.asarray(r["I"])}
    fig = plt.figure(figsize=(5.2, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.1])
    a = fig.add_subplot(gs[0])
    hangar(a)
    tr = r["trajectoire"].reshape(len(r["trajectoire"]), -1, 2)
    for i in range(tr.shape[1]):
        a.plot(tr[:, i, 0], tr[:, i, 1], "-", color=ESTIME, lw=1.2, alpha=0.8,
               label="trajectoires" if i == 0 else None)
        a.plot(*tr[0, i], "o", color="0.3", ms=6, label="départs (hasard)" if i == 0 else None)
    sources(a, s, res, "estimées")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, 0.03), ncol=2, frameon=False, fontsize=14,
              columnspacing=0.8, handletextpad=0.3)
    titre(a, res)
    b = fig.add_subplot(gs[1])
    it, L = np.array(hist).T
    b.loglog(it, L, "o-", color=ESTIME, ms=4)
    b.set(xlabel="itérations", ylabel="perte L")
    fig.savefig(IMAGES / "fig_m_descente.png", dpi=200)
    plt.close(fig)
    print(f"descente : {r['iterations']} itérations, score {score(s, res):.2f}")


def fig_conditionnement():
    """κ = λ_max / λ_min de JᵀJ aux vraies sources, sur les tirages enregistrés du cas à deux sources."""
    X = P.capteurs("cercle")
    kappa, vus = {}, set()
    for ligne in open(RACINE / "resultats" / "sources" / "deux_sources.jsonl", encoding="utf-8"):
        r = json.loads(ligne)
        cle = (float(r["x"]), r["tirage"])
        if r["capteurs"] != "cercle" or (r["sigma"], r["ic"]) != (0.0, 0.0) or cle in vus:
            continue
        vus.add(cle)
        z, I = np.array(r["z_vrai"], float), np.array(r["I_vrai"], float)
        d2 = ((X[:, None, :] - z[None, :, :]) ** 2).sum(-1)
        pb = D.Probleme(X, P.LO, P.HI, (I / d2).sum(1))
        kappa.setdefault(cle[0], []).append(np.linalg.cond(pb.jacobien_residu(*pb.normalise(z, I))) ** 2)
    xs = np.array(sorted(kappa))
    q1, med, q3 = np.array([np.percentile(kappa[x], [25, 50, 75]) for x in xs]).T
    fig, a = plt.subplots(figsize=(5.2, 6.0), constrained_layout=True)
    a.fill_between(xs, q1, q3, color=ESTIME, alpha=0.18, lw=0, label="quartiles")
    a.plot(xs, med, "D-", color=ESTIME, lw=2.5, ms=8, label="κ médian")
    a.plot(xs, med[xs == 10] * (xs / 10) ** 2, "k--", lw=1.5, label="pente κ ∝ x²")
    a.set(xscale="log", yscale="log", title="Le conditionnement explose",
          xlabel="rapport d'intensité x = I₁ / I₂")
    a.set_ylabel(r"$\kappa = \lambda_{\max}\ /\ \lambda_{\min}$", fontsize=17)
    a.set_xticks([1, 10, 100], ["1", "10", "100"])
    a.grid(color="#e4e4e4", lw=0.8)
    a.legend(loc="upper left", frameon=False)
    fig.savefig(IMAGES / "fig_m_conditionnement.png", dpi=200)
    plt.close(fig)
    print("conditionnement : kappa médian", dict(zip(xs.tolist(), med.round().tolist())))


def fig_gauss_newton():
    """Même cas, même départ que la descente. Le jacobien n'est évalué qu'aux points acceptés : il donne la trajectoire."""
    s = situation()
    pb = D.Probleme(s.X, P.LO, P.HI, s.m)
    u0, a0 = D._depart(s)
    tr, perte, jacobien = [], [], pb.jacobien_residu

    def jacobien_suivi(u, a):
        tr.append(pb.physique(u, a)[0].copy())
        perte.append(pb.perte(u, a))
        return jacobien(u, a)

    pb.jacobien_residu = jacobien_suivi
    r = D.gauss_newton(pb, u0, a0)
    tr = np.array(tr)
    res = {"z": r["p"], "I": r["I"]}
    hist = []
    for n in [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]:
        rr = D.descente_projetee(pb, u0, a0, iter_max=n)
        hist.append((rr["iterations"], rr["perte"]))
    violet = "#6a4fd6"                     # couleur de Gauss–Newton dans les autres figures
    fig = plt.figure(figsize=(5.2, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[2.6, 1.3])
    a = fig.add_subplot(gs[0])
    hangar(a)
    for i in range(tr.shape[1]):
        a.plot(tr[:, i, 0], tr[:, i, 1], ".-", color=violet, lw=1.2, ms=5, alpha=0.8,
               label="trajectoires" if i == 0 else None)
        a.plot(*tr[0, i], "o", color="0.3", ms=6, label="départs (hasard)" if i == 0 else None)
    sources(a, s, res, "estimées")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, 0.03), ncol=2, frameon=False, fontsize=14,
             columnspacing=0.8, handletextpad=0.3)
    titre(a, res)
    b = fig.add_subplot(gs[1])
    b.loglog(*np.array(hist).T, "o-", color=ESTIME, ms=4, label="descente")
    b.loglog(np.arange(1, len(perte)), perte[1:], "o-", color=violet, ms=4, label="Gauss–Newton")
    b.set(xlabel="itérations", ylabel="perte L")
    b.legend(frameon=False, fontsize=13)
    fig.savefig(IMAGES / "fig_m_gauss_newton.png", dpi=200)
    plt.close(fig)
    print(f"gauss-newton : {len(perte) - 1} pas, {r['iterations']} évaluations, score {score(s, res):.2f}")


def fig_blasso():
    s = situation()
    h = 0.05
    xs, ys = np.arange(h / 2, 10, h), np.arange(h / 2, 20, h)
    XX, YY = np.meshgrid(xs, ys)
    Z = np.stack([XX.ravel(), YY.ravel()], 1)
    S0, g = ML.setup_et_grille("cercle")
    S = S0.with_weights(1.0 / s.s)
    lam = LAMBDA_FACTEUR * np.sqrt(len(s.m))
    m = S.whiten(s.m)
    gw = Grid(g.xs, g.ys, g.points, g.step, S.phi(g.flat).T)
    fw = sliding_frank_wolfe(m, lam, setup=S, grid=gw, tol=1e-5, max_iter=MAX_ITER)
    # η avant tout ajout (résidu = mesures), puis à l'arrêt (résidu de la solution, avant débiaisage)
    etas = [certificate(res, lam, Z, S).reshape(XX.shape) for res in (m, m - fw["I"] @ S.phi(fw["z"]))]
    r = lancer("blasso", s)
    norme = TwoSlopeNorm(1.0, vmin=min(0.0, min(e.min() for e in etas)), vmax=etas[0].max())
    fig, ax = plt.subplots(1, 2, figsize=(6.6, 6.6), constrained_layout=True)
    for a, eta, t in zip(ax, etas, ["Au départ\nmax η = " + f"{etas[0].max():.0f}" + " : on ajoute",
                                    "Après 1 ajout\nη ≤ 1 : on s'arrête"]):
        im = a.pcolormesh(XX, YY, eta, cmap="RdBu_r", norm=norme, shading="auto", rasterized=True)
        hangar(a, lim=False)
        a.set(xlim=(-0.2, 10.2), ylim=(-0.2, 20.2), aspect="equal")
        a.set_title(t)
    k = np.unravel_index(np.argmax(etas[0]), etas[0].shape)
    ax[0].plot(XX[k], YY[k], "P", color="w", mec="k", mew=1, ms=15, ls="none", zorder=9, label="max de η")
    sources(ax[0], s, {"I": []})
    sources(ax[1], s, r, "source annoncée")
    h = {l: x for a in ax for x, l in zip(*a.get_legend_handles_labels())}
    fig.legend(h.values(), h.keys(), loc="outside lower center", ncol=3, frameon=False, columnspacing=0.8,
               handletextpad=0.3)
    cb = fig.colorbar(im, ax=ax, shrink=0.8, ticks=[0, 0.5, 1, 4, 7, 10])
    cb.ax.set_yticklabels(["0", "0,5", "1", "4", "7", "10"])
    cb.set_label("η(z)")
    fig.savefig(IMAGES / "fig_m_blasso.png", dpi=200)
    plt.close(fig)
    print(f"blasso : max η {etas[0].max():.1f} puis {etas[1].max():.4f} (min {etas[1].min():.2f}), "
          f"{fw['n_iter'] - 1} ajout(s), score {score(s, r):.2f}")


def fig_mlbic():
    s = situation()
    S, g = ML.setup_et_grille("cercle")
    r = ML.greedy_ml(s.m, s.s, setup=S, grid=g, k_max=ML.K_MAX)
    res = {"z": np.asarray(r["z"]).reshape(-1, 2), "I": np.asarray(r["I"])}
    fig = plt.figure(figsize=(5.2, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.1])
    a = fig.add_subplot(gs[0])
    hangar(a)
    sources(a, s, res, "estimées")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, 0.03), ncol=2, frameon=False, fontsize=14,
              columnspacing=0.8, handletextpad=0.3)
    titre(a, res)
    b = fig.add_subplot(gs[1])
    H = r["history"]
    K = [h["K"] for h in H]
    C = [h["criterion"] for h in H]
    b.semilogy(K, C, "o-", color=ESTIME)
    b.plot(K[int(np.argmin(C))], min(C), "o", ms=12, mfc="none", mec="k")
    b.set(xlabel="nombre de sources N", ylabel="C(N)", xticks=K)
    fig.savefig(IMAGES / "fig_m_mlbic.png", dpi=200)
    plt.close(fig)
    print("ml_bic : C(N) =", [round(c, 1) for c in C], f"score {score(s, res):.2f}")


def fig_prony():
    from localisation import prony as PR
    s = situation()
    cercle = PR.Cercle(P.CENTRE, P.RAYON, P.N_CERCLE, 0.0)
    y, sk = s.m[:P.N_CERCLE], s.s[:P.N_CERCLE]
    z, I = PR.prony_circle(y, cercle, s_bruit=sk)
    res = {"z": np.asarray(z, float).reshape(-1, 2), "I": np.asarray(I, float)}
    sv = np.linalg.svd(PR.hankel(PR.fourier_coefficients(y, cercle)), compute_uv=False)
    seuil = max(PR.RANK_PLANCHER * sv[0], PR.niveau_bruit(sk, cercle))
    fig = plt.figure(figsize=(5.2, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[3, 1.1])
    a = fig.add_subplot(gs[0])
    hangar(a)
    sources(a, s, res, "estimées")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, 0.03), ncol=2, frameon=False, fontsize=14,
              columnspacing=0.8, handletextpad=0.3)
    titre(a, res)
    b = fig.add_subplot(gs[1])
    k = np.arange(1, len(sv) + 1)
    b.semilogy(k, sv, "o-", color=ESTIME, ms=4)
    b.axhline(seuil, color="k", ls="--", lw=1, label="seuil fixé par le bruit")
    b.set(xlabel="rang de la valeur singulière (Hankel)", ylabel="valeur", xlim=(0.5, 8.5))
    b.legend(frameon=False, fontsize=14)
    fig.savefig(IMAGES / "fig_m_prony.png", dpi=200)
    plt.close(fig)
    print(f"prony : {len(I)} sources, score {score(s, res):.2f}", np.round(res["z"], 2).tolist(), np.round(res["I"], 1).tolist())


if __name__ == "__main__":
    s = situation()
    print("vraies sources :", s.z.round(2).tolist(), s.I.round(1).tolist())
    fig_descente()
    fig_conditionnement()
    fig_gauss_newton()
    fig_blasso()
    fig_mlbic()
    fig_prony()
