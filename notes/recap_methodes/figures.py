"""Figures du récapitulatif (données : comparaison_prony.json, analyse_comptage.json)."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLEU, ORANGE, AQUA, GRIS = "#257de0", "#f47230", "#00b894", "#666666"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "legend.fontsize": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": GRIS, "axes.labelcolor": "#191919",
                     "xtick.color": GRIS, "ytick.color": GRIS, "savefig.bbox": "tight", "lines.linewidth": 2})

# ---- Prony : trois seuils -------------------------------------------------------------
d = json.load(open("comparaison_prony.json"))
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2), sharey=True, constrained_layout=True)
noms = {"fixe": ("seuil fixe 0,5 %", GRIS, ":"), "5sigma": ("max(5σ, 10⁻⁸)", ORANGE, "--"),
        "bruit": ("seuil fixé par le bruit", BLEU, "-")}
for a, N in zip(ax, [2, 6]):
    for v, (lab, col, ls) in noms.items():
        r = sorted([x for x in d if x["bruit"] == "relatif" and x["N"] == N and x["seuil"] == v and x["sigma"] > 0],
                   key=lambda x: x["sigma"])
        a.plot([x["sigma"] for x in r], [x["score"] for x in r], ls=ls, color=col, marker="o", ms=4, label=lab)
    a.axhline(1, color=GRIS, lw=0.8)
    if N == 2:
        a.text(1.05e-4, 1.03, "1 = ne rien annoncer", color=GRIS, fontsize=7.5, va="bottom")
    a.set(xscale="log", title=f"Prony, {N} sources (cercle)", xlabel="bruit relatif σ")
    a.grid(alpha=0.25, lw=0.5)
ax[0].set_ylabel("score de transport (0 = parfait)")
ax[0].legend(frameon=False, loc="lower right")
fig.savefig("fig_prony_seuils.png", dpi=220)

# ---- ML + BIC et BLASSO : gaussien / comptage --------------------------------------------
d = json.load(open("analyse_comptage.json"))
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2), sharey=True, constrained_layout=True)
for a, N in zip(ax, [2, 6]):
    for m, lab, col in [("ml_bic", "ML + BIC", BLEU), ("blasso", "BLASSO", ORANGE)]:
        r = sorted([x for x in d if x["methode"] == m and x["N"] == N], key=lambda x: x["sigma"])
        s = [x["sigma"] for x in r]
        a.plot(s, [x["rel"][0] for x in r], color=col, ls="--", marker="o", ms=4, label=f"{lab}, bruit gaussien")
        a.plot(s, [x["cpt"][0] for x in r], color=col, ls="-", marker="o", ms=4, label=f"{lab}, comptage")
    a.set(xscale="log", title=f"{N} sources (cercle + grille)", xlabel="bruit relatif σ (sur le cercle)")
    a.grid(alpha=0.25, lw=0.5)
ax[0].set_ylabel("score de transport (0 = parfait)")
ax[1].legend(frameon=False, loc="upper left")
fig.savefig("fig_comptage.png", dpi=220)
print("ok")
