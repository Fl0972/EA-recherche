"""
Chiffres de la diapositive « Garanties du BLASSO » (diapo_v3.typ, annexes).

Condition de Duval et Peyré : le pré-certificat η_V (combinaison des signaux de capteurs, de plus petite
norme, qui vaut 1 en chaque source avec un gradient nul) reste-t-il sous 1 dans tout le hangar ?
Cadre du projet : noyau normalisé et divisé par le bruit, source centrale 100 × la source moyenne,
100 tirages. η_V est évalué sur un maillage du hangar (pas 0,05 m pour le cercle, 0,1 m pour la grille).

    python verif_garantie_blasso.py      (quelques minutes)
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from localisation import ml_bic as ML  # noqa: E402
from localisation import probleme as P  # noqa: E402

SIGMA, TIRAGES = 1.6e-3, 100


def maillage(h):
    X, Y = np.meshgrid(np.arange(h / 2, 10, h), np.arange(h / 2, 20, h))
    return np.stack([X.ravel(), Y.ravel()], 1)


def condition_vraie(N, tirage, capteurs, S0, Z):
    s = P.situation(N, tirage, SIGMA, 100 / N, capteurs, bruit="comptage")
    S = S0.with_weights(1.0 / s.s)
    g = S.grad(s.z)
    gamma = np.concatenate([S.phi(s.z), g[..., 0], g[..., 1]])          # 3N lignes, K colonnes
    p = np.linalg.pinv(gamma, rcond=1e-12) @ np.r_[np.ones(N), np.zeros(2 * N)]
    return max((S.phi(Z[i:i + 5000]) @ p).max() for i in range(0, len(Z), 5000)) <= 1 + 1e-6


if __name__ == "__main__":
    for capteurs, h in (("cercle", 0.05), ("grille", 0.1)):
        S0, _ = ML.setup_et_grille(capteurs)
        Z = maillage(h)
        for N in (1, 4):
            n = sum(condition_vraie(N, t, capteurs, S0, Z) for t in range(TIRAGES))
            print(f"{capteurs}, N = {N} : condition vraie dans {n} tirages sur {TIRAGES}", flush=True)
