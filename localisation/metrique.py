"""
Mesure de l'erreur d'une reconstruction.

1. Fusion : les sources estimées distantes de moins de δ (0,1 par défaut) sont fusionnées
   (regroupement hiérarchique à lien simple ; intensité = somme, position = barycentre
   pondéré), et de même les vraies sources. Une source coupée en deux morceaux voisins
   n'est donc pas une erreur.
2. Appariement hongrois entre sources (fusionnées) estimées et vraies.
3. Indicateurs, pour les N' vraies sources fusionnées :
   - d_i = ||ẑ_i − z_i|| ≤ 5, r_i = |Î_i − I_i| / I_i ≤ 1 ; source manquée = (5, 1) ;
   - taux de détection : part des vraies sources avec d_i < seuil (0,1 par défaut, le
     « rayon de tolérance ») ;
   - précision : d_i et r_i moyens sur les seules sources détectées ;
   - masse parasite : intensité des sources estimées non appariées, rapportée à S ;
   - score global E = (1/N') Σ (0,75 d_i + 0,25 r_i) : une source manquée ajoute 4/N'.
"""

from __future__ import annotations

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.optimize import linear_sum_assignment

DELTA = 0.1              # rayon de fusion
SEUIL = 0.1              # rayon de tolérance de la détection
D_MAX, R_MAX = 5.0, 1.0  # plafonds de d_i et r_i
ALPHA, BETA = 0.75, 0.25


def fusion(z, I, delta: float = DELTA):
    """Fusionne les sources à moins de δ (lien simple) : intensité = somme, position = barycentre."""
    z = np.asarray(z, float).reshape(-1, 2)
    I = np.asarray(I, float).reshape(-1)
    if delta <= 0 or len(I) <= 1:
        return z, I
    lab = fcluster(linkage(z, "single"), t=delta, criterion="distance")
    zs, Is = [], []
    for k in np.unique(lab):
        sel = lab == k
        w = np.clip(I[sel], 0, None)
        Is.append(I[sel].sum())
        zs.append(w @ z[sel] / w.sum() if w.sum() > 0 else z[sel].mean(0))
    return np.array(zs).reshape(-1, 2), np.array(Is)


def erreur(z, I, z_est, I_est, delta: float = DELTA, seuil: float = SEUIL) -> dict:
    """
    Indicateurs d'un tirage (vraies sources z, I ; estimées z_est, I_est). Renvoie :
    E, detection, d_det, r_det (précision), masse_parasite, d_moy, r_moy, d_max,
    n_est (nombre brut de sources estimées), n_fusion, N_fusion, fausses, d (par vraie source).
    """
    zt, It = fusion(z, I, delta)
    ze, Ie = fusion(z_est, I_est, delta)
    N, n = len(zt), len(ze)
    d = np.full(N, D_MAX)
    r = np.full(N, R_MAX)
    apparie = np.zeros(n, bool)
    if n and N:
        C = np.linalg.norm(zt[:, None] - ze[None], axis=-1)
        a, b = linear_sum_assignment(C)
        d[a] = np.minimum(C[a, b], D_MAX)
        r[a] = np.minimum(np.abs(Ie[b] - It[a]) / It[a], R_MAX)
        apparie[b] = True
    S = float(np.sum(I))
    det = d < seuil
    return {"E": float(np.mean(ALPHA * d + BETA * r)),
            "detection": float(det.mean()) if N else np.nan,
            "d_det": float(d[det].mean()) if det.any() else np.nan,
            "r_det": float(r[det].mean()) if det.any() else np.nan,
            "masse_parasite": float(np.clip(Ie[~apparie], 0, None).sum() / S) if S > 0 else 0.0,
            "d_moy": float(d.mean()), "r_moy": float(r.mean()), "d_max": float(d.max()),
            "n_est": int(len(np.asarray(I_est).reshape(-1))), "n_fusion": n, "N_fusion": N,
            "fausses": int(n - apparie.sum()), "d": d}


# ---- transport optimal non équilibré (norme de Kantorovich–Rubinstein) -------------------
R_TRANSPORT = 0.5        # coût de création / destruction d'une unité d'intensité ; tolérance 2R = 1


def transport(z, I, z_est, I_est, R: float = R_TRANSPORT) -> dict:
    """
    Écart E_R entre les vraies sources μ = Σ I_k δ_{z_k} et la reconstruction μ̂ = Σ Î_j δ_{ẑ_j} :

        E_R = min_{γ ≥ 0} Σ γ_kj |z_k − ẑ_j| + R (Σ I_k − Σ γ) + R (Σ Î_j − Σ γ),
        sous Σ_j γ_kj ≤ I_k et Σ_k γ_kj ≤ Î_j.

    Déplacer une unité d'intensité coûte la distance parcourue, la créer ou la détruire coûte R :
    apparier deux sources n'est avantageux que si elles sont à moins de 2R. Comme le terme
    constant R (Σ I + Σ Î) ne dépend pas de γ, on minimise Σ γ_kj (|z_k − ẑ_j| − 2R) : un petit
    programme linéaire, résolu exactement. Les intensités estimées négatives sont mises à 0.

    Renvoie, tout étant rapporté à R Σ I_k (0 : reconstruction parfaite ; 1 : rien trouvé) :
        score         E_R / (R Σ I)
        deplacement   Σ γ |z − ẑ| / (R Σ I)     (erreur de position, pondérée par l'intensité)
        manque        (Σ I − Σ γ) / Σ I          (part du plutonium manquée)
        inutile       (Σ Î − Σ γ) / Σ I          (intensité estimée en trop, en part de Σ I)
        distance      Σ γ |z − ẑ| / Σ γ          (distance moyenne de la masse appariée)
        plan          γ, matrice (N, N̂) de l'intensité appariée entre vraies sources et estimées
    """
    from scipy.optimize import linprog

    z = np.asarray(z, float).reshape(-1, 2)
    I = np.clip(np.asarray(I, float).reshape(-1), 0, None)
    ze = np.asarray(z_est, float).reshape(-1, 2)
    Ie = np.clip(np.asarray(I_est, float).reshape(-1), 0, None)
    S, Se = float(I.sum()), float(Ie.sum())
    flux, depl = 0.0, 0.0
    gamma = np.zeros((len(I), len(Ie)))
    if len(I) and len(Ie) and S > 0 and Se > 0:
        D = np.linalg.norm(z[:, None] - ze[None], axis=-1)          # (N, N̂)
        utile = D < 2 * R                                           # seules paires avantageuses
        if utile.any():
            n, m = D.shape
            A = np.zeros((n + m, n * m))
            for k in range(n):
                A[k, k * m:(k + 1) * m] = 1                         # Σ_j γ_kj ≤ I_k
            for j in range(m):
                A[n + j, j::m] = 1                                  # Σ_k γ_kj ≤ Î_j
            bornes = [(0, None) if u else (0, 0) for u in utile.ravel()]
            res = linprog((D - 2 * R).ravel(), A_ub=A, b_ub=np.r_[I, Ie], bounds=bornes,
                          method="highs")
            g = res.x
            flux, depl = float(g.sum()), float(g @ D.ravel())
            gamma = g.reshape(n, m)
    E = depl + R * (S - flux) + R * (Se - flux)
    return {"score": E / (R * S), "deplacement": depl / (R * S), "manque": (S - flux) / S,
            "inutile": (Se - flux) / S, "distance": depl / flux if flux > 0 else np.nan,
            "plan": gamma}
