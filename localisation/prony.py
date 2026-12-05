"""
Méthode de Prony (matrix pencil), à partir de capteurs équirépartis sur un cercle
de centre c et de rayon R. Elle n'utilise QUE les capteurs du cercle.

Avec z_i = x_i − c (en complexe), ρ_i = |z_i| < R, le noyau de Poisson donne pour
les coefficients de Fourier de t ↦ Φ(c + R e^{it}) :

    c_n = Σ_i w_i u_i^n   (n ≥ 0),   u_i = conj(z_i) / R,   w_i = I_i / (R² − ρ_i²)

C'est une somme d'exponentielles : le rang de la matrice de Hankel [c_{j+k}] donne
N, ses « valeurs propres de pencil » donnent les u_i, puis les w_i par moindres
carrés. Exact sans bruit ; très sensible au bruit (les c_n décroissent comme (ρ/R)^n).

Étapes :
    1. FFT des mesures             → c_0, ..., c_L
    2. SVD de la matrice de Hankel → N (rang) et sous-espace signal. Une valeur singulière
       compte si elle dépasse le niveau que le bruit seul peut atteindre : on simule le bruit
       des capteurs (écarts types σ_k estimés à partir des mesures), on construit sa matrice
       de Hankel et on prend le quantile 99 % de sa plus grande valeur singulière. Par
       l'inégalité de Weyl, la (N+1)-ième valeur singulière de H (signal + bruit) est sous ce
       niveau 99 fois sur 100 : le bruit seul ne crée pas de fausse source.
    3. invariance par décalage     → pôles u_i
    4. moindres carrés Vandermonde → poids w_i (colonnes normalisées ; les pôles hors du
       disque, dus au repliement, sont écartés après ce calcul)
    5. retour aux variables physiques : x_i = c + R conj(u_i),  I_i = w_i (R² − ρ_i²)
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import probleme as P

RANK_PLANCHER = 1e-12     # seuil relatif minimal (sans bruit) : 1e-8 coupait des sources réelles
QUANTILE_BRUIT = 0.99     # seuil = quantile 99 % de la plus grande valeur singulière du bruit seul
N_SIMU = 200              # tirages de bruit simulés pour ce quantile


@dataclass(frozen=True)
class Cercle:
    """n capteurs s_k = center + radius (cos t_k, sin t_k), t_k = t0 + 2π k / n."""
    center: np.ndarray
    radius: float
    n: int
    t0: float = 0.0


def fourier_coefficients(y: np.ndarray, sensors: Cercle) -> np.ndarray:
    """c_0, ..., c_{K/2 − 1} par FFT ; exp(−i n t0) compense l'angle du premier capteur."""
    K = sensors.n
    n = np.arange(K // 2)
    c = np.fft.fft(y)[: K // 2] / K
    return c * np.exp(-1j * n * sensors.t0)


def hankel(c: np.ndarray) -> np.ndarray:
    """Matrice de Hankel H[j, k] = c_{j+k} (dernier axe), de taille (L − M + 1) × (M + 1), M = L // 2."""
    L = c.shape[-1] - 1
    M = L // 2
    return np.stack([c[..., j: j + M + 1] for j in range(L - M + 1)], axis=-2)


def niveau_bruit(s_k: np.ndarray, sensors: Cercle, quantile: float = QUANTILE_BRUIT,
                 n_simu: int = N_SIMU, graine: int = 0) -> float:
    """
    Plus grande valeur singulière de la matrice de Hankel du bruit seul (quantile ``quantile``),
    le bruit du capteur k étant gaussien d'écart type s_k. Tirages reproductibles (graine fixe).
    """
    E = np.random.default_rng(graine).standard_normal((n_simu, sensors.n)) * s_k
    c = np.fft.fft(E, axis=-1)[:, : sensors.n // 2] / sensors.n
    s1 = np.linalg.svd(hankel(c), compute_uv=False)[:, 0]
    return float(np.quantile(s1, quantile))


def estimate_rank(singular_values: np.ndarray, rank_tol: float, niveau: float = 0.0) -> int:
    """Nombre de valeurs singulières au-dessus de max(rank_tol × s_max, niveau) (= nombre de sources)."""
    return int(np.sum(singular_values > max(rank_tol * singular_values[0], niveau)))


def prony_circle(y: np.ndarray, sensors: Cercle, n_sources: int | None = None,
                 rank_tol: float = RANK_PLANCHER, s_bruit: np.ndarray | None = None):
    """
    Reconstruit les sources à partir des mesures y (K,) d'un cercle de capteurs.
    n_sources : nombre de sources imposé, ou None pour l'estimer par le rang.
    rank_tol : seuil relatif minimal (× plus grande valeur singulière).
    s_bruit : écarts types (K,) du bruit des capteurs ; None = pas de bruit.
    Renvoie (positions (n, 2), intensités (n,)) ; les solutions non physiques
    (hors du cercle ou d'intensité ≤ 0) sont écartées.
    """
    # 1. Coefficients de Fourier et matrice de Hankel H[j, k] = c_{j+k}
    c = fourier_coefficients(y, sensors)
    L = len(c) - 1
    H = hankel(c)

    # 2. Nombre de sources et sous-espace signal
    U, s, _ = np.linalg.svd(H)
    if n_sources is None:
        niveau = niveau_bruit(np.asarray(s_bruit, float), sensors) if s_bruit is not None else 0.0
        N = estimate_rank(s, rank_tol, niveau)
    else:
        N = n_sources
    if N == 0:
        return np.zeros((0, 2)), np.zeros(0)
    # 3. Pôles u_i : valeurs propres du décalage restreint au sous-espace signal
    Us = U[:, :N]
    u = np.linalg.eigvals(np.linalg.pinv(Us[:-1]) @ Us[1:])

    # 4. Poids w_i : c_n = Σ_i w_i u_i^n par moindres carrés. Les pôles hors du disque
    #    (|u| > 1) viennent du repliement dû au nombre fini de capteurs : on les garde ici,
    #    car ils absorbent ce repliement, et on ne les écarte qu'à l'étape 5. Leurs colonnes
    #    u^n peuvent atteindre 10^15 : on normalise chaque colonne, sinon celles des vraies
    #    sources paraissent nulles à la précision machine et leurs poids sont mis à 0.
    V = u[None, :] ** np.arange(L + 1)[:, None]
    norme = np.linalg.norm(V, axis=0)
    w = (np.linalg.lstsq(V / norme, c, rcond=None)[0] / norme).real
    dedans = np.abs(u) < 1
    u, w = u[dedans], w[dedans]
    if len(u) == 0:
        return np.zeros((0, 2)), np.zeros(0)

    # 5. Retour aux positions et intensités
    z = np.conj(u) * sensors.radius
    intensities = w * (sensors.radius**2 - np.abs(z) ** 2)
    positions = sensors.center + np.stack([z.real, z.imag], axis=-1)

    keep = intensities > 1e-9 * np.abs(intensities).max()
    return positions[keep], intensities[keep]


def estimer(sit: P.Situation) -> dict:
    """Prony sur les 64 capteurs du cercle, N estimé (seuil de rang fixé par le bruit des capteurs)."""
    cercle = Cercle(P.CENTRE, P.RAYON, P.N_CERCLE, 0.0)
    s_bruit = sit.s[:P.N_CERCLE] if sit.sigma > 0 else None
    z, I = prony_circle(sit.m[:P.N_CERCLE], cercle, s_bruit=s_bruit)
    return {"z": np.asarray(z, float).reshape(-1, 2), "I": np.asarray(I, float)}
