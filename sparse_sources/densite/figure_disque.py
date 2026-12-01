import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from calculs_disque import capteurs, disque, bruit, meilleur_point, C, R
M, sigma = 20.0, 1e-3
rhos = np.geomspace(0.1, 2.0, 14)
fig, ax = plt.subplots(figsize=(6.4, 3.8))
for geo, ls in [('cercle', '-'), ('grille', '--')]:
    S, H = capteurs(geo); K = len(S)
    for ra, col in [(3, 'C0'), (6, 'C1')]:
        a = C + ra*np.array([0.6, 0.8]); lam = []
        for rho in rhos:
            y = disque(S, H, a, M, rho); s = bruit(S, H, sigma, y)
            kap = (rho**2/2)/(R**2-ra**2)
            lam.append(max(meilleur_point(S, H, y, s, C+(1+kap)*ra*np.array([0.6,0.8]), (1+kap)*M)[1], 1e-16))
        ax.loglog(rhos, lam, ls, color=col, marker='o', ms=3, label=f"{'cercle (64)' if geo=='cercle' else 'cercle + grille (576)'}, |a| = {ra}")
    ax.axhline(np.log(K), color='gray', ls=ls, lw=0.8)
ax.text(0.105, 25, 'seuils de décision log K', color='gray', fontsize=8)
ax.set_xlabel('rayon du disque ρ (m)'); ax.set_ylabel('Δχ² attendu (λ)')
ax.set_ylim(1e-15, 1e6); ax.legend(fontsize=7, loc='lower right'); ax.grid(alpha=.3, which='both', lw=.3)
fig.tight_layout(); fig.savefig('delta_chi2_disque.png', dpi=200)
print('ok')
