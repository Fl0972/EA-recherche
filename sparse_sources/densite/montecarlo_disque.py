import numpy as np
from scipy.optimize import least_squares
from calculs_disque import capteurs, disque, point, bruit, C, R
rng = np.random.default_rng(0)
M, sigma = 20.0, 1e-3
def ajuste(S, H, y, s, th0, modele):
    if modele == 'point':
        f = lambda th: (point(S, H, th[:2], th[2]) - y)/s
        lb, ub = [-np.inf]*3, [np.inf]*3
    else:
        f = lambda th: (disque(S, H, th[:2], th[2], th[3]) - y)/s
        lb, ub = [-np.inf]*3+[0.0], [np.inf]*3+[3.0]
    r = least_squares(f, th0, bounds=(lb, ub), x_scale='jac')
    return r.x, (r.fun**2).sum()
print("géométrie | |a| | rho | disque choisi (BIC) | rho estimé (médiane) | écart-type rho")
for geo, ra, rho in [('cercle', 6, 1.0), ('cercle', 6, 2.0), ('grille', 3, 0.25), ('grille', 3, 0.5), ('grille', 6, 1.0)]:
    S, H = capteurs(geo); K = len(S)
    a = C + ra*np.array([0.6, 0.8])
    y0 = disque(S, H, a, M, rho)
    choix, rhos = [], []
    for t in range(20):
        s = bruit(S, H, sigma, y0)
        y = y0 + s*rng.standard_normal(K)
        xp, c2p = ajuste(S, H, y, s, np.r_[a, M], 'point')
        xd, c2d = ajuste(S, H, y, s, np.r_[xp, 0.3], 'disque')
        choix.append(c2p - c2d > np.log(K)); rhos.append(xd[3])
    print(f"{geo:7s} | {ra} | {rho:4.2f} | {np.mean(choix)*100:5.0f} % | {np.median(rhos):6.3f} | {np.std(rhos):6.3f}")
