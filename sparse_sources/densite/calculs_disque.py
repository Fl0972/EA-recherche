"""Calculs du rapport « ML + BIC pour des sources à densité » : disque uniforme vs source ponctuelle apparente."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import least_squares
from scipy.stats import ncx2

C = np.array([5.0, 10.0]); R = np.sqrt(125.0)
def cercle(K=64):
    t = 2*np.pi*np.arange(K)/K
    return C + R*np.c_[np.cos(t), np.sin(t)], np.zeros(K)
def grille(nx=16, ny=32, h=0.5):
    xs = (np.arange(nx)+.5)*10/nx; ys = (np.arange(ny)+.5)*20/ny
    X, Y = np.meshgrid(xs, ys); return np.c_[X.ravel(), Y.ravel()], np.full(nx*ny, h)
def capteurs(geo):
    S, H = cercle()
    if geo == 'grille':
        S2, H2 = grille(); S, H = np.vstack([S, S2]), np.r_[H, H2]
    return S, H

# quadrature polaire pour un disque uniforme
nr, nt = 24, 96
xr, wr = leggauss(nr)
def disque(S, H, a, M, rho):
    if rho <= 0: return M/(((S-a)**2).sum(1)+H**2)
    r = (xr+1)/2*rho; w = wr/2*rho*r          # int_0^rho g(r) r dr
    th = 2*np.pi*np.arange(nt)/nt
    Z = a + np.stack([np.outer(r, np.cos(th)).ravel(), np.outer(r, np.sin(th)).ravel()], 1)
    W = np.repeat(w, nt)*(2*np.pi/nt)*M/(np.pi*rho**2)
    d2 = ((S[:, None, :]-Z[None])**2).sum(-1)+H[:, None]**2
    return (W/d2).sum(1)
def point(S, H, a, M): return M/(((S-a)**2).sum(1)+H**2)

def bruit(S, H, sigma, signal):
    yc = 5000/(((S-C)**2).sum(1)+H**2)
    return sigma*(yc+signal)

# 1. contrôle de la forme fermée (capteurs du cercle)
S, H = cercle(); a = C+np.array([3.0, 4.0]); M, rho = 1.0, 2.0
d2 = ((S-a)**2).sum(1)
ferme = M/rho**2*np.log(d2/(d2-rho**2))
print("écart forme fermée / quadrature :", np.abs(disque(S, H, a, M, rho)/ferme-1).max())

def meilleur_point(S, H, y, s, a0, M0):
    f = lambda th: (point(S, H, th[:2], th[2])-y)/s
    r = least_squares(f, np.r_[a0, M0], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    return r.x, (r.fun**2).sum()

def crb_rho(S, H, a, M, rho, s):
    th = np.r_[a, M, rho]; e = 1e-6*np.r_[1, 1, M, max(rho, 1e-3)]
    J = np.stack([(disque(S, H, (th+ei)[:2], (th+ei)[2], (th+ei)[3])-disque(S, H, (th-ei)[:2], (th-ei)[2], (th-ei)[3]))/(2*e[i])
                  for i, ei in enumerate(np.diag(e))], 1)/s[:, None]
    F = J.T@J
    return np.sqrt(np.linalg.inv(F)[3, 3])

sigma = 1e-3; M = 20.0
print(f"\nDisque uniforme de masse {M}, sigma = {sigma}, source centrale. Seuil BIC log K.")
print("géométrie | |a| | rho | décalage apparent | lambda = Delta chi2 attendu | seuil | P(disque choisi) | CRB(rho)")
for geo in ['cercle', 'grille']:
    S, H = capteurs(geo); K = len(S); seuil = np.log(K)
    for ra, direc in [(3.0, np.array([0.6, 0.8])), (6.0, np.array([0.6, 0.8]))]:
        a = C+ra*direc
        for rho in [0.25, 0.5, 1.0, 2.0]:
            y = disque(S, H, a, M, rho); s = bruit(S, H, sigma, y)
            kap = (rho**2/2)/(R**2-ra**2)
            x, lam = meilleur_point(S, H, y, s, C+(1+kap)*ra*direc, (1+kap)*M)
            dec = np.linalg.norm(x[:2]-a)
            p = ncx2.sf(seuil, 1, lam) if lam > 0 else 0.0
            print(f"{geo:7s} | {ra:3.0f} | {rho:4.2f} | {dec:8.4f} | {lam:12.3g} | {seuil:5.2f} | {p:6.2f} | {crb_rho(S,H,a,M,rho,s):8.3g}")
