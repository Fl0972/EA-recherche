import numpy as np
from scipy.optimize import least_squares
R=np.sqrt(125.); S=100.; K=64
t=2*np.pi*np.arange(K)/K; s=R*np.exp(1j*t)
sig=1.6e-3; Yref=50*S/R**2; a_exp=1/(sig**2*Yref)
def disk(sv,a,M,rho):
    d2=np.abs(sv-a)**2; return M/rho**2*np.log(d2/(d2-rho**2))
def point(sv,a,M): return M/np.abs(sv-a)**2
def fitpoint(sv,y,w,a0,M0):
    f=lambda p:(point(sv,p[0]+1j*p[1],p[2])-y)*w
    r=least_squares(f,[a0.real,a0.imag,M0],xtol=1e-15,ftol=1e-15,gtol=1e-15)
    return r.x, f(r.x)
print("== 1. Verification table doc (non pondere, 4096 angles, M=1, resid max / max signal)")
T=2*np.pi*np.arange(4096)/4096; sT=R*np.exp(1j*T)
for am in (2,5,8):
    row=[]
    for rho in (0.25,0.5,1,2):
        a=am+0j; y=disk(sT,a,1,rho)
        x,res=fitpoint(sT,y,np.ones_like(T),a,1)
        row.append(f"{np.max(np.abs(res))/y.max():.1e}")
    print(am,row)
print("== 1b. kappa check |a|=5 rho=1")
y=disk(sT,5+0j,1,1); x,_=fitpoint(sT,y,np.ones_like(T),5+0j,1)
print("a_app/a",np.hypot(x[0],x[1])/5,"1+kappa",1+0.5/(125-25))
print("== 2. Cadre du rapport : 64 capteurs, bruit Poisson sigma=1.6e-3, pondere par sigma_k")
for lab,I,Ic in (("1 source cherchee I=S, Ic=100S",100.,1e4),("4 sources, source moyenne I=S/4, Ic=25S",25.,2500.)):
    print("--",lab)
    for am,ang in ((2,np.pi/2),(5,np.pi/2),(5,0.0),(8,np.pi/2)):
        a=am*np.exp(1j*ang)
        out=[]
        for rho in (0.25,0.5,1,2):
            if abs(a.real)+rho>5 or abs(a.imag)+rho>10: out.append("hors"); continue
            y=disk(s,a,I,rho); sk=np.sqrt((Ic/R**2+y)/a_exp); w=1/sk
            x,res=fitpoint(s,y,w,a,I)
            dchi=np.sum(res**2)
            out.append(f"rho={rho}: maxres/sk={np.max(np.abs(res)):.1e} dchi2={dchi:.1e}")
        print(f"|a|={am} dir={'y' if ang else 'x'}:", " | ".join(out))
print("== 3. Source centrale decalee de b (non modelise), source faible ponctuelle |a|=5")
for lab,I,Ic in (("I=S, Ic=100S",100.,1e4),("I=S/4, Ic=25S",25.,2500.)):
    for b in (0.01,0.05):
        for dirn,ub in (("parallele",1),("perp",1j),("oppose",-1)):
            a=5j  # faible sur l'axe y
            bb=b*ub*1j  # direction relative a a
            ytrue=point(s,a,I)+Ic*(1/np.abs(s-bb)**2-1/np.abs(s)**2)
            sk=np.sqrt((Ic/R**2+point(s,a,I))/a_exp); w=1/sk
            x,res=fitpoint(s,ytrue,w,a,I)
            # Ic libre : ajoute constante
            f=lambda p:(point(s,p[0]+1j*p[1],p[2])+p[3]-ytrue)*w
            r=least_squares(f,[a.real,a.imag,I,0],xtol=1e-15,ftol=1e-15,gtol=1e-15)
            print(f"{lab} b={b*100:.0f}cm {dirn}: biais pos (Ic connu)={abs(x[0]+1j*x[1]-a)*100:.1f} cm ; (Ic libre)={abs(r.x[0]+1j*r.x[1]-a)*100:.1f} cm ; CRB-ish ecart-type?")
# CRB position faible |a|=5
for lab,I,Ic in (("I=S",100.,1e4),("I=S/4",25.,2500.)):
    a=5j; eps=1e-6
    sk=np.sqrt((Ic/R**2+point(s,a,I))/a_exp)
    J=np.stack([(point(s,a+eps,I)-point(s,a-eps,I))/(2*eps),(point(s,a+1j*eps,I)-point(s,a-1j*eps,I))/(2*eps),(point(s,a,I+eps)-point(s,a,I-eps))/(2*eps)],1)/sk[:,None]
    C=np.linalg.inv(J.T@J); print(lab,"CRB pos |a|=5:",f"{np.sqrt(C[0,0]+C[1,1])*100:.1f} cm")
import numpy as np
from scipy.optimize import least_squares
R=np.sqrt(125.); S=100.; K=64
t=2*np.pi*np.arange(K)/K; s=R*np.exp(1j*t)
sig=1.6e-3; Yref=50*S/R**2; aexp=1/(sig**2*Yref)
point=lambda a,M: M/np.abs(s-a)**2
print("== Source centrale = disque uniforme centre, I_c connu et retire comme un point")
for lab,I,Ic in (("N=1",100.,1e4),("N=4",25.,2500.)):
    sk=np.sqrt((Ic/R**2)/aexp)
    for rc in (0.25,0.5,1.,2.):
        const=Ic/rc**2*np.log(R**2/(R**2-rc**2))-Ic/R**2
        print(f"{lab} rho_c={rc}: residu constant={const:.3g} soit {const/sk:.1f} sigma_k ; dchi2={K*(const/sk)**2:.0f} ; fausse source au centre d'intensite {const*R**2:.1f} (= {const*R**2/S*100:.0f}% de S)")
print("== Source centrale elliptique uniforme 2 x 1.6 m (demi-axes 1, 0.8), modele ponctuel, I faible |a|=5")
g=np.linspace(-1,1,401); X,Y=np.meshgrid(g,0.8*g); m=(X**2+(Y/0.8)**2)<=1
zs=(X+1j*Y)[m]
for lab,I,Ic in (("N=1",100.,1e4),):
  for orient,rot in (("grand axe vers la faible",1j),("grand axe perpendiculaire",1)):
    z=zs*rot
    ell=Ic*np.mean(1/np.abs(s[:,None]-z[None,:])**2,1)
    a=5j
    y=point(a,I)+ell-Ic/R**2
    sk=np.sqrt((Ic/R**2+point(a,I))/aexp); w=1/sk
    f=lambda p:(point(p[0]+1j*p[1],p[2])-y)*w
    r=least_squares(f,[0,5,I],xtol=1e-14,ftol=1e-14)
    f2=lambda p:(point(p[0]+1j*p[1],p[2])+p[3]-y)*w
    r2=least_squares(f2,[0,5,I,0],xtol=1e-14,ftol=1e-14)
    print(f"{orient}: Ic connu -> biais {abs(r.x[0]+1j*r.x[1]-a)*100:.0f} cm, I_est={r.x[2]:.0f} ; Ic libre -> biais {abs(r2.x[0]+1j*r2.x[1]-a)*100:.0f} cm")
