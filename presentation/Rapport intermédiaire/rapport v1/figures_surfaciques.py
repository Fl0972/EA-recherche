# Figures de la section Ouverture (sources surfaciques). Lancer depuis le dossier du rapport : python figures_surfaciques.py
import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.ticker
from matplotlib.patches import Circle
from scipy.optimize import least_squares, brentq
out='images/'
plt.rcParams.update({'font.size':10,'mathtext.fontset':'dejavusans'})
B='#1f4e79'; O='#c55a11'; G='#7f7f7f'
def lam(A,rho,R):
    q=R**2+A**2-rho**2; return (q-np.sqrt(q*q-4*R*R*A*A))/(2*A*A)
def base(ax,R):
    ax.add_patch(Circle((0,0),R,fill=False,ec='k',lw=1.2))
    th=np.linspace(0,2*np.pi,32,endpoint=False); ax.plot(R*np.cos(th),R*np.sin(th),'s',ms=3,color='k')
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-R*1.12,R*1.12); ax.set_ylim(-R*1.12,R*1.12)
# ---- figure équivalences
fig,axs=plt.subplots(1,2,figsize=(9,4),gridspec_kw=dict(width_ratios=[1,1.3]))
R=10; ax=axs[0]; base(ax,R); u=np.array([np.cos(.5),np.sin(.5)]); ap=7.0
ax.plot([0,u[0]*R],[0,u[1]*R],':',color=G,lw=.8)
cols=plt.cm.Blues(np.linspace(.45,.95,4))
for k,rho in enumerate([1.0,2.0,3.0,3.8]):
    A=brentq(lambda A: lam(A,rho,R)*A-ap,0.3,R-rho-1e-7)
    ax.add_patch(Circle(A*u,rho,fill=False,ec=cols[k],lw=1.5)); ax.plot(*(A*u),'+',color=cols[k],ms=7)
ax.plot(*(ap*u),'o',color=O,ms=7,zorder=5)
ax.annotate("source ponctuelle en\n$c+\\alpha(z_0-c)$,\nintensité $\\alpha I_0$",ap*u,(-6.2,-7.0),color=O,arrowprops=dict(arrowstyle='->',color=O),fontsize=8)
ax.text(-8.5,-3.2,"anneaux de centres $z_0$ (+)\net de rayons différents :\nmême signal aux capteurs",color=B,fontsize=8)
ax.set_title("(a) un anneau = un point",fontsize=10)
A=5.5; rho=3.6
s2=np.linspace(0,rho**2,9)[1:]; cm=plt.cm.viridis(np.linspace(0,.9,len(s2)))
ax=axs[1]; ax.axis('off'); L=lam(A,rho,R)*A
ax.annotate('',(L+0.55,0),(L+0.2,0),arrowprops=dict(arrowstyle='->',color=G)); ax.text(L-0.3,0.25,'vers les capteurs',fontsize=8,color=G)
ax.plot([A-.4,L+.5],[0,0],color=G,lw=.7)
for s,c in zip(s2,cm): ax.plot(lam(A,np.sqrt(s),R)*A,0,'o',color=c,ms=7)
ax.plot(A,0,'+',color='k',ms=9); ax.text(A-.15,-.45,'$z_0$')
ax.text(L-.4,-.45,r'$c+\alpha(z_0-c)$')
nu=np.linspace(0,rho**2,400); ms=np.mean(lam(A,np.sqrt(nu),R))*A
ax.plot(ms,0.55,'v',color=O,ms=8); ax.text(ms-0.7,.85,'point apparent $z_{app}$',color=O,fontsize=9)
ax.set_xlim(A-0.5,L+0.6); ax.set_ylim(-1.3,1.4)
ax.set_title('(b) disque = anneaux = points sur le rayon',fontsize=10)
fig.text(.5,0.01,'(échelle exagérée : $R=10$, $\\|z_0-c\\|=5{,}5$, $\\rho=3{,}6$)',ha='center',fontsize=8,color=G)
fig.savefig(out+'fig_surf_equivalence.png',dpi=200,bbox_inches='tight'); plt.close()
# ---- figure cadre du rapport
R=np.sqrt(125.); S=100.; K=64; t=2*np.pi*np.arange(K)/K; s=R*np.exp(1j*t)
sig=1.6e-3; aexp=1/(sig**2*50*S/R**2)
disk=lambda a,M,rho: M/rho**2*np.log(np.abs(s-a)**2/(np.abs(s-a)**2-rho**2))
point=lambda a,M: M/np.abs(s-a)**2
fig,axs=plt.subplots(1,2,figsize=(10,3.6))
ax=axs[0]; rhos=np.array([0.25,0.35,0.5,0.7,1,1.4,2])
for A,c in [(2,'#9ecae1'),(5,'#4292c6'),(8,B)]:
    d=[]
    for rho in rhos:
        a=1j*A; y=disk(a,S,rho); w=1/np.sqrt((1e4/R**2+y)/aexp)
        f=lambda p:(point(p[0]+1j*p[1],p[2])-y)*w
        r=least_squares(f,[0,A,S],xtol=1e-15,ftol=1e-15,gtol=1e-15); d.append(np.sum(r.fun**2))
    ax.loglog(rhos,d,'o-',color=c,ms=3,label=f'$\\|z_0-c\\| = {A}$ m')
ax.axhline(np.log(K),color=O,ls='--',lw=1); ax.text(0.26,np.log(K)*1.5,'seuil BIC (log K)',color=O,fontsize=8); ax.set_ylim(top=60)
ax.axhline(1,color=G,ls=':',lw=1); ax.text(0.5,0.12,'niveau du bruit',color=G,fontsize=8)
ax.set_xlabel('rayon du disque ρ (m)'); ax.set_ylabel('gain de χ² apporté par le rayon')
ax.set_xticks([.25,.5,1,2]); ax.set_xticklabels(['0,25','0,5','1','2']); ax.minorticks_off()
ax.legend(fontsize=8,frameon=False,loc='lower right'); ax.spines[['top','right']].set_visible(False)
ax.set_title('(a) le rayon d\'une tache est invisible',fontsize=10)
ax=axs[1]; rcs=np.array([0.1,0.25,0.5,0.75,1,1.5,2])
for lab,N,Ic,c in [('1 source cherchée ($I_c = 100 S$)',1,1e4,B),('4 sources cherchées ($I_c = 25 S$)',4,2500.,O)]:
    fs=[(Ic/rc**2*np.log(R**2/(R**2-rc**2))-Ic/R**2)*R**2/S*100 for rc in rcs]
    ax.plot(rcs,fs,'o-',color=c,ms=3,label=lab)
ax.set_xlabel('rayon de la source centrale (m)'); ax.set_ylabel('fausse source au centre (% de S)')
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p: f'{v:g}'.replace('.',','))); ax.legend(fontsize=8,frameon=False); ax.spines[['top','right']].set_visible(False); ax.grid(alpha=.3)
ax.set_title('(b) une source centrale étendue crée une fausse source',fontsize=10)
fig.tight_layout(); fig.savefig(out+'fig_surf_cadre.png',dpi=200,bbox_inches='tight'); plt.close()
