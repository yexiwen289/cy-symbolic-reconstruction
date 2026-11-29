"""Streamlined version: fix the axions x1=x2=0 (by symmetry) and optimize only (y1,y2). Fast."""
import numpy as np, json, time
from scipy.optimize import minimize
from flux_vacua2 import Vfun, Ek, NDC, ND_NOCROSS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W0,A1,A2,a1,a2,XI = 0.1,1.0,1.0,1.0,1.0,100.0
def Vy(y,nd):
    y1,y2=y
    if y1<0.3 or y2<0.3 or y1>60 or y2>60: return 1e4
    return float(Vfun(1j*y1,1j*y2,nd,W0,A1,A2,a1,a2,xi=XI))

def find(nd):
    best=None
    for s in [(2.2,8.7),(3,6),(2,10),(4,9)]:
        r=minimize(Vy,s,args=(nd,),method='Nelder-Mead',
                   options={'xatol':1e-5,'fatol':1e-10,'maxiter':250})
        if best is None or r.fun<best.fun: best=r
    return best

def mass2(nd,yv):
    e=1e-3;V0=Vy(yv,nd)
    H=np.zeros((2,2))
    for i in range(2):
        for j in range(2):
            vp=yv.copy();vp[i]+=e;vp[j]+=e
            vm=yv.copy();vm[i]-=e;vm[j]-=e
            vpm=yv.copy();vpm[i]+=e;vpm[j]-=e
            vmp=yv.copy();vmp[i]-=e;vmp[j]-=e
            H[i,j]=(Vy(vp,nd)-Vy(vpm,nd)-Vy(vmp,nd)+Vy(vm,nd))/(4*e*e)
    # The metric g_{i ibar} ~ 3/(4 y_i^2) dominates (large volume); physical m^2 ~ eig(H)/(2 g)
    y1,y2=yv
    g1=3/(4*y1**2);g2=3/(4*y2**2)
    m=np.linalg.eigvalsh(np.diag(1/(2*np.array([g1,g2])))**0.5@H@np.diag(1/(2*np.array([g1,g2])))**0.5)
    return H,m

if __name__=='__main__':
    t0=time.time();res={}
    print('=== xi=%g, W0=%g 真空与交叉瞬子对照 ==='%(XI,W0))
    for nd,label in [(ND_NOCROSS,'nocross'),(NDC,'cross')]:
        r=find(nd);H,m=mass2(nd,r.x)
        res[label]=dict(y=[float(v) for v in r.x],V=float(r.fun),
                        m2=[float(v) for v in m],H=H.tolist())
        print(f'  {label}: y=({r.x[0]:.5f},{r.x[1]:.5f}) V={r.fun:.6e} m2={m} stable={bool(np.all(m>0))}')
    print('  DeltaV=',res['cross']['V']-res['nocross']['V'])
    print('  vacuum shift=',np.array(res['cross']['y'])-np.array(res['nocross']['y']))
    # Plot
    ys=np.linspace(1.0,20,50);Y1,Y2=np.meshgrid(ys,ys,indexing='ij')
    Vc=np.clip(np.asarray(Vfun(0j+1j*Y1,0j+1j*Y2,NDC,W0,1,1,xi=XI),dtype=float),-2e-3,2e-4)
    Vn=np.clip(np.asarray(Vfun(0j+1j*Y1,0j+1j*Y2,ND_NOCROSS,W0,1,1,xi=XI),dtype=float),-2e-3,2e-4)
    fig=plt.figure(figsize=(17,5))
    ax=fig.add_subplot(131,projection='3d');ax.plot_surface(Y1,Y2,Vc,cmap='viridis',alpha=.85)
    ax.set_xlabel('y1');ax.set_ylabel('y2');ax.set_zlabel('V');ax.set_title('V(y1,y2) cross, xi=100')
    ax2=fig.add_subplot(132);cs=ax2.contourf(Y1,Y2,Vc,25,cmap='RdBu_r');fig.colorbar(cs,ax=ax2)
    ax2.plot(res['cross']['y'][0],res['cross']['y'][1],'k*',ms=16);ax2.set_title('contour + vacuum')
    ax3=fig.add_subplot(133);cs3=ax3.contourf(Y1,Y2,Vc-Vn,25,cmap='RdBu_r');fig.colorbar(cs3,ax=ax3)
    ax3.set_title('Delta V (cross - nocross)')
    plt.tight_layout();plt.savefig('results2/flux_final_scan.png',dpi=130)
    json.dump(res,open('results2/flux_final_scan.json','w'),indent=2)
    print('elapsed %.1fs'%(time.time()-t0))
