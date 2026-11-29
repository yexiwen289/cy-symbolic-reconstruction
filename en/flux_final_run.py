import numpy as np, json, time
from scipy.optimize import minimize
from flux_final import Vfun, NDC, ND_NOCROSS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

XI_LIST=[50,100,200,400]
W0,A1,A2=0.1,1.0,1.0
def Vy(y,nd,xi):
    y1,y2=y
    if y1<1.0 or y2<1.0 or y1>40 or y2>60: return 1e3
    return float(Vfun(1j*y1,1j*y2,nd,xi))

def find(nd,xi):
    best=None
    for s in [(2.2,8.8),(3,6),(2,10),(5,12),(4,4)]:
        r=minimize(Vy,s,args=(nd,xi),method='Nelder-Mead',
                   options={'xatol':1e-5,'fatol':1e-11,'maxiter':300})
        if best is None or r.fun<best.fun: best=r
    return best

def masses(nd,xi,yv):
    e=5e-3;H=np.zeros((2,2))
    for i in range(2):
        for j in range(2):
            vp=yv.copy();vp[i]+=e;vp[j]+=e
            vm=yv.copy();vm[i]-=e;vm[j]-=e
            vpm=yv.copy();vpm[i]+=e;vpm[j]-=e
            vmp=yv.copy();vmp[i]-=e;vmp[j]-=e
            H[i,j]=(Vy(vp,nd,xi)-Vy(vpm,nd,xi)-Vy(vmp,nd,xi)+Vy(vm,nd,xi))/(4*e*e)
    # Diagonal metric g_i ~ 3/(4y_i^2); physical m^2 = H_ii/(2 g_i)
    g=np.array([3/(4*yv[0]**2),3/(4*yv[1]**2)])
    m=np.linalg.eigvalsh(np.diag(1/np.sqrt(2*g))@H@np.diag(1/np.sqrt(2*g)))
    return H,m

if __name__=='__main__':
    t0=time.time();res={}
    for xi in XI_LIST:
        rc=find(NDC,xi); rn=find(ND_NOCROSS,xi)
        Hc,mc=masses(NDC,xi,rc.x); Hn,mn=masses(ND_NOCROSS,xi,rn.x)
        res[str(xi)]={
          'cross':dict(y=[float(v) for v in rc.x],V=float(rc.fun),m2=[float(v) for v in mc]),
          'nocross':dict(y=[float(v) for v in rn.x],V=float(rn.fun),m2=[float(v) for v in mn])}
        print(f'xi={xi}: cross y=({rc.x[0]:.3f},{rc.x[1]:.3f}) V={rc.fun:.4e} m2={mc} stable={bool(np.all(mc>0))}')
        print(f'          nocross y=({rn.x[0]:.3f},{rn.x[1]:.3f}) V={rn.fun:.4e} m2={mn} stable={bool(np.all(mn>0))}')
        print(f'          DeltaV={rc.fun-rn.fun:.4e} shift={rc.x-rn.x}')
    json.dump(res,open('results2/flux_final_scan.json','w'),indent=2)
    # Landscape plot (xi=100)
    xi=100;ys=np.linspace(1.2,16,55);Y1,Y2=np.meshgrid(ys,ys,indexing='ij')
    Vc=np.clip(np.asarray(Vfun(0j+1j*Y1,0j+1j*Y2,NDC,xi),dtype=float),-2e-3,5e-4)
    Vn=np.clip(np.asarray(Vfun(0j+1j*Y1,0j+1j*Y2,ND_NOCROSS,xi),dtype=float),-2e-3,5e-4)
    fig=plt.figure(figsize=(17,5))
    ax=fig.add_subplot(131,projection='3d');ax.plot_surface(Y1,Y2,Vc,cmap='viridis',alpha=.85)
    ax.set_xlabel('y1');ax.set_ylabel('y2');ax.set_zlabel('V');ax.set_title('V(y1,y2) with cross instantons, xi=100')
    ax2=fig.add_subplot(132);cs=ax2.contourf(Y1,Y2,Vc,25,cmap='RdBu_r');fig.colorbar(cs,ax=ax2)
    yc=res['100']['cross']['y'];ax2.plot(yc[0],yc[1],'k*',ms=16);ax2.set_title('contour + vacuum (star)')
    ax2.set_xlabel('y1');ax2.set_ylabel('y2')
    ax3=fig.add_subplot(133);cs3=ax3.contourf(Y1,Y2,Vc-Vn,25,cmap='RdBu_r');fig.colorbar(cs3,ax=ax3)
    ax3.set_title('Delta V = with - without cross');ax3.set_xlabel('y1');ax3.set_ylabel('y2')
    plt.tight_layout();plt.savefig('results2/flux_final_scan.png',dpi=130)
    print('elapsed %.1fs'%(time.time()-t0))
