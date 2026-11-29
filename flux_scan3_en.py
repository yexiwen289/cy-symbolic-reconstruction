"""
flux_scan3.py — Clean KKLT vacuum scan (xi=0 guarantees a positive-definite metric)
Comparison: with/without cross instantons; outputs stationary points, DeltaV, mass spectra.
x1=x2=0 (CP-symmetric axion fixed), W0<0 (KKLT fine-tuning).
"""
import numpy as np, json, time
from scipy.optimize import minimize
from flux_final import Vfun
from flux_vacua2 import NDC, ND_NOCROSS
from cy_periods2 import metric_numeric

def V(y, nd, W0):
    y1,y2=y
    if y1<0.9 or y2<0.9 or y1>8 or y2>8: return 1e4
    v=Vfun(1j*y1,1j*y2,nd,xi=0.0,W0=W0)
    return float(np.real(v)) if np.isfinite(v) else 1e4

def find_min(nd,W0):
    best=None
    for s in [(1.1,1.1),(1.3,1.5),(1.5,2.0),(2,2),(2.5,3),(1.2,3),(3,3)]:
        r=minimize(V,s,args=(nd,W0),method='Nelder-Mead',
                   options={'xatol':1e-7,'fatol':1e-15,'maxiter':600})
        if best is None or r.fun<best.fun: best=r
    return best

def grad(y,nd,W0,e=2e-4):
    g=np.zeros(2)
    for i in range(2):
        yp=y.copy();ym=y.copy();yp[i]+=e;ym[i]-=e
        g[i]=(V(yp,nd,W0)-V(ym,nd,W0))/(2*e)
    return g

def spectrum(y,nd,W0,e=3e-3):
    H=np.zeros((2,2))
    for i in range(2):
        for j in range(2):
            vp=y.copy();vm=y.copy();vpm=y.copy();vmp=y.copy()
            vp[i]+=e;vp[j]+=e; vm[i]-=e;vm[j]-=e
            vpm[i]+=e;vpm[j]-=e; vmp[i]-=e;vmp[j]+=e
            H[i,j]=(V(vp,nd,W0)-V(vpm,nd,W0)-V(vmp,nd,W0)+V(vm,nd,W0))/(4*e*e)
    G=metric_numeric(1j*y[0],1j*y[1],nd)  # g_{i jbar}, 2x2
    G=np.real(G)
    m2=np.linalg.eigvalsh(np.linalg.solve(G,H))
    return H,m2,G

if __name__=='__main__':
    t0=time.time(); res={}
    for W0 in [-0.005,-0.01,-0.02,-0.05]:
        rc=find_min(NDC,W0); rn=find_min(ND_NOCROSS,W0)
        gc=grad(rc.x,NDC,W0); gn=grad(rn.x,ND_NOCROSS,W0)
        Hc,mc,_=spectrum(rc.x,NDC,W0)
        Hn,mn,_=spectrum(rn.x,ND_NOCROSS,W0)
        row=dict(W0=W0,
          cross=dict(y=[float(v) for v in rc.x],V=float(rc.fun),
                     grad=[float(v) for v in gc],m2=[float(v) for v in mc]),
          nocross=dict(y=[float(v) for v in rn.x],V=float(rn.fun),
                     grad=[float(v) for v in gn],m2=[float(v) for v in mn]),
          DeltaV=float(rc.fun-rn.fun),dy=[float(v) for v in (rc.x-rn.x)])
        res[str(W0)]=row
        print(f"W0={W0}: cross y=({rc.x[0]:.3f},{rc.x[1]:.3f}) V={rc.fun:.4e} |g|={np.linalg.norm(gc):.2e} m2={mc}")
        print(f"        nocross y=({rn.x[0]:.3f},{rn.x[1]:.3f}) V={rn.fun:.4e} |g|={np.linalg.norm(gn):.2e} m2={mn}")
        print(f"        DeltaV={rc.fun-rn.fun:.4e} dy={rc.x-rn.x}",flush=True)
    json.dump(res,open('results2/flux_vacua.json','w'),indent=2)
    print('elapsed %.1fs'%(time.time()-t0))
