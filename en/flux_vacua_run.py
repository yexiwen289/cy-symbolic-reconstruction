"""Precise vacuum search + cross-instanton comparison + mass spectrum + landscape plots"""
import numpy as np, json, time
from scipy.optimize import minimize
from flux_vacua2 import Vfun, Ek, NDC, ND_NOCROSS, CROSS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W0, A1, A2, a1, a2, XI = 0.1, 1.0, 1.0, 1.0, 1.0, 100.0

def find_vacuum(nd):
    def obj(v):
        x1,y1,x2,y2=v
        if not(0.3<y1<60 and 0.3<y2<60): return 1e4
        return float(Vfun(x1+1j*y1,x2+1j*y2,nd,W0,A1,A2,a1,a2,xi=XI))
    best=None
    for s in [(0,2.2,0,8.7),(0,3,0,6),(0,4,0,10),(0.3,2.5,0.2,9)]:
        r=minimize(obj,s,method='Nelder-Mead',options={'xatol':1e-7,'fatol':1e-12,'maxiter':2000})
        if best is None or r.fun<best.fun: best=r
    return best

def mass_spectrum(nd,vac):
    # 4D Hessian in (x1,y1,x2,y2) at vacuum, then physical masses via metric normalization
    e=2e-3
    def obj(v): return float(Vfun(v[0]+1j*v[1],v[2]+1j*v[3],nd,W0,A1,A2,a1,a2,xi=XI))
    H=np.zeros((4,4)); v0=np.array(vac)
    for i in range(4):
        for j in range(4):
            vp=v0.copy();vp[i]+=e;vp[j]+=e
            vm=v0.copy();vm[i]-=e;vm[j]-=e
            vpm=v0.copy();vpm[i]+=e;vpm[j]-=e
            vmp=v0.copy();vmp[i]-=e;vmp[j]+=e
            H[i,j]=(obj(vp)-obj(vpm)-obj(vmp)+obj(vm))/(4*e*e)
    # metric at vacuum (finite diff K), g_i = g_{i ibar}; kinetic ~ g_i (dx^2+dy^2)/2
    x1,y1,x2,y2=vac; t1=x1+1j*y1;t2=x2+1j*y2;h=3e-4
    def K(a,b): return -np.log(Ek(a,b,nd,XI))
    g11=0.25*((K(t1+h,t2)-2*K(t1,t2)+K(t1-h,t2))/h**2+(K(t1+1j*h,t2)-2*K(t1,t2)+K(t1-1j*h,t2))/h**2)
    g22=0.25*((K(t1,t2+h)-2*K(t1,t2)+K(t1,t2-h))/h**2+(K(t1,t2+1j*h)-2*K(t1,t2)+K(t1,t2-1j*h))/h**2)
    # The 2x2 Hessian block for each complex modulus / (2 g_i) gives two eigenvalues of (m^2) (axion + modulus)
    m1=np.linalg.eigvalsh(H[0:2,0:2])/(2*g11)
    m2=np.linalg.eigvalsh(H[2:4,2:4])/(2*g22)
    return H, np.sort(np.concatenate([m1,m2])), (g11,g22)

if __name__=='__main__':
    t0=time.time()
    print('=== 交叉瞬子对照 (xi=%g) ==='%XI)
    results={}
    for nd,label in [(ND_NOCROSS,'no-cross'),(NDC,'with-cross')]:
        r=find_vacuum(nd)
        H,m,gs=mass_spectrum(nd,r.x)
        x1,y1,x2,y2=r.x
        Vv=float(Vfun(x1+1j*y1,x2+1j*y2,nd,W0,A1,A2,a1,a2,xi=XI))
        results[label]=dict(vac=[float(v) for v in r.x],V=Vv,masses2=[float(v) for v in m],
                            g=gs,H=H.tolist())
        print(f'  {label}: vac=(x1={x1:.5f},y1={y1:.5f},x2={x2:.5f},y2={y2:.5f}) V={Vv:.6e}')
        print(f'     m^2 = {np.array2string(m,precision=4)}')
        print(f'     stable={bool(np.all(m>0))}  lightest m^2={m[0]:.4e}')
    dv=results['with-cross']['V']-results['no-cross']['V']
    print(f'  Delta V (cross - nocross) = {dv:.4e}')
    print(f'  vacuum shift = {np.array(results["with-cross"]["vac"])-np.array(results["no-cross"]["vac"])}')

    # Landscape plot: fix axions=0, scan y1,y2
    ys=np.linspace(1.0,20,55);Y1,Y2=np.meshgrid(ys,ys,indexing='ij')
    Vg=np.asarray(Vfun(0j+1j*Y1,0j+1j*Y2,NDC,W0,A1,A2,a1,a2,xi=XI),dtype=float)
    Vg=np.clip(Vg,-1e-2,1e-3)
    fig=plt.figure(figsize=(17,5))
    ax=fig.add_subplot(131,projection='3d')
    ax.plot_surface(Y1,Y2,Vg,cmap='viridis',alpha=0.85)
    ax.set_xlabel('y1');ax.set_ylabel('y2');ax.set_zlabel('V');ax.set_title('AdS potential V(y1,y2), xi=100')
    ax2=fig.add_subplot(132)
    cs=ax2.contourf(Y1,Y2,Vg,25,cmap='RdBu_r');fig.colorbar(cs,ax=ax2)
    ax2.plot(results['with-cross']['vac'][1],results['with-cross']['vac'][3],'k*',ms=16)
    ax2.set_xlabel('y1');ax2.set_ylabel('y2');ax2.set_title('Contour + vacuum')
    ax3=fig.add_subplot(133)
    Vn=np.clip(np.asarray(Vfun(0j+1j*Y1,0j+1j*Y2,ND_NOCROSS,W0,A1,A2,a1,a2,xi=XI),dtype=float),-1e-2,1e-3)
    dVV=Vg-Vn
    cs3=ax3.contourf(Y1,Y2,dVV,25,cmap='RdBu_r');fig.colorbar(cs3,ax=ax3)
    ax3.set_xlabel('y1');ax3.set_ylabel('y2');ax3.set_title('Delta V = cross - nocross')
    plt.tight_layout();plt.savefig('results2/flux_final_scan.png',dpi=130)
    json.dump(results,open('results2/flux_final_scan.json','w'),indent=2)
    print('elapsed',time.time()-t0,'s; saved results2/flux_vacua.png')
