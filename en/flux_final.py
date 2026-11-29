"""
flux_final.py — robust version: K= -log e^{-K}, constructing the Kähler metric from analytically verified second derivatives in real coordinates.
g_{i jbar} = (1/4)(K_{x_i x_j}+K_{y_i y_j}) + (i/4)(K_{x_i y_j}-K_{y_i x_j})
When the axion x=0 and instantons << classical, the cross imaginary part ~0; use the diagonal approximation + the classical analytic cross term.
"""
import numpy as np
from cy_periods2 import eK_inv
from flux_vacua2 import NDC, ND_NOCROSS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import json

W0,A1,A2,a1,a2 = 0.1,1.0,1.0,1.0,1.0

def Ek(t1,t2,nd,xi):
    return eK_inv(t1,t2,nd,dmax=3) + 4.0*xi

def Vfun(t1,t2,nd,xi=100.0,h=2e-3,W0=0.1,A1=1.0,A2=1.0,a1=1.0,a2=1.0):
    """Works for both scalars and arrays. Use second derivatives in real coordinates to avoid the Wirtinger mixed-difference trap."""
    t1=np.asarray(t1,np.complex128); t2=np.asarray(t2,np.complex128)
    def K(a,b): return -np.log(Ek(a,b,nd,xi))
    K0=K(t1,t2)
    Kxx1=(K(t1+h,t2)-2*K0+K(t1-h,t2))/h**2
    Kyy1=(K(t1+1j*h,t2)-2*K0+K(t1-1j*h,t2))/h**2
    Kxx2=(K(t1,t2+h)-2*K0+K(t1,t2-h))/h**2
    Kyy2=(K(t1,t2+1j*h)-2*K0+K(t1,t2-1j*h))/h**2
    g11=0.25*(Kxx1+Kyy1); g22=0.25*(Kxx2+Kyy2)
    # Cross term: use numerical differences consistent with g11,g22 (must include xi; otherwise det<0 and the metric loses positive definiteness)
    # Pure y-direction mixed difference, avoiding Wirtinger complex-difference noise
    Kyy12=(K(t1+1j*h,t2+1j*h)-K(t1+1j*h,t2-1j*h)
           -K(t1-1j*h,t2+1j*h)+K(t1-1j*h,t2-1j*h))/(4*h*h)
    g12=0.25*Kyy12
    det=g11*g22-g12**2
    if np.any(det <= 0) or not np.all(np.isfinite(det)):
        # Non-positive-definite metric -> meaningless potential; return a large value so the optimizer avoids this region
        return np.full_like(np.real(K0), 1e6, dtype=np.float64)
    # d_i K (Wirtinger) from real first derivatives
    Kx1=(K(t1+h,t2)-K(t1-h,t2))/(2*h); Ky1=(K(t1+1j*h,t2)-K(t1-1j*h,t2))/(2*h)
    Kx2=(K(t1,t2+h)-K(t1,t2-h))/(2*h); Ky2=(K(t1,t2+1j*h)-K(t1,t2-1j*h))/(2*h)
    dK1=0.5*(Kx1-1j*Ky1); dK2=0.5*(Kx2-1j*Ky2)
    e1=np.exp(2j*np.pi*a1*t1); e2=np.exp(2j*np.pi*a2*t2)
    W=W0+A1*e1+A2*e2
    DW1=2j*np.pi*a1*A1*e1+dK1*W; DW2=2j*np.pi*a2*A2*e2+dK2*W
    gi11=g22/det; gi22=g11/det; gi12=-g12/det
    kin=gi11*np.abs(DW1)**2+gi22*np.abs(DW2)**2+gi12*(DW1*np.conj(DW2)+DW2*np.conj(DW1))
    V=np.exp(K0)*(kin-3*np.abs(W)**2)
    return np.real_if_close(V)

if __name__=='__main__':
    # Check smoothness
    for y2 in np.linspace(8.70,8.90,5):
        print('y2=%.3f V=%.6e'%(y2,float(Vfun(1j*2.205,1j*y2,NDC))))
