"""
flux_vacua2.py — Two-parameter flux compactification on X_8(1,1,2,2,2): vacuum search + cross-instanton comparison + mass spectrum

Strict physics setup:
  t_i = x_i + i y_i (flat Kähler coordinates), q_i=e^{2 pi i t_i}
  W  = W0 + A1 exp(2 pi i a1 t1) + A2 exp(2 pi i a2 t2)   (= KKLT: W0 + A e^{-a rho}, rho=-i t)
  K  = -log E,  E = e^{-K}_tree+inst + 4 xi   (xi>=0 is the alpha'^3 correction; LVS requires xi>0)
  g_{i jbar} = d_i d_jbar K
  V  = e^K ( g^{i jbar} D_i W conj(D_j W) - 3|W|^2 )

Cross instantons = terms with d1>0 and d2>0: {(1,1),(2,1),(2,2),(3,1),(3,2),(3,3)}
Comparison: ND_NOCROSS (cross removed) vs NDC (cross included)
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize
from cy_periods2 import eK_inv, prepare_instantons
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NDC = prepare_instantons(dmax=3)
CROSS = {(d1, d2) for (d1, d2) in NDC if d1 > 0 and d2 > 0}
ND_NOCROSS = {k: v for k, v in NDC.items() if k not in CROSS}


def Ek(t1, t2, nd, xi=0.0):
    return eK_inv(t1, t2, nd, dmax=3) + 4.0 * xi


def Vfun(t1, t2, nd, W0, A1, A2, a1=1.0, a2=1.0, xi=0.0, h=3e-4):
    t1 = np.asarray(t1, np.complex128); t2 = np.asarray(t2, np.complex128)
    def K(a, b): return -np.log(Ek(a, b, nd, xi))
    # Wirtinger d_t K = 0.5(d_x - i d_y)
    Kx1 = (K(t1+h, t2)-K(t1-h, t2))/(2*h)
    Ky1 = (K(t1+1j*h, t2)-K(t1-1j*h, t2))/(2*h)
    Kx2 = (K(t1, t2+h)-K(t1, t2-h))/(2*h)
    Ky2 = (K(t1, t2+1j*h)-K(t1, t2-1j*h))/(2*h)
    dK1 = 0.5*(Kx1-1j*Ky1); dK2 = 0.5*(Kx2-1j*Ky2)
    # Metric g_ijbar: g_11 = 0.25(K_xx+K_yy), etc. (reusing finite differences)
    Kxx1 = (K(t1+h, t2)-2*K(t1, t2)+K(t1-h, t2))/(h*h)
    Kyy1 = (K(t1+1j*h, t2)-2*K(t1, t2)+K(t1-1j*h, t2))/(h*h)
    Kxx2 = (K(t1, t2+h)-2*K(t1, t2)+K(t1, t2-h))/(h*h)
    Kyy2 = (K(t1, t2+1j*h)-2*K(t1, t2)+K(t1, t2-1j*h))/(h*h)
    Kxy12 = (K(t1+h,t2+h)-K(t1+h,t2-h)-K(t1-h,t2+h)+K(t1-h,t2-h))/(4*h*h)
    Kxdy12 = (K(t1+h,t2+1j*h)-K(t1+h,t2-1j*h)-K(t1-h,t2+1j*h)+K(t1-h,t2-1j*h))/(4*h*h)
    Kydx12 = (K(t1+1j*h,t2+h)-K(t1+1j*h,t2-h)-K(t1-1j*h,t2+h)+K(t1-1j*h,t2-h))/(4*h*h)
    Kydy12 = (K(t1+1j*h,t2+1j*h)-K(t1+1j*h,t2-1j*h)-K(t1-1j*h,t2+1j*h)+K(t1-1j*h,t2-1j*h))/(4*h*h)
    g11 = 0.25*(Kxx1+Kyy1); g22 = 0.25*(Kxx2+Kyy2)
    g12 = 0.25*(Kxy12+Kydy12+1j*(Kxdy12-Kydx12)); g21 = np.conj(g12)
    det = g11*g22-g12*g21
    gi11=g22/det; gi22=g11/det; gi12=-g12/det; gi21=-g21/det
    e1=np.exp(2j*np.pi*a1*t1); e2=np.exp(2j*np.pi*a2*t2)
    W=W0+A1*e1+A2*e2
    DW1=2j*np.pi*a1*A1*e1+dK1*W; DW2=2j*np.pi*a2*A2*e2+dK2*W
    kin=gi11*np.abs(DW1)**2+gi22*np.abs(DW2)**2+gi12*DW1*np.conj(DW2)+gi21*DW2*np.conj(DW1)
    V=np.exp(K(t1,t2))*(kin-3*np.abs(W)**2)
    return np.real_if_close(V)
