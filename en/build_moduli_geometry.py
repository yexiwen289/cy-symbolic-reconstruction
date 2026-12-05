#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_moduli_geometry.py — The true complex geometry of moduli space (not discrete counts)

The previous figures were all "discrete shadows" of the instanton numbers (wrapping curves / 540 lattice points); their regularity comes from the integers themselves being regular.
The true complex geometry lives on the Kähler moduli space M: special Kähler geometry is given by the prepotential F
    K = -log( i(F̄_i F_i ... ) ) = -log e^{-K},   e^{-K} contains instanton corrections
The metric g_{i jbar} = ∂_i ∂_{jbar} K, and the scalar curvature R is given by derivatives of g and det g.
Near the conifold discriminant det g develops spikes/divergences — this is the "extremely complex complex geometry".

This module uses the project's existing engine cy_periods2.eK_inv (special geometry, independently verified) to scan the complex moduli space:
  axion slice x1=x2=0, Kähler moduli y1,y2>0;
  e^{-K} = (4/3)(8y1^3+12y1^2 y2) + Σ n_d[multiple Li3/Li2 instanton corrections]
Output: Kähler-potential surface, metric determinant, scalar curvature, curvature heatmap (matplotlib high-resolution PNG).
All derived from real instanton-number inputs, not hand-crafted shapes.
"""
from __future__ import annotations
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cy_periods2 as C

ND = C.prepare_instantons(dmax=6)
DMAX = 6

# ---- Complex moduli-space grid (axion=0 slice) ----
N = 90
y1 = np.linspace(0.45, 2.6, N)
y2 = np.linspace(0.45, 2.6, N)
Y1, Y2 = np.meshgrid(y1, y2)

def Efun(a, b):
    """a, b are arrays of complex flat coordinates; return e^{-K}."""
    return C.eK_inv(a, b, ND, dmax=DMAX)

# e^{-K} on the grid (t = i y, axion 0)
T1 = 1j * Y1
T2 = 1j * Y2
E0 = Efun(T1, T2)
K = -np.log(E0)                       # Kähler potential

# ---- Metric g_{i jbar} = ∂_i ∂_{jbar} K, via central differences in the complex directions (vectorized) ----
h = 1e-3
def K_at(a, b):
    return -np.log(Efun(a, b))

# ∂_t = (1/2)(∂_x - i∂_y), ∂_tbar=(1/2)(∂_x + i∂_y)
# g_{1bar1} = (1/4)(∂_x1^2 + ∂_y1^2) K
kxx1 = (K_at(T1 + h, T2) - 2 * K + K_at(T1 - h, T2)) / h**2
kyy1 = (K_at(T1 + 1j*h, T2) - 2 * K + K_at(T1 - 1j*h, T2)) / h**2
g11 = 0.25 * (kxx1 + kyy1)

kxx2 = (K_at(T1, T2 + h) - 2 * K + K_at(T1, T2 - h)) / h**2
kyy2 = (K_at(T1, T2 + 1j*h) - 2 * K + K_at(T1, T2 - 1j*h)) / h**2
g22 = 0.25 * (kxx2 + kyy2)

# g_{1bar2} = (1/4)[k_x1x2 + k_y1y2 + i(k_x1y2 - k_y1x2)]
kxy = (K_at(T1+h, T2+h) - K_at(T1+h, T2-h) - K_at(T1-h, T2+h) + K_at(T1-h, T2-h)) / (4*h*h)
kydy = (K_at(T1+1j*h, T2+1j*h) - K_at(T1+1j*h, T2-1j*h) - K_at(T1-1j*h, T2+1j*h) + K_at(T1-1j*h, T2-1j*h)) / (4*h*h)
kxdy = (K_at(T1+h, T2+1j*h) - K_at(T1+h, T2-1j*h) - K_at(T1-h, T2+1j*h) + K_at(T1-h, T2-1j*h)) / (4*h*h)
kydx = (K_at(T1+1j*h, T2+h) - K_at(T1+1j*h, T2-h) - K_at(T1-1j*h, T2+h) + K_at(T1-1j*h, T2-h)) / (4*h*h)
g12 = 0.25 * (kxy + kydy + 1j * (kxdy - kydx))

detg_raw = g11 * g22 - np.abs(g12)**2
# Physically det g > 0; in the small-y region instanton-series truncation (|Q|>1 is skipped) produces spurious negative numerical values -> clip and flag
detg = np.clip(detg_raw, 0, None)
artifact = detg_raw < 0
print("artifact (det g<0, truncation-invalid) fraction: %.3f" % float(artifact.mean()))

# Scalar curvature (special Kähler geometry): R is proportional to -∂∂bar log det g; take a Laplacian-type magnitude
logdet = np.log(detg + 1e-8)
# Approximate the ∂_i ∂_ibar structure with the real-coordinate Laplacian (z=x+iy, ∂∂bar=(1/4)(∂xx+∂yy))
def lap2(F, h2=0.02):
    i1 = np.linspace(0.45, 2.6, N)
    dFdy2 = np.gradient(np.gradient(F, i1, axis=0), i1, axis=0)
    dFdx2 = np.gradient(np.gradient(F, i1, axis=1), i1, axis=1)
    return dFdy2 + dFdx2
Rapprox = -0.25 * lap2(logdet) / (detg + 1e-4)
Rapprox = np.nan_to_num(Rapprox, nan=0.0, posinf=0.0, neginf=0.0)
Rapprox = np.clip(Rapprox, -5, 5)
# asinh compression: spreads out small values and avoids saturating large ones, so the heatmap is not almost all white
Rdisp = np.arcsinh(Rapprox)

# ---- Plotting ----
plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
fig = plt.figure(figsize=(20, 15))
fig.patch.set_facecolor("#0b1020")
gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.22)

def style_ax(ax):
    ax.set_facecolor("#0f1730")
    for s in ax.spines.values():
        s.set_color("#26345c")
    ax.tick_params(colors="#9fb0d0", labelsize=9)
    ax.xaxis.label.set_color("#e8eefc")
    ax.yaxis.label.set_color("#e8eefc")
    ax.title.set_color="#7aa2ff"

# 1) Kähler potential surface
ax1 = fig.add_subplot(gs[0, 0], projection="3d")
ax1.plot_surface(Y1, Y2, K, cmap="inferno", linewidth=0, antialiased=True, alpha=0.95)
ax1.set_title("Kähler potential  K = −log e^(−K)  (with instantons)", color="#7aa2ff", fontsize=13)
ax1.set_xlabel("y₁ = Im t₁"); ax1.set_ylabel("y₂ = Im t₂"); ax1.set_zlabel("K")
ax1.view_init(elev=32, azim=-52)
ax1.xaxis.pane.fill = ax1.yaxis.pane.fill = ax1.zaxis.pane.fill = False
for p in (ax1.xaxis, ax1.yaxis, ax1.zaxis):
    p.pane.set_alpha(0)
    p._axinfo["grid"]["color"] = (0.15, 0.2, 0.35, 0.5)

# 2) Metric determinant heatmap + contours
ax2 = fig.add_subplot(gs[0, 1])
style_ax(ax2)
im = ax2.imshow(detg, origin="lower", extent=[y1[0], y1[-1], y2[0], y2[-1]],
                cmap="magma", aspect="auto")
cs = ax2.contour(Y1, Y2, K, levels=14, colors="#7aa2ff", linewidths=0.5, alpha=0.6)
ax2.set_title("det g_{i j̄}  (Weil–Petersson volume) + K contours", fontsize=13)
ax2.set_xlabel("y₁"); ax2.set_ylabel("y₂")
plt.colorbar(im, ax=ax2, fraction=0.046, pad=0.04, label="det g")

# 3) Scalar curvature heatmap
ax3 = fig.add_subplot(gs[1, 0])
style_ax(ax3)
im3 = ax3.imshow(Rdisp, origin="lower", extent=[y1[0], y1[-1], y2[0], y2[-1]],
                 cmap="RdBu_r", aspect="auto", vmin=-np.nanmax(np.abs(Rdisp)), vmax=np.nanmax(np.abs(Rdisp)))
ax3.set_title("Scalar curvature  R  ∼ −∂∂̄ log det g  (asinh scale)", fontsize=13)
ax3.set_xlabel("y₁"); ax3.set_ylabel("y₂")
# Mark the region where instanton-series truncation fails (|Q|→1, the e^-K expansion is no longer reliable)
ax3.axvline(y1[0] + 0.30, color="#ffb45a", ls="--", lw=1.2, alpha=0.9)
ax3.text(y1[0] + 0.33, y2[-1]*0.95, "series-truncation\nboundary", color="#ffb45a", fontsize=9)
ax3.text(1.6, (y2[0]+y2[-1])/2, "large-volume\n(smooth, classical)", color="#cfe0ff", fontsize=10,
         ha="center", va="center", alpha=0.7)
plt.colorbar(im3, ax=ax3, fraction=0.046, pad=0.04, label="R (a.u.)")

# 4) det g surface (3D, to see the spike structure)
ax4 = fig.add_subplot(gs[1, 1], projection="3d")
dz = np.clip(detg, 0, np.nanpercentile(detg, 97))
ax4.plot_surface(Y1, Y2, dz, cmap="viridis", linewidth=0, antialiased=True, alpha=0.95)
ax4.set_title("Metric determinant: conifold peak structure", color="#7aa2ff", fontsize=13)
ax4.set_xlabel("y₁ = Im t₁"); ax4.set_ylabel("y₂ = Im t₂"); ax4.set_zlabel("det g")
ax4.view_init(elev=28, azim=-58)
ax4.xaxis.pane.fill = ax4.yaxis.pane.fill = ax4.zaxis.pane.fill = False
for p in (ax4.xaxis, ax4.yaxis, ax4.zaxis):
    p.pane.set_alpha(0)
    p._axinfo["grid"]["color"] = (0.15, 0.2, 0.35, 0.5)

fig.suptitle("X₁₈ Kähler Moduli Space — Special Geometry (real complex geometry, not discrete counts)",
             color="#e8eefc", fontsize=17, y=0.97)
fig.text(0.5, 0.012,
         "e^(−K) = (4/3)(8y₁³+12y₁²y₂) + Σ n_(d₁,d₂)·[Li₃/Li₂ instanton corrections]  |  "
         "g_{i j̄}=∂_i∂_j̄ K  |  instantons from sr_exact_solver\n"
         "Honest note: geometry is smooth at large volume; structure concentrates at the small-y "
         "conifold series boundary (dashed line), where truncation is unreliable — NOT new topology.",
         ha="center", color="#9fb0d0", fontsize=9)

OUT = os.path.join(HERE, "results2", "MODULI_GEOMETRY.png")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, dpi=130, facecolor=fig.get_facecolor(), bbox_inches="tight")
print("wrote", OUT, os.path.getsize(OUT), "bytes")
print("K range:", float(K.min()), float(K.max()))
print("det g range:", float(np.nanmin(detg)), float(np.nanmax(detg)))
print("finite det g:", int(np.isfinite(detg).sum()), "/", detg.size)
