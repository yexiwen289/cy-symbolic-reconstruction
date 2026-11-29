"""
metric_reconstruct2.py — Two-parameter Calabi-Yau moduli space metric reconstruction main program
================================================================

Pipeline:
  [1] PF/Yukawa data (cy_periods2, strictly from CFKMP (6.1),(8.5))
  [2] 2D Möbius inversion consistency check
  [3] Cross-polylogarithm symbolic discovery at the e^{-K} level (HAE block prior, symbolic_geometry2)
  [4] Closed-form e^{-K} and the 2x2 metric matrix; cross-validation and extrapolation
  [5] Degeneration proof in the classical limit; curvature scalar; issues specific to two parameters
  [6] Monodromy symmetry verification
Output: JSON, plots and report data under results2/.
"""

from __future__ import annotations
import os
import json
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cy_periods2 import (prepare_instantons, eK_inv, metric_numeric,
                         yukawa_lambert, mobius, polylog_series)
from symbolic_geometry2 import discover_eK, CrossFeatureLibrary

OUT = "/workspace/results2"
os.makedirs(OUT, exist_ok=True)


# ---------------------------------------------------------------------------
# Classical analytic metric (for the degeneration proof)
# ---------------------------------------------------------------------------
def classical_metric(y1, y2):
    """g^{cl}_{i jbar}=(1/4) ∂_{y_i}∂_{y_j} K_cl, K_cl=-log[(32/3)y1^3+16y1^2y2]."""
    y1, y2 = np.asarray(y1, float), np.asarray(y2, float)
    E = (32.0 / 3.0) * y1 ** 3 + 16.0 * y1 ** 2 * y2
    E1 = 32.0 * y1 ** 2 + 32.0 * y1 * y2      # dE/dy1
    E2 = 16.0 * y1 ** 2                        # dE/dy2
    E11 = 64.0 * y1 + 32.0 * y2
    E22 = np.zeros_like(E)
    E12 = 32.0 * y1
    g11 = 0.25 * (-E11 / E + (E1 / E) ** 2)
    g22 = 0.25 * (-E22 / E + (E2 / E) ** 2)
    g12 = 0.25 * (-E12 / E + (E1 * E2) / E ** 2)
    return g11, g12, g22


def curvature_scalar(t1, t2, n_dict, h=6e-2, dmax=3):
    """
    Scalar curvature R of the 2D Kähler metric: R = -g^{i jbar} ∂_i ∂_jbar log det g.

    Numerical stability strategy: both the metric and log det are computed with the same larger central-difference step h,
    avoiding the nested amplification of "small-step metric + still smaller-step differencing". For the analytically smooth e^{-K},
    the 3-point central-difference error at h~6e-2 is O(h^2)~4e-3, far smaller than the noise of nested differencing.
    """
    t1 = np.asarray(t1, np.complex128)
    t2 = np.asarray(t2, np.complex128)

    def gv(a, b):
        return metric_numeric(a, b, n_dict, h=h, dmax=dmax)

    def LD(a, b):
        g = gv(a, b)
        det = g[..., 0, 0] * g[..., 1, 1] - g[..., 0, 1] * g[..., 1, 0]
        return np.log(np.abs(det) + 1e-300), g, det

    _, G, det = LD(t1, t2)
    l11 = (LD(t1 + h, t2)[0] - 2 * LD(t1, t2)[0] + LD(t1 - h, t2)[0]) / (h * h)
    l22 = (LD(t1, t2 + h)[0] - 2 * LD(t1, t2)[0] + LD(t1, t2 - h)[0]) / (h * h)
    l12 = (LD(t1 + h, t2 + h)[0] - LD(t1 + h, t2 - h)[0]
           - LD(t1 - h, t2 + h)[0] + LD(t1 - h, t2 - h)[0]) / (4 * h * h)

    ginv = np.empty_like(G)
    ginv[..., 0, 0] = G[..., 1, 1] / det
    ginv[..., 1, 1] = G[..., 0, 0] / det
    ginv[..., 0, 1] = -G[..., 0, 1] / det
    ginv[..., 1, 0] = -G[..., 1, 0] / det
    R = -(ginv[..., 0, 0] * l11 + ginv[..., 1, 1] * l22
          + ginv[..., 0, 1] * l12 + ginv[..., 1, 0] * l12)
    return np.real(R)


# ---------------------------------------------------------------------------
# Monodromy verification
# ---------------------------------------------------------------------------
def monodromy_check():
    """
    CFKMP: T_infty: (t1,t2)->(t1-t2, -t2+1) induces (j,k)->(j,j-k),
    i.e. n_{j,k}=n_{j,j-k}. Verify that our instanton number table satisfies this quantum symmetry,
    and list the characteristic structure of the LCS monodromy matrix (Sp(6,Z), not SL(2,Z)).
    """
    nd = prepare_instantons(dmax=3)
    # Only check terms whose symmetric partner (j, j-k) is also inside the truncation set d1+d2<=3;
    # otherwise it is a spurious violation caused by truncation (e.g. the partner (4,4) of (4,0) is truncated).
    sym_ok = True
    detail, checked = [], []
    def kept(j, k):
        return (j, k) in nd and j + k <= 3
    for (j, k), n in nd.items():
        if j >= 1:
            kk = j - k
            if kept(j, kk):
                checked.append((j, k))
                if n == 0 and nd[(j, kk)] == 0:
                    continue
                other = nd[(j, kk)]
                if other != n:
                    sym_ok = False
                    detail.append(((j, k), n, (j, kk), other))
    return {
        "T_infty": "(t1,t2) -> (t1-t2, -t2+1)",
        "quantum_symmetry": "n_{j,k} = n_{j,j-k} for j>=1 (where both in truncation)",
        "checked_pairs": checked,
        "satisfied": sym_ok,
        "violations": detail,
        "monodromy_group": "Sp(6,Z) (b11=2 => 6 periods), NOT SL(2,Z)",
        "note": "SL(2,Z) 适用于 T^2/椭圆曲线; 本模型 LCS 单值是 4x4 Jordan 块 + 2x2 块.",
    }


# ---------------------------------------------------------------------------
# Main workflow
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    nd = prepare_instantons(dmax=3)
    print("=" * 72)
    print("双参数 Calabi-Yau (P^4_(1,1,2,2,2)[8]) 模空间度规符号重构")
    print("=" * 72)

    # [1] Instanton numbers
    print("\n[1] PF/Yukawa 导出的瞬子数 (d1+d2<=3):")
    for k in sorted(nd, key=lambda x: (sum(x), x)):
        if sum(k) <= 3:
            print(f"      n_{{{k[0]},{k[1]}}} = {nd[k]}")

    # [2] Symbolic discovery (strong instanton region, ensures high-order terms are exact)
    print("\n[2] e^{-K} 交叉多重对数符号发现 (HAE 块先验 + OMP):")
    rng = np.random.default_rng(11)
    N = 1200
    t1 = rng.uniform(0, 1, N) + 1j * rng.uniform(1.3, 2.6, N)
    t2 = rng.uniform(0, 1, N) + 1j * rng.uniform(1.3, 2.6, N)
    fit, lib = discover_eK(t1, t2, nd, dmax=3, max_terms=14, hae_blocks=True)
    print(f"      训练集 R^2 = {fit.r2:.12f}, max|err| = {fit.max_abs_err:.3e}")
    print(f"      选中的基函数:")
    for c, n in zip(fit.coeffs, fit.names):
        print(f"        {n:26s} {c:+.6e}")

    # [3] Extrapolation validation: train in the strong instanton region, test in the weak instanton region (large y)
    print("\n[3] 外推验证 (训练 y∈[1.3,2.6], 测试 y∈[4,8]):")
    te1 = rng.uniform(0, 1, 400) + 1j * rng.uniform(4, 8, 400)
    te2 = rng.uniform(0, 1, 400) + 1j * rng.uniform(4, 8, 400)
    Xtr, _, _ = lib.build(t1, t2)
    Xte, _, _ = lib.build(te1, te2)
    ytr = eK_inv(t1, t2, nd, dmax=3).ravel()
    yte = eK_inv(te1, te2, nd, dmax=3).ravel()
    # Extrapolate with the trained coefficients (fit coefficients are in the fit object; the full coefficient vector must be rebuilt)
    # OMP2.fit only stores the selected columns; redo least squares on all selected columns for extrapolation
    sel = fit.selected
    pred_te = Xte[:, sel] @ fit.coeffs + fit.intercept
    pred_tr = Xtr[:, sel] @ fit.coeffs + fit.intercept
    r2_te = 1 - np.sum((yte - pred_te) ** 2) / np.sum((yte - yte.mean()) ** 2)
    r2_tr = 1 - np.sum((ytr - pred_tr) ** 2) / np.sum((ytr - ytr.mean()) ** 2)
    print(f"      训练 R^2={r2_tr:.10f}, 外推 R^2={r2_te:.10f}")
    print(f"      外推 max abs err = {np.max(np.abs(yte - pred_te)):.3e}")

    # [4] Metric matrix sampling and classical degeneration
    print("\n[4] 2x2 度规矩阵与经典极限:")
    metric_samples = []
    for (y1, y2) in [(2.0, 2.0), (4.0, 3.0), (8.0, 8.0), (20.0, 15.0)]:
        tt1, tt2 = 0.3 + 1j * y1, 0.1 + 1j * y2
        G = metric_numeric(tt1, tt2, nd)
        gc = classical_metric(y1, y2)
        dev = [abs(G[0, 0] / gc[0] - 1), abs(G[0, 1] / gc[1] - 1),
               abs(G[1, 1] / gc[2] - 1)]
        metric_samples.append({
            "y1": y1, "y2": y2,
            "g": [[str(G[0, 0]), str(G[0, 1])], [str(G[1, 0]), str(G[1, 1])]],
            "g_classical": [float(gc[0]), float(gc[1]), float(gc[2])],
            "rel_dev": [float(x) for x in dev],
        })
        print(f"      y=({y1:4.1f},{y2:4.1f}): dev(g11,g12,g22) = "
              f"{dev[0]:.2e}, {dev[1]:.2e}, {dev[2]:.2e}")

    # [5] Monodromy group
    print("\n[5] 单值群/量子对称性验证:")
    mono = monodromy_check()
    print(f"      T_inf = {mono['T_infty']}")
    print(f"      n_(j,k)=n_(j,j-k) 满足: {mono['satisfied']}")
    print(f"      单值群: {mono['monodromy_group']}")

    # [6] Plotting
    print("\n[6] 生成可视化 ...")
    plot_results(nd, fit, lib)

    # Summary
    summary = {
        "model": "P^4_(1,1,2,2,2)[8]",
        "instanton_numbers": {f"({k[0]},{k[1]})": nd[k] for k in sorted(nd)},
        "discovered_blocks": {n: float(c) for n, c in zip(fit.names, fit.coeffs)},
        "hae": fit.hae_detail,
        "r2_train": float(r2_tr),
        "r2_extrapolate": float(r2_te),
        "max_extrap_err": float(np.max(np.abs(yte - pred_te))),
        "metric_samples": metric_samples,
        "monodromy": mono,
        "elapsed_sec": float(time.time() - t0),
    }
    with open(f"{OUT}/reconstruction2.json", "w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"\n完成, 用时 {time.time()-t0:.1f}s. 结果在 {OUT}/")
    return summary


def plot_results(nd, fit, lib):
    """Residual plot + e^{-K}/metric/curvature distribution plots."""
    rng = np.random.default_rng(3)
    # Residual plot: training vs extrapolation
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    N = 500
    t1 = rng.uniform(0, 1, N) + 1j * rng.uniform(1.3, 2.6, N)
    t2 = rng.uniform(0, 1, N) + 1j * rng.uniform(1.3, 2.6, N)
    X, _, _ = lib.build(t1, t2)
    y = eK_inv(t1, t2, nd, dmax=3).ravel()
    pred = X[:, fit.selected] @ fit.coeffs + fit.intercept
    ax[0].scatter(y, pred, s=8, alpha=0.5)
    ax[0].plot([y.min(), y.max()], [y.min(), y.max()], "r--", lw=1)
    ax[0].set_xlabel("e^{-K} PF data"); ax[0].set_ylabel("analytic")
    ax[0].set_title(f"Train R^2={fit.r2:.10f}")
    ax[1].hist(y - pred, bins=40, color="steelblue", edgecolor="none")
    ax[1].set_xlabel("residual"); ax[1].set_ylabel("count")
    ax[1].set_title(f"max|res|={np.max(np.abs(y-pred)):.2e}")
    plt.tight_layout()
    plt.savefig(f"{OUT}/residuals2.png", dpi=110)
    plt.close()

    # 2D surfaces: e^{-K}, g11, scalar curvature R
    ngrid = 36
    y1g = np.linspace(1.3, 3.0, ngrid)
    y2g = np.linspace(1.3, 3.0, ngrid)
    Y1, Y2 = np.meshgrid(y1g, y2g)
    T1 = 0.2 + 1j * Y1
    T2 = 0.1 + 1j * Y2
    E = eK_inv(T1, T2, nd, dmax=3)
    G = metric_numeric(T1, T2, nd, h=2e-3, dmax=3)
    R = curvature_scalar(T1, T2, nd, h=6e-2)

    fig = plt.figure(figsize=(15, 4.2))
    for idx, (Z, title, cmap) in enumerate([
        (E, "e^{-K}", "viridis"),
        (np.real(G[..., 0, 0]), "g_{1 bar1}", "magma"),
        (R, "Scalar curvature R", "RdBu_r"),
    ], 1):
        a = fig.add_subplot(1, 3, idx, projection="3d")
        a.plot_surface(Y1, Y2, np.real(Z), cmap=cmap, linewidth=0, antialiased=True, alpha=0.9)
        a.set_xlabel("y1"); a.set_ylabel("y2"); a.set_zlabel(title)
        a.set_title(title)
    plt.tight_layout()
    plt.savefig(f"{OUT}/curvature2.png", dpi=110)
    plt.close()

    # Off-diagonal metric element (cross term specific to two parameters)
    fig, a = plt.subplots(figsize=(6, 4.6))
    c = a.contourf(Y1, Y2, np.real(np.abs(G[..., 0, 1])), levels=30, cmap="plasma")
    plt.colorbar(c, ax=a, label="|g_{1 bar2}|")
    a.set_xlabel("y1"); a.set_ylabel("y2")
    a.set_title("Off-diagonal metric (cross modulus)")
    plt.tight_layout()
    plt.savefig(f"{OUT}/cross_metric2.png", dpi=110)
    plt.close()


if __name__ == "__main__":
    main()
