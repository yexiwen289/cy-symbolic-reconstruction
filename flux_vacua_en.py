"""
flux_vacua.py — Search for IIB flux compactification vacua on the two-parameter X_8(1,1,2,2,2) moduli space

Physics setup:
  Superpotential W = W0 + A1 exp(2 pi i a1 t1) + A2 exp(2 pi i a2 t2)
  (this is the KKLT form W0 + A exp(-a rho) with rho=-i t, a=2 pi a_i;
   |W_inst| ~ exp(-2 pi a_i y_i), consistent with the large-volume instanton q_i=e^{2 pi i t_i})
  K = -log e^{-K}, with e^{-K} from cy_periods2.eK_inv (including cross instantons)
  g_{i jbar}=d_i d_jbar K  (cy_periods2.metric_numeric)
  V = e^K ( g^{i jbar} D_i W conj(D_j W) - 3 |W|^2 ),  D_i W = d_i W + (d_i K) W

Comparison: cross instantons = {(1,1),(2,1),(2,2),(3,1),(3,2),(3,3)} (both d1,d2 nonzero)
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize
from cy_periods2 import eK_inv, metric_numeric, prepare_instantons, polylog_series
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa

NDC = prepare_instantons(dmax=3)
CROSS = {(d1, d2) for (d1, d2) in NDC if d1 > 0 and d2 > 0}
ND_NOCROSS = {k: v for k, v in NDC.items() if k not in CROSS}


def potential(t1, t2, nd, W0, A1, A2, a1=1.0, a2=1.0, h=1e-4):
    """V(T1,T2), t_i complex values can be broadcast. d_i K uses central differences, g_{i jbar} reuses metric_numeric."""
    t1 = np.asarray(t1, np.complex128)
    t2 = np.asarray(t2, np.complex128)

    def Kv(a, b):
        return -np.log(eK_inv(a, b, nd, dmax=3))

    # Wirtinger: d_t K = 0.5 (d_x - i d_y)
    Kx1 = (Kv(t1 + h, t2) - Kv(t1 - h, t2)) / (2 * h)
    Ky1 = (Kv(t1 + 1j * h, t2) - Kv(t1 - 1j * h, t2)) / (2 * h)
    Kx2 = (Kv(t1, t2 + h) - Kv(t1, t2 - h)) / (2 * h)
    Ky2 = (Kv(t1, t2 + 1j * h) - Kv(t1, t2 - 1j * h)) / (2 * h)
    dK1 = 0.5 * (Kx1 - 1j * Ky1)
    dK2 = 0.5 * (Kx2 - 1j * Ky2)

    e1 = np.exp(2j * np.pi * a1 * t1)
    e2 = np.exp(2j * np.pi * a2 * t2)
    W = W0 + A1 * e1 + A2 * e2
    dW1 = 2j * np.pi * a1 * A1 * e1
    dW2 = 2j * np.pi * a2 * A2 * e2
    DW1 = dW1 + dK1 * W
    DW2 = dW2 + dK2 * W

    G = metric_numeric(t1, t2, nd, h=h, dmax=3)
    det = G[..., 0, 0] * G[..., 1, 1] - G[..., 0, 1] * G[..., 1, 0]
    ginv11 = G[..., 1, 1] / det
    ginv22 = G[..., 0, 0] / det
    ginv12 = -G[..., 0, 1] / det
    ginv21 = -G[..., 1, 0] / det
    kin = (ginv11 * np.abs(DW1) ** 2 + ginv22 * np.abs(DW2) ** 2
           + ginv12 * DW1 * np.conj(DW2) + ginv21 * DW2 * np.conj(DW1))
    V = np.exp(Kv(t1, t2)) * (kin - 3 * np.abs(W) ** 2)
    return np.real_if_close(V)


def scan_and_minimize(nd, W0, A1, A2, a1=1.0, a2=1.0, label=""):
    """Scan y1,y2 on the x1=x2=0 axion slice, then run 4D optimization from multiple starting points."""
    ys = np.linspace(1.05, 6.0, 90)
    Y1, Y2 = np.meshgrid(ys, ys, indexing="ij")
    T1 = 0j + 1j * Y1
    T2 = 0j + 1j * Y2
    Vg = potential(T1, T2, nd, W0, A1, A2, a1, a2)
    imin = np.unravel_index(np.nanargmin(Vg), Vg.shape)
    y1g, y2g = Y1[imin], Y2[imin]

    def obj(v):
        x1, y1, x2, y2 = v
        if y1 < 0.6 or y2 < 0.6 or y1 > 30 or y2 > 30:
            return 1e3
        return float(potential(x1 + 1j * y1, x2 + 1j * y2, nd, W0, A1, A2, a1, a2))

    best = None
    starts = [(0, y1g, 0, y2g), (0, 1.2, 0, 1.2), (0, 2.0, 0, 1.5),
              (0.5, 1.5, 0.5, 1.5), (0, 3.0, 0, 2.0)]
    for s in starts:
        r = minimize(obj, s, method="Nelder-Mead",
                     options={"xatol": 1e-8, "fatol": 1e-14, "maxiter": 4000})
        if best is None or r.fun < best.fun:
            best = r
    x1, y1, x2, y2 = best.x
    t1, t2 = x1 + 1j * y1, x2 + 1j * y2

    # Mass matrix: 4D Hessian w.r.t (x1,y1,x2,y2), then normalize by the metric to get physical mass^2 (m^2 ~ eigen(H)/g_ii)
    e = 2e-3
    V0 = obj(best.x)
    H = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            vp = best.x.copy(); vp[i] += e; vp[j] += e
            vm = best.x.copy(); vm[i] -= e; vm[j] -= e
            vpm = best.x.copy(); vpm[i] += e; vpm[j] -= e
            vmp = best.x.copy(); vmp[i] -= e; vmp[j] += e
            H[i, j] = (obj(vp) - obj(vpm) - obj(vmp) + obj(vm)) / (4 * e * e)
    G = metric_numeric(t1, t2, nd, h=1e-4, dmax=3)
    g11, g22 = float(np.real(G[0, 0])), float(np.real(G[1, 1]))
    # Kinetic term for each complex scalar modulus ~ g_i |d t_i|^2 = g_i (dx_i^2+dy_i^2)/2 (t=(x+iy), real components normalized)
    # Hence approximately m_i^2 ~ (H_ii+H_{i+?}) / (2 g_i); use 2x2 block eigenvalues/g
    H1 = np.array([[H[0, 0], H[0, 1]], [H[1, 0], H[1, 1]]])
    H2 = np.array([[H[2, 2], H[2, 3]], [H[3, 2], H[3, 3]]])
    m1sq = np.linalg.eigvalsh(H1) / (2 * g11)
    m2sq = np.linalg.eigvalsh(H2) / (2 * g22)
    allm = np.sort(np.concatenate([m1sq, m2sq]))

    # SUSY breaking: F_i = D_i W / sqrt(g) at vacuum; compare |F| with m_{3/2}=e^{K/2}|W|
    EW = eK_inv(t1, t2, nd, dmax=3)
    K0 = -np.log(EW)
    hh = 1e-4
    def Kv(a, b): return -np.log(eK_inv(a, b, nd, dmax=3))
    dK1 = 0.5 * ((Kv(t1 + hh, t2) - Kv(t1 - hh, t2)) / (2 * hh)
                 - 1j * (Kv(t1 + 1j * hh, t2) - Kv(t1 - 1j * hh, t2)) / (2 * hh))
    dK2 = 0.5 * ((Kv(t1, t2 + hh) - Kv(t1, t2 - hh)) / (2 * hh)
                 - 1j * (Kv(t1, t2 + 1j * hh) - Kv(t1, t2 - 1j * hh)) / (2 * hh))
    e1 = np.exp(2j * np.pi * a1 * t1); e2 = np.exp(2j * np.pi * a2 * t2)
    W = W0 + A1 * e1 + A2 * e2
    DW1 = 2j * np.pi * a1 * A1 * e1 + dK1 * W
    DW2 = 2j * np.pi * a2 * A2 * e2 + dK2 * W
    F1 = np.abs(DW1) / np.sqrt(g11); F2 = np.abs(DW2) / np.sqrt(g22)
    m32 = np.exp(K0 / 2) * np.abs(W)
    susy_break = float(min(F1, F2) / m32) if m32 > 0 else None

    return dict(label=label, vac=(float(x1), float(y1), float(x2), float(y2)),
                Vmin=float(V0), H=H, masses2=allm, F=(float(F1), float(F2)),
                m32=float(m32), susy_ratio=susy_break,
                grid=(ys, Y1, Y2, Vg))


def main():
    np.set_printoptions(precision=4, suppress=True)
    # Parameters: KKLT type, small W0 to obtain a large-volume AdS vacuum
    params = [(1e-3, 1.0, 1.0), (3e-3, 1.0, 1.0), (1e-2, 1.0, 1.0)]
    results = {}
    for W0, A1, A2 in params:
        r_no = scan_and_minimize(ND_NOCROSS, W0, A1, A2, label=f"no-cross W0={W0}")
        r_cr = scan_and_minimize(NDC, W0, A1, A2, label=f"cross W0={W0}")
        results[str(W0)] = {"no": r_no, "cross": r_cr}
        print(f"\n=== W0={W0} ===")
        for r in (r_no, r_cr):
            print(f"  {r['label']}: vac={r['vac']} Vmin={r['Vmin']:.6e}")
            print(f"     masses2={r['masses2']}  F={r['F']} m32={r['m32']:.3e} susy_ratio={r['susy_ratio']:.3e}")

    # 3D landscape plot (W0=1e-3, including cross terms)
    r = results["0.001"]["cross"]
    ys, Y1, Y2, Vg = r["grid"]
    fig = plt.figure(figsize=(18, 5))
    ax = fig.add_subplot(131, projection="3d")
    ax.plot_surface(Y1, Y2, np.clip(Vg, None, 0), cmap="viridis", alpha=0.9)
    ax.set_xlabel("y1"); ax.set_ylabel("y2"); ax.set_zlabel("V")
    ax.set_title("V with cross instantons (W0=1e-3)")
    ax2 = fig.add_subplot(132)
    lv = np.clip(Vg, -1e-5, 1e-6)
    cs = ax2.contourf(Y1, Y2, lv, 30, cmap="RdBu_r")
    ax2.plot(r["vac"][1], r["vac"][3], "k*", ms=14)
    ax2.set_xlabel("y1"); ax2.set_ylabel("y2"); ax2.set_title("V contour + vacuum")
    fig.colorbar(cs, ax=ax2)
    ax3 = fig.add_subplot(133)
    rn = results["0.001"]["no"]
    dV = Vg - rn["grid"][3]
    cs3 = ax3.contourf(Y1, Y2, dV, 30, cmap="RdBu_r")
    ax3.set_xlabel("y1"); ax3.set_ylabel("y2"); ax3.set_title("Delta V = V_cross - V_nocross")
    fig.colorbar(cs3, ax=ax3)
    plt.tight_layout()
    plt.savefig("results2/flux_vacua.png", dpi=130)

    import json
    out = {}
    for k, v in results.items():
        out[k] = {}
        for tag, r in v.items():
            out[k][tag] = {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv)
                           for kk, vv in r.items() if kk != "grid"}
    json.dump(out, open("results2/flux_vacua.json", "w"), indent=2)
    print("\nSaved results2/flux_vacua.png and flux_vacua.json")


if __name__ == "__main__":
    main()
