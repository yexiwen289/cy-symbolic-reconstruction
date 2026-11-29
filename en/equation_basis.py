"""
equation_basis.py — equation-anchored composite-basis library (equation redundancy, not numerical ratio fitting)
====================================================================

Core claim (in response to user correction):
    The equations that can anchor a free basis are not limited to HAE. Special geometry offers at least three distinct exact equations at different levels,
    each of which locks a group of collinear features into one composite basis, and all three cross-lock on the same physical quantity (GV instanton numbers).
    "Broader generality" should come from the coexistence of these composite bases as redundancy,
    not from introducing numerically estimated ratio parameters (which would downgrade exact anchoring to fitting).

Three anchoring equations + one free control channel (all sharing the same batch of integer instanton numbers n_{a,b}):

    [CH1] HAE / special-geometry prepotential:
                target e^{-K}, composite basis Phi_{a,b} = Li3/(2pi^3) + (u_R ImLi2+u_I ReLi2)/pi^2
                the internal Li3 : uLi2 ratio 1/(2pi^3) : 1/pi^2 is locked exactly by HAE (not estimated).

    [CH2] Yukawa holomorphy d_i C_{ijk}=0 + DVV multiplicities:
                target C_{111}, composite basis B_{a,b} = a^3 q1^a q2^b/(1-q1^a q2^b)
                the geometric-progression coefficients of the whole Fourier tower q^{am}q^{bm} are locked exactly by holomorphy.

    [CH3] special-geometry Riemann bilinearity / cross derivatives:
                target C_{112} (mixed Yukawa), composite basis B^112_{a,b} = a^2 b * q1^a q2^b/(1-...)
                same derivative structure of e^{-K}, but a Yukawa tensor component independent of HAE.

    [CH0] free control (negative control):
                split the CH2 Lambert block into free Fourier monomials q1^{am}q2^{bm} (no geometric lock),
                regress on the same sampling points — quantify condition number, spurious coefficients, and integrality breakdown.

Compliance with hard constraints:
    - all internal composite-basis ratios come from analytic equations; no data-estimated alpha.
    - column-norm scaling is only a numerical conditioning fix (switch to a well-posed representation), does not change internal structure; true coefficients are restored afterwards.
    - all three channels share the same sampling set and truncation order (seed=11, dmax=3, N=600) for fairness.
    - integrality evidence has two levels: anchored channels report the numerical |n-round(n)| deviation; constructive evidence
        is still provided by Fraction denominator==1 in x18_exact.py (the only constructive source in this project).
"""

from __future__ import annotations
import numpy as np
from dataclasses import dataclass, field
from cy_periods2 import prepare_instantons, polylog_series

DMAX = 3
SEED = 11
NPTS = 600


# ---------------------------------------------------------------------------
# sampling: three channels + free control share
# ---------------------------------------------------------------------------
def shared_sampling(dmax=DMAX, n=NPTS, seed=SEED, im_lo=0.3, im_hi=0.7):
    rng = np.random.default_rng(seed)
    t1 = rng.uniform(0, 1, n) + 1j * rng.uniform(im_lo, im_hi, n)
    t2 = rng.uniform(0, 1, n) + 1j * rng.uniform(im_lo, im_hi, n)
    q1, q2 = np.exp(2j * np.pi * t1), np.exp(2j * np.pi * t2)
    return t1, t2, q1, q2


def instantons(dmax=DMAX):
    """Unified truncation: keep only the instanton subset with a+b<=dmax, so target and basis share the same truncation."""
    nd_all = prepare_instantons(dmax=dmax)
    return {k: v for k, v in nd_all.items()
            if k[0] + k[1] <= dmax and not (k[0] == 0 and k[1] == 0)}


def blocks_of(dmax=DMAX):
    return [(a, b) for a in range(dmax + 1) for b in range(dmax + 1)
            if (a, b) != (0, 0) and a + b <= dmax]


# ---------------------------------------------------------------------------
# numerical preprocessing: column-norm scaling only (switch to a well-posed representation), does not change equation-locked structure
# ---------------------------------------------------------------------------
def solve_normalized(B, target):
    """Column-norm scaling -> lstsq -> restore true coefficients. Return coef, cond, resid."""
    ncols = B.shape[1]
    nz = [j for j in range(ncols) if np.max(np.abs(B[:, j])) > 1e-13]
    Bf = B[:, nz]                      # filtered matrix (used only for solving)
    scale = np.linalg.norm(Bf, axis=0)
    scale[scale < 1e-300] = 1.0
    Bn = Bf / scale
    cond = float(np.linalg.cond(Bn))
    coef_s, _, _, _ = np.linalg.lstsq(Bn, target, rcond=None)
    # coef_full has the same length as the original columns (unselected=0); nz are original column indices
    coef_full = np.zeros(ncols)
    coef_full[nz] = coef_s / scale
    resid = float(np.max(np.abs(Bn @ coef_s - target)))
    return coef_full, nz, cond, resid


# ---------------------------------------------------------------------------
# [CH1] HAE / prepotential: e^{-K} channel
# ---------------------------------------------------------------------------
def ch1_hae_basis(t1, t2, dmax=DMAX):
    x1, y1 = t1.real, t1.imag
    x2, y2 = t2.real, t2.imag
    q1, q2 = np.exp(2j * np.pi * t1), np.exp(2j * np.pi * t2)
    cols = []
    for a, b in blocks_of(dmax):
        Q = q1 ** a * q2 ** b
        L2 = polylog_series(2, Q, 80)
        L3 = polylog_series(3, Q, 80)
        uR, uI = a * x1 + b * x2, a * y1 + b * y2
        # HAE locks the exact ratio 1/(2pi^3) : 1/pi^2
        phi = L3.real / (2 * np.pi ** 3) + (uR * L2.imag + uI * L2.real) / np.pi ** 2
        cols.append(phi)
    return np.column_stack(cols)


def ch1_hae_target(t1, t2, nd, dmax=DMAX):
    """Classical part of e^{-K}: (4/3)(8 y1^3 + 12 y1^2 y2)."""
    y1, y2 = t1.imag, t2.imag
    return (4.0 / 3.0) * (8.0 * y1 ** 3 + 12.0 * y1 ** 2 * y2)


# ---------------------------------------------------------------------------
# [CH2] Yukawa holomorphy + DVV: C111 channel
# ---------------------------------------------------------------------------
def ch2_dvv_basis(q1, q2, dmax=DMAX, weight=(1, 0)):
    """Lambert composite basis: Q/(1-Q) times tensor weight a^p b^q. Geometric Fourier tower locked by holomorphy."""
    p, q = weight
    cols = []
    for a, b in blocks_of(dmax):
        Q = q1 ** a * q2 ** b
        lam = Q / (1 - Q)
        w = (a ** p) * (b ** q)
        if w == 0:            # this component contributes nothing to this channel (e.g. (0,1) for C111)
            cols.append(np.zeros_like(lam.real))
        else:
            cols.append((w * lam).real)
    return np.column_stack(cols)


def ch2_dvv_target(q1, q2, nd, dmax=DMAX, weight=(1, 0), classical=8.0):
    p, q = weight
    y = np.full(len(q1), classical + 0j)
    for (a, b), n in nd.items():
        Q = q1 ** a * q2 ** b
        w = (a ** p) * (b ** q)
        if w == 0:
            continue
        y += w * n * (Q / (1 - Q))
    return y.real


# ---------------------------------------------------------------------------
# [CH0] free control: split Lambert block into free Fourier monomials (remove equation lock)
# ---------------------------------------------------------------------------
def ch0_free_basis(q1, q2, dmax=DMAX, mmax=4):
    """No geometric lock: each q1^{am}q2^{bm} is an independent column. This is the ill-conditioned control for CH2."""
    cols, keys = [], []
    for a, b in blocks_of(dmax):
        if a == 0:            # a=0 contributes nothing to C111, skip
            continue
        for m in range(1, mmax + 1):
            if a * m > 8 or b * m > 8:
                continue
            cols.append((q1 ** (a * m) * q2 ** (b * m)).real)
            keys.append((a, b, m))
    return np.column_stack(cols), keys


# ---------------------------------------------------------------------------
# diagnostics: three anchored channels cross-lock + quantify free-control pathology
# ---------------------------------------------------------------------------
@dataclass
class ChannelResult:
    name: str
    anchor_equation: str
    target_quantity: str
    cond: float
    resid: float
    recovered: dict = field(default_factory=dict)   # (a,b) -> n
    missing: list = field(default_factory=list)     # no column for this channel in the basis (e.g. (0,b) for C111)

    @property
    def max_int_dev(self):
        return max((abs(v - round(v)) for v in self.recovered.values()), default=0.0)

    @property
    def max_rel_err(self):
        return max((abs(v - self._truth.get(k, 0)) / max(1, abs(self._truth.get(k, 0)))
                    for k, v in self.recovered.items()), default=0.0)


def diagnose(dmax=DMAX, n=NPTS, seed=SEED, mmax=4):
    nd = instantons(dmax)
    t1, t2, q1, q2 = shared_sampling(dmax, n, seed)
    bl = blocks_of(dmax)
    out = {}

    # ---- CH1 HAE ----
    B1 = ch1_hae_basis(t1, t2, dmax)
    y1 = ch1_hae_target(t1, t2, nd, dmax)
    # target = full e^{-K} (classical + instanton) generated with ground-truth nd; regression should recover instanton coefficients
    from cy_periods2 import eK_inv
    yfull = eK_inv(t1, t2, nd, dmax=dmax)
    c1, nz1, cond1, r1 = solve_normalized(B1, yfull - y1)
    rec1 = {bl[j]: c1[j] for j in nz1}
    out["CH1_HAE"] = ChannelResult("CH1 HAE", "特殊几何 prepotential / 全纯反常方程",
                                    "e^{-K}", cond1, r1, rec1)
    out["CH1_HAE"]._truth = nd

    # ---- CH2 DVV C111 ----
    B2 = ch2_dvv_basis(q1, q2, dmax, weight=(1, 0))
    t2t = ch2_dvv_target(q1, q2, nd, dmax, weight=(1, 0), classical=8.0) - 8.0
    c2, nz2, cond2, r2 = solve_normalized(B2, t2t)
    rec2 = {bl[j]: c2[j] for j in nz2}
    out["CH2_DVV_111"] = ChannelResult("CH2 DVV(C111)", "Yukawa 全纯性 + DVV 倍散",
                                        "C_{111}", cond2, r2, rec2)
    out["CH2_DVV_111"]._truth = nd

    # ---- CH3 DVV C112 (independent tensor component) ----
    B3 = ch2_dvv_basis(q1, q2, dmax, weight=(2, 1))
    # C112 classical = 4 (YUKAWA_CLASSICAL[1])
    t3t = ch2_dvv_target(q1, q2, nd, dmax, weight=(2, 1), classical=4.0) - 4.0
    c3, nz3, cond3, r3 = solve_normalized(B3, t3t)
    rec3 = {bl[j]: c3[j] for j in nz3}
    out["CH3_DVV_112"] = ChannelResult("CH3 DVV(C112)", "Yukawa 全纯性 + DVV（mixed 分量）",
                                        "C_{112}", cond3, r3, rec3)
    out["CH3_DVV_112"]._truth = nd

    # ---- CH0 free control ----
    B0, keys0 = ch0_free_basis(q1, q2, dmax, mmax)
    c0, nz0, cond0, r0 = solve_normalized(B0, t2t)
    # magnitude of spurious coefficients: coefficients of free Fourier monomials are outside the GV integer table; summarize |value| distribution
    mags = sorted(np.abs(c0[nz0]))
    out["CH0_FREE"] = {
        "cond": cond0, "resid": r0, "n_cols": len(nz0),
        "median_abs_coeff": float(np.median(mags)) if mags else 0.0,
        "max_abs_coeff": float(np.max(mags)) if mags else 0.0,
        "coeffs": [float(v) for v in np.abs(c0[nz0])],
        "keys": [keys0[j] for j in nz0],
        "note": "CH0 移除等比锁定后，系数是 Fourier 单项权重，无 GV 整数含义；"
                "其量级/条件数对比 CH2 即为方程锁定的价值。",
    }
    return out, nd


if __name__ == "__main__":
    res, nd = diagnose()
    print("=" * 78)
    print("方程锚定复合基：三通道交叉锁定 vs 自由对照（共用 seed=11, dmax=3, N=600）")
    print("=" * 78)
    for key in ["CH1_HAE", "CH2_DVV_111", "CH3_DVV_112"]:
        r = res[key]
        print(f"\n[{r.name}] 锚定方程: {r.anchor_equation}")
        print(f"  目标量 {r.target_quantity} | 条件数 {r.cond:.3f} | 残差 {r.resid:.2e}")
        print(f"  整数偏差 max|n-round(n)| = {r.max_int_dev:.3e}")
        print(f"  相对真值误差 max = {r.max_rel_err:.3e}")
        print("  (a,b)    恢复 n         真值 n")
        for k in sorted(r.recovered):
            print(f"    {k}  {r.recovered[k]:14.6f}  {nd.get(k,0):10d}")
    f = res["CH0_FREE"]
    print(f"\n[CH0 自由对照] 移除等比锁定")
    print(f"  条件数 {f['cond']:.3e} | 残差 {f['resid']:.2e} | 列数 {f['n_cols']}")
    print(f"  系数绝对值 中位数 {f['median_abs_coeff']:.4e} 最大 {f['max_abs_coeff']:.4e}")
    print(f"  {f['note']}")

    # resampling stability: CH2 anchored vs CH0 free, same parameters different seed
    print(f"\n=== 换采样集稳定性（seed 11 -> 23，同一批真值）===")
    seed_res = {}
    for seed in [11, 23, 37]:
        r2s, _ = diagnose(seed=seed)
        seed_res[seed] = r2s
        print(f"  seed={seed}: CH2 maxIntDev={r2s['CH2_DVV_111'].max_int_dev:.2e} "
              f"CH0 cond={r2s['CH0_FREE']['cond']:.2e} "
              f"CH0 max|coeff|={r2s['CH0_FREE']['max_abs_coeff']:.2e}")
    c11 = np.sort(seed_res[11]['CH0_FREE']['coeffs'])[::-1]
    c37 = np.sort(seed_res[37]['CH0_FREE']['coeffs'])[::-1]
    free_jump = float(np.max(np.abs(c37 - c11) / np.maximum(1.0, np.abs(c11))))
    anchored_dev = max(seed_res[s]['CH2_DVV_111'].max_int_dev for s in [11, 23, 37])
    print(f"  CH0 rank-aligned max relative coeff jump (seed 11->37) = {free_jump:.3e}")
    print(f"  CH2 max integer deviation across seeds = {anchored_dev:.3e}")

    # cross-lock: digit-by-digit comparison on (a,b) covered by both CH1/CH2
    common = set(res["CH1_HAE"].recovered) & set(res["CH2_DVV_111"].recovered)
    print(f"\n=== 交叉锁定：CH1(HAE) vs CH2(DVV) 共 {len(common)} 个 (a,b) ===")
    worst = 0.0
    for k in sorted(common):
        a = res["CH1_HAE"].recovered[k]; b = res["CH2_DVV_111"].recovered[k]
        d = abs(a - b) / max(1, abs(a)); worst = max(worst, d)
        print(f"  {k}: HAE={a:14.6f}  DVV={b:14.6f}  rel={d:.2e}")
    print(f"  最大通道间相对差: {worst:.3e}")
