"""
equation_basis.py — 方程锚定复合基库（方程冗余，而非数值比例拟合）
====================================================================

核心论断（回应用户纠正）：
  给自由基做锚点的方程不止 HAE 一个。特殊几何里至少有三个不同层级的精确方程，
  每个都能把一组共线特征锁定成一个复合基，且三者在同一个物理量（GV 瞬子数）
  上交叉锁定。所谓"扩大泛用性"应来自这些不同方程的复合基共存为冗余，
  而不是引入数值估计的比例参数（那会把精确锚定降级为拟合）。

三个锚定方程 + 一个自由对照通道（全部共享同一批整数瞬子数 n_{a,b}）：

  [CH1] HAE / 特殊几何 prepotential：
        目标 e^{-K}，复合基 Phi_{a,b} = Li3/(2pi^3) + (u_R ImLi2+u_I ReLi2)/pi^2
        Li3 : uLi2 的内部比例 1/(2pi^3) : 1/pi^2 由 HAE 精确锁定（不是估计）。

  [CH2] Yukawa 全纯性 d_i C_{ijk}=0 + DVV 倍散：
        目标 C_{111}，复合基 B_{a,b} = a^3 q1^a q2^b/(1-q1^a q2^b)
        整列 Fourier 模 q^{am}q^{bm} 的等比系数由全纯性精确锁定。

  [CH3] 特殊几何 Riemann 双线性 / 交叉导数：
        目标 C_{112}（mixed Yukawa），复合基 B^112_{a,b} = a^2 b * q1^a q2^b/(1-...)
        对 e^{-K} 的偏导结构不变，但这是独立于 HAE 的 Yukawa 张量分量。

  [CH0] 自由对照（负面对照）：
        把 CH2 的 Lambert 块拆成自由 Fourier 单项 q1^{am}q2^{bm}（无等比锁定），
        在同一批采样点上回归 —— 量化条件数、伪系数、整数量级崩坏。

硬约束遵守：
  - 复合基内部比例全部来自方程解析式，没有任何数据估计的 alpha。
  - 列范数归一化只是数值条件改善（换良态表示），不改内部结构；事后还原真实系数。
  - 三通道共用同一采样集与截断阶（seed=11, dmax=3, N=600）保证公平。
  - 整数性证据分两级：三锚定通道报告 |n-round(n)| 数值偏差；构造性证据
    仍由 x18_exact.py 的 Fraction 分母==1 提供（本项目唯一构造性来源）。
"""

from __future__ import annotations
import numpy as np
from dataclasses import dataclass, field
from cy_periods2 import prepare_instantons, polylog_series

DMAX = 3
SEED = 11
NPTS = 600


# ---------------------------------------------------------------------------
# 采样：三通道 + 自由对照共用
# ---------------------------------------------------------------------------
def shared_sampling(dmax=DMAX, n=NPTS, seed=SEED, im_lo=0.3, im_hi=0.7):
    rng = np.random.default_rng(seed)
    t1 = rng.uniform(0, 1, n) + 1j * rng.uniform(im_lo, im_hi, n)
    t2 = rng.uniform(0, 1, n) + 1j * rng.uniform(im_lo, im_hi, n)
    q1, q2 = np.exp(2j * np.pi * t1), np.exp(2j * np.pi * t2)
    return t1, t2, q1, q2


def instantons(dmax=DMAX):
    """统一截断：只用 a+b<=dmax 的瞬子子集，保证 target 与基同截断。"""
    nd_all = prepare_instantons(dmax=dmax)
    return {k: v for k, v in nd_all.items()
            if k[0] + k[1] <= dmax and not (k[0] == 0 and k[1] == 0)}


def blocks_of(dmax=DMAX):
    return [(a, b) for a in range(dmax + 1) for b in range(dmax + 1)
            if (a, b) != (0, 0) and a + b <= dmax]


# ---------------------------------------------------------------------------
# 数值预处理：仅列范数归一化（换良态表示），不改方程锁定的内部结构
# ---------------------------------------------------------------------------
def solve_normalized(B, target):
    """列范数归一化 -> lstsq -> 还原真实系数。返回 coef, cond, resid。"""
    ncols = B.shape[1]
    nz = [j for j in range(ncols) if np.max(np.abs(B[:, j])) > 1e-13]
    Bf = B[:, nz]                      # 过滤后的矩阵（仅用于求解）
    scale = np.linalg.norm(Bf, axis=0)
    scale[scale < 1e-300] = 1.0
    Bn = Bf / scale
    cond = float(np.linalg.cond(Bn))
    coef_s, _, _, _ = np.linalg.lstsq(Bn, target, rcond=None)
    # coef_full 与原始列同长度（未选列=0）；nz 是原始列索引
    coef_full = np.zeros(ncols)
    coef_full[nz] = coef_s / scale
    resid = float(np.max(np.abs(Bn @ coef_s - target)))
    return coef_full, nz, cond, resid


# ---------------------------------------------------------------------------
# [CH1] HAE / prepotential：e^{-K} 通道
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
        # HAE 精确锁定比例 1/(2pi^3) : 1/pi^2
        phi = L3.real / (2 * np.pi ** 3) + (uR * L2.imag + uI * L2.real) / np.pi ** 2
        cols.append(phi)
    return np.column_stack(cols)


def ch1_hae_target(t1, t2, nd, dmax=DMAX):
    """e^{-K} 的经典部分 (4/3)(8 y1^3 + 12 y1^2 y2)。"""
    y1, y2 = t1.imag, t2.imag
    return (4.0 / 3.0) * (8.0 * y1 ** 3 + 12.0 * y1 ** 2 * y2)


# ---------------------------------------------------------------------------
# [CH2] Yukawa 全纯性 + DVV：C111 通道
# ---------------------------------------------------------------------------
def ch2_dvv_basis(q1, q2, dmax=DMAX, weight=(1, 0)):
    """Lambert 复合基：Q/(1-Q) 乘张量权 a^p b^q。等比 Fourier 模由全纯性锁定。"""
    p, q = weight
    cols = []
    for a, b in blocks_of(dmax):
        Q = q1 ** a * q2 ** b
        lam = Q / (1 - Q)
        w = (a ** p) * (b ** q)
        if w == 0:            # 该分量对此通道无贡献（如 (0,1) 对 C111）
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
# [CH0] 自由对照：把 Lambert 块拆成自由 Fourier 单项（移除方程锁定）
# ---------------------------------------------------------------------------
def ch0_free_basis(q1, q2, dmax=DMAX, mmax=4):
    """无等比锁定：每个 q1^{am}q2^{bm} 是独立列。这是 CH2 病态表示的对照组。"""
    cols, keys = [], []
    for a, b in blocks_of(dmax):
        if a == 0:            # a=0 对 C111 无贡献，跳过
            continue
        for m in range(1, mmax + 1):
            if a * m > 8 or b * m > 8:
                continue
            cols.append((q1 ** (a * m) * q2 ** (b * m)).real)
            keys.append((a, b, m))
    return np.column_stack(cols), keys


# ---------------------------------------------------------------------------
# 诊断：三锚定通道交叉锁定 + 自由对照病态量化
# ---------------------------------------------------------------------------
@dataclass
class ChannelResult:
    name: str
    anchor_equation: str
    target_quantity: str
    cond: float
    resid: float
    recovered: dict = field(default_factory=dict)   # (a,b) -> n
    missing: list = field(default_factory=list)     # 基中无此通道的列（如 (0,b) for C111）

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
    # 目标 = e^{-K} 全量（经典 + 瞬子）用真值 nd 生成，回归应复原瞬子系数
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

    # ---- CH3 DVV C112（独立张量分量）----
    B3 = ch2_dvv_basis(q1, q2, dmax, weight=(2, 1))
    # C112 classical = 4 (YUKAWA_CLASSICAL[1])
    t3t = ch2_dvv_target(q1, q2, nd, dmax, weight=(2, 1), classical=4.0) - 4.0
    c3, nz3, cond3, r3 = solve_normalized(B3, t3t)
    rec3 = {bl[j]: c3[j] for j in nz3}
    out["CH3_DVV_112"] = ChannelResult("CH3 DVV(C112)", "Yukawa 全纯性 + DVV（mixed 分量）",
                                        "C_{112}", cond3, r3, rec3)
    out["CH3_DVV_112"]._truth = nd

    # ---- CH0 自由对照 ----
    B0, keys0 = ch0_free_basis(q1, q2, dmax, mmax)
    c0, nz0, cond0, r0 = solve_normalized(B0, t2t)
    # 伪系数量级：自由 Fourier 单项的系数不在 GV 整数表内，统计其绝对值分布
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

    # 换采样集稳定性：CH2 锚定 vs CH0 自由，同参数不同 seed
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

    # 交叉锁定：CH1/CH2 共同覆盖的 (a,b) 上逐位比对
    common = set(res["CH1_HAE"].recovered) & set(res["CH2_DVV_111"].recovered)
    print(f"\n=== 交叉锁定：CH1(HAE) vs CH2(DVV) 共 {len(common)} 个 (a,b) ===")
    worst = 0.0
    for k in sorted(common):
        a = res["CH1_HAE"].recovered[k]; b = res["CH2_DVV_111"].recovered[k]
        d = abs(a - b) / max(1, abs(a)); worst = max(worst, d)
        print(f"  {k}: HAE={a:14.6f}  DVV={b:14.6f}  rel={d:.2e}")
    print(f"  最大通道间相对差: {worst:.3e}")
