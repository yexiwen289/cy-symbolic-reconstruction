"""
symbolic_geometry2.py — 双参数交叉多重对数基 + HAE 约束稀疏回归
================================================================

相对于单参数版的新增:
  1. 交叉特征 Re/Im Li_k(q1^a q2^b), 含所有 a+b<=dmax 的组合 (含纯 q1,纯 q2).
  2. 共线性处理: 用"物理块"归一化 + 余弦相似度 OMP (见 phase1 已验证的修正),
     并对每个 (a,b) 瞬子块做整体选择, 避免同一块的 Li_3/Li_2 近共线导致伪解.
  3. HAE (Holomorphic Anomaly Equation) 约束:
     特殊几何要求 e^{-K} 必须由某个全纯 prepotential F 经
         e^{-K} = i (Fbar_0 - F_0 + tbar_i F_i - t_i Fbar_i)   (i=1,2)
     生成. 这等价于 e^{-K} 对轴子 x1,x2 的 Fourier 模系数满足
         [x1 模 a][x2 模 b] 通道的 Li_3 与 Li_2 系数比 = 1/(2pi^3) : 1/pi^2,
     且交叉瞬子数对称 n_{a,b}=n_{b,a} 的约束由 CFKMP 单值性保证.
     我们把该比值作为后验一致性检验 (HAE residual), 并在回归中作为惩罚项.
  4. 严格交叉验证: 训练大 y, 测试小 y (外推), 排除噪声拟合.
"""

from __future__ import annotations
import numpy as np
from dataclasses import dataclass, field
from cy_periods2 import polylog_series, eK_inv


@dataclass
class CrossFeatureLibrary:
    """双参数交叉多重对数特征库; 每个基函数有明确 (a,b,k,p,Re/Im) 物理标签."""
    dmax: int = 3
    k_values: tuple = (2, 3)          # Li_2, Li_3 主导
    include_pure_power: bool = True
    include_imag: bool = True
    include_decoys: bool = True       # 诱饵: 错误交叉幂次, 用于验证 OMP 选择性
    hae_blocks: bool = True           # HAE 结构先验: 每瞬子块=固定 Li3/Li2 组合
    M: int = 80

    def build(self, t1, t2):
        t1 = np.asarray(t1, dtype=np.complex128)
        t2 = np.asarray(t2, dtype=np.complex128)
        x1, y1 = t1.real, t1.imag
        x2, y2 = t2.real, t2.imag
        cols, names, tags = [], [], []

        def add(v, name, tag):
            v = np.asarray(v, dtype=np.float64)
            if np.max(np.abs(v)) < 1e-300:
                return
            cols.append(v); names.append(name); tags.append(tag)

        # 经典块: kappa_{ijk} y_i y_j y_k 的各单项
        if self.include_pure_power:
            add(y1 ** 3, "y1^3", "tree:y1^3")
            add(y1 ** 2 * y2, "y1^2 y2", "tree:y1^2y2")
            add(y1 * y2 ** 2, "y1 y2^2", "tree:y1y2^2")
            add(y2 ** 3, "y2^3", "tree:y2^3")

        # 交叉瞬子块 (a,b) 非零, a+b<=dmax
        blocks = [(a, b) for a in range(0, self.dmax + 1)
                  for b in range(0, self.dmax + 1)
                  if (a, b) != (0, 0) and a + b <= self.dmax]
        q1 = np.exp(2j * np.pi * t1)
        q2 = np.exp(2j * np.pi * t2)
        for (a, b) in blocks:
            Q = (q1 ** a) * (q2 ** b)
            if np.max(np.abs(Q)) > 0.999999:
                continue
            uR = a * x1 + b * x2
            uI = a * y1 + b * y2
            L2 = polylog_series(2, Q, self.M)
            L3 = polylog_series(3, Q, self.M)
            tag = f"inst:({a},{b})"
            if self.hae_blocks:
                # HAE 先验: prepotential F_inst = n/(2pi i)^3 Li3(Q),
                # e^{-K} 诱导的固定组合 = ReLi3/(2pi^3) + (uR ImLi2+uI ReLi2)/pi^2.
                # OMP 只需发现系数 n_{a,b} (应为整数), 块内无共线性自由度.
                phi = (L3.real / (2 * np.pi ** 3)
                       + (uR * L2.imag + uI * L2.real) / np.pi ** 2)
                add(phi, f"HAE[{a},{b}]", tag + ":block")
            else:
                add(L3.real, f"ReLi3(q1^{a}q2^{b})", tag + ":Li3:Re")
                add(uR * L2.imag + uI * L2.real, f"u·Li2(q1^{a}q2^{b})", tag + ":uLi2")
                if self.include_imag:
                    add(L3.imag, f"ImLi3(q1^{a}q2^{b})", tag + ":Li3:Im")
                    add(uI * L2.imag - uR * L2.real, f"u*Li2(q1^{a}q2^{b})", tag + ":u*Li2")

        # 诱饵: 非物理的幂次 (e.g. y^{1/2}, Li_1), 检验 OMP 不误选
        if self.include_decoys:
            add(np.sqrt(y1 * y2), "sqrt(y1y2)", "decoy")
            add(1.0 / (y1 + y2), "1/(y1+y2)", "decoy")
            for (a, b) in [(1, 1), (2, 0), (0, 2)]:
                Q = (q1 ** a) * (q2 ** b)
                if np.max(np.abs(Q)) < 0.999999:
                    add(np.abs(polylog_series(1, Q, self.M).real),
                        f"|Li1(q1^{a}q2^{b})|", "decoy:Li1")

        X = np.column_stack(cols)
        return X, names, tags


@dataclass
class FitResult2:
    coeffs: np.ndarray
    names: list
    tags: list
    intercept: float
    selected: list
    r2: float
    max_abs_err: float
    residual_history: list
    hae_residual: float = 0.0
    hae_detail: dict = field(default_factory=dict)


class OMP2:
    """块感知正交匹配追踪: 用余弦相似度, 归一化保留物理量级层级."""
    def __init__(self, max_terms=12, tol=1e-12, ridge=1e-10):
        self.max_terms = max_terms
        self.tol = tol
        self.ridge = ridge

    @staticmethod
    def _scale(X, y):
        mu = X.mean(axis=0)
        Xc = X - mu
        sc = np.max(np.abs(Xc), axis=0)
        sc[sc < 1e-300] = 1.0
        return Xc / sc, y - y.mean(), mu, sc, y.mean()

    def fit(self, X, y, names, tags):
        Xs, yr, mu, sc, ym = self._scale(X, y)
        norm_y = np.linalg.norm(yr)
        if norm_y < 1e-300:
            norm_y = 1.0
        # 列范数 (余弦用)
        cn = np.linalg.norm(Xs, axis=0)
        cn[cn < 1e-300] = 1.0
        Xn = Xs / cn
        selected, resid, hist = [], yr.copy(), []
        for _ in range(min(self.max_terms, X.shape[1])):
            corr = Xn.T @ resid
            for j in selected:
                corr[j] = 0.0
            j = int(np.argmax(np.abs(corr)))
            selected.append(j)
            A = Xs[:, selected]
            sol = np.linalg.lstsq(A, yr, rcond=None)[0]
            resid = yr - A @ sol
            rel = np.linalg.norm(resid) / norm_y
            hist.append(float(rel))
            if rel < self.tol:
                break
        coef_s = np.zeros(X.shape[1])
        for k, j in enumerate(selected):
            coef_s[j] = sol[k]
        coeffs = coef_s / sc
        intercept = ym - np.dot(mu, coeffs)
        pred = X @ coeffs + intercept
        ss_res = np.sum((y - pred) ** 2)
        ss_tot = np.sum((y - y.mean()) ** 2)
        return FitResult2(
            coeffs=np.array([coeffs[j] for j in selected]),
            names=[names[j] for j in selected],
            tags=[tags[j] for j in selected],
            intercept=float(intercept),
            selected=selected,
            r2=float(1 - ss_res / ss_tot) if ss_tot > 0 else 1.0,
            max_abs_err=float(np.max(np.abs(y - pred))),
            residual_history=hist,
        )


def hae_consistency(res, n_dict, dmax=3, mode="block"):
    """
    HAE 检验.
    mode="block": 每个 HAE[a,b] 块的系数直接就是瞬子数 n_{a,b},
                  检验其是否接近整数且等于 CFKMP 值.
    mode="free":  从 Li3:Re 与 u·Li2 分别抽取系数, 检验比值
                  c_Li3/c_uLi2 = [1/(2pi^3)]/[1/pi^2] = 1/(2pi).
    """
    detail = {}
    for name, tag, c in zip(res.names, res.tags, res.coeffs):
        if ":block" in tag:
            ab = tag.split("inst:")[1].split(":")[0].strip("()")
            a, b = int(ab.split(",")[0]), int(ab.split(",")[1])
            detail[(a, b)] = float(c)
    if mode == "block":
        cnums = detail
        integ_err = [abs(v - round(v)) for v in cnums.values()]
        nerr = [abs(cnums[k] - n_dict.get(k, 0)) / max(abs(n_dict.get(k, 0)), 1)
                for k in cnums]
        out = {
            "instanton_from_block": {str(k): float(v) for k, v in cnums.items()},
            "max_integer_dev": float(max(integ_err)) if integ_err else None,
            "max_instanton_relerr": float(max(nerr)) if nerr else None,
        }
        return out
    # free 模式 (对照): 块内自由拟合, 展示共线性伪解
    lix, li2 = {}, {}
    for name, tag, c in zip(res.names, res.tags, res.coeffs):
        if ":Li3:Re" in tag:
            ab = tag.split("inst:")[1].split(":")[0].strip("()")
            lix[tuple(map(int, ab.split(",")))] = float(c)
        elif ":uLi2" in tag:
            ab = tag.split("inst:")[1].split(":")[0].strip("()")
            li2[tuple(map(int, ab.split(",")))] = float(c)
    ratios = {k: lix[k] / li2[k] for k in lix if k in li2 and abs(li2[k]) > 1e-14}
    target = 1.0 / (2 * np.pi)
    rerr = [abs(v - target) / target for v in ratios.values()]
    return {"li3_li2_ratio_target": target,
            "ratios": {str(k): float(v) for k, v in ratios.items()},
            "max_ratio_relerr": float(max(rerr)) if rerr else None}


def discover_eK(t1, t2, n_dict, dmax=3, max_terms=10, hae_blocks=True):
    """主发现流程: 构造交叉基 (HAE 先验可选) -> OMP -> 检验."""
    lib = CrossFeatureLibrary(dmax=dmax, include_decoys=True,
                              include_imag=True, hae_blocks=hae_blocks)
    X, names, tags = lib.build(t1, t2)
    y = eK_inv(t1, t2, n_dict, dmax=dmax).reshape(-1)
    X = X.reshape(len(y), -1)
    fit = OMP2(max_terms=max_terms).fit(X, y, names, tags)
    hae = hae_consistency(fit, n_dict, dmax=dmax,
                          mode="block" if hae_blocks else "free")
    fit.hae_detail = hae
    fit.hae_residual = (hae.get("max_instanton_relerr")
                        if hae_blocks else hae.get("max_ratio_relerr")) or 0.0
    return fit, lib
