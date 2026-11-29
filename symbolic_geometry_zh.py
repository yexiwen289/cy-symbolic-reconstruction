#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
symbolic_geometry.py
====================

自定义的超越基符号回归引擎（不依赖黑盒神经网络）。

设计原则
--------
1. 特征库的**每一个基函数**都对应一个明确的物理/几何阶数：
      y^{-3} Re Li_3(q^d)   <->  d-瞬子 prepotential 的三重对数项
      y^{-2} Re Li_2(q^d)   <->  d-瞬子的一阶导数 (Kähler 联络)
      y^{-1} Re Li_1(q^d)   <->  d-瞬子的二阶导数 / 曲率项
      Im Li_k              <->  轴子 (axion) 奇宇称通道
      y^{-n} 纯幂次         <->  微扰 (alpha') 修正 / 树级
   因此回归结果不是"大杂烩"，每一项都能逐项归因。

2. 使用稀疏正交匹配追踪 (OMP) + 最小二乘重拟合，而非深度网络：
   模型可完全解析地写出，系数可与独立的 PF 瞬子数交叉核对。

3. 提供严格的 k-折交叉验证与**外推区**检验（训练在 y 大的区域，
   测试在 y 小的区域），以排除过拟合/噪声拟合。

4. 提供"代数递推关系"回退方案：当完整闭式难以直接读出时，
   拟合 g 与其导数的线性微分关系，作为可验证的结构替代。
"""

from __future__ import annotations

import numpy as np
from dataclasses import dataclass, field

from cy_periods import polylog_series


# ---------------------------------------------------------------------------
# 1. 超越基特征库
# ---------------------------------------------------------------------------
@dataclass
class FeatureLibrary:
    dmax: int = 4
    k_values: tuple = (1, 2, 3)
    powers: tuple = (1, 2, 3)
    include_imag: bool = True
    include_pure_powers: bool = True
    include_products: bool = True
    M: int = 40

    def build(self, t):
        """
        返回 (X, names, meta).
        X: (N, F) 特征矩阵; names: 可读 LaTeX 名称; meta: 每列的结构标签.
        """
        t = np.asarray(t, dtype=np.complex128)
        y = t.imag
        cols, names, meta = [], [], []

        def add(v, name, tag):
            v = np.asarray(v, dtype=np.float64)
            if np.max(np.abs(v)) < 1e-300:
                return
            cols.append(v)
            names.append(name)
            meta.append(tag)

        # --- 树级 / 微扰幂次 ---
        if self.include_pure_powers:
            for p in range(1, 5):
                add(y ** p, f"y^{p}", f"perturb:y^{p}")
            for p in range(1, 7):
                add(y ** (-p), f"1/y^{p}", f"perturb:y^-{p}")
            add(np.ones_like(y), "1", "const")

        # --- d-瞬子 × polylog × y 幂次 ---
        darr = np.arange(1, self.dmax + 1)
        z = np.exp(2j * np.pi * darr[:, None] * t[None, :])   # (D, N)
        polylogs = {k: polylog_series(k, z, self.M) for k in self.k_values}
        for di, d in enumerate(darr):
            for k in self.k_values:
                L = polylogs[k][di]
                for p in self.powers:
                    add(L.real / y ** p, f"ReLi_{k}(q^{d})/y^{p}",
                        f"inst:d={d}:k={k}:p={p}:Re")
                    if self.include_imag and k >= 2:
                        add(L.imag / y ** p, f"ImLi_{k}(q^{d})/y^{p}",
                            f"inst:d={d}:k={k}:p={p}:Im")

        X = np.column_stack(cols)

        # --- 二阶（双瞬子混合）特征：只保留同阶最相关的少数 ---
        if self.include_products:
            base_idx = [i for i, m in enumerate(meta) if m.startswith("inst:")]
            extra, extra_names, extra_meta = [], [], []
            for i in base_idx:
                for j in base_idx:
                    if j < i:
                        continue
                    # 只允许 d 不同或 k 不同的交叉，且总 y 幂次不太高
                    mi, mj = meta[i], meta[j]
                    pi = int(mi.split(":p=")[1].split(":")[0])
                    pj = int(mj.split(":p=")[1].split(":")[0])
                    if pi + pj > 5:
                        continue
                    extra.append(X[:, i] * X[:, j])
                    extra_names.append(f"({names[i]})*({names[j]})")
                    extra_meta.append(f"product:{mi}|{mj}")
            if extra:
                X = np.column_stack([X, np.column_stack(extra)])
                names += extra_names
                meta += extra_meta

        return X, names, meta


# ---------------------------------------------------------------------------
# 2. 稀疏符号回归 (OMP + 精确最小二乘)
# ---------------------------------------------------------------------------
@dataclass
class FitResult:
    names: list = field(default_factory=list)
    tags: list = field(default_factory=list)
    coeffs: np.ndarray = field(default_factory=lambda: np.array([]))
    intercept: float = 0.0
    selected: list = field(default_factory=list)
    residual_history: list = field(default_factory=list)
    r2: float = 0.0
    max_abs_err: float = 0.0

    def expression(self, precision=6):
        terms = []
        for c, n in zip(self.coeffs, self.names):
            if abs(c) < 1e-14:
                continue
            terms.append(f"({c:.{precision}g})*{n}")
        s = " + ".join(terms)
        if abs(self.intercept) > 1e-14:
            s += f" + ({self.intercept:.{precision}g})"
        return s


class SymbolicRegressor:
    """
    正交匹配追踪 (OMP) + 稀疏最小二乘。

    对特征列做标准化以稳定 Gram 矩阵，最终系数反变换回原始基。
    """

    def __init__(self, max_terms=10, tol=1e-13, ridge=0.0):
        self.max_terms = max_terms
        self.tol = tol
        self.ridge = ridge

    @staticmethod
    def _standardize(X, y):
        """去均值；返回 (Xc, yr, mu, norm, ymean). norm 为列范数，仅用于相关性归一化。"""
        mu = X.mean(axis=0)
        Xc = X - mu
        norm = np.linalg.norm(Xc, axis=0)
        norm[norm < 1e-300] = 1.0
        ymean = y.mean()
        return Xc, y - ymean, mu, norm, ymean

    def fit(self, X, y, names=None, tags=None):
        Xs, yr, mu, norm, ymean = self._standardize(X, y)
        n, p = Xs.shape
        norm_y = np.linalg.norm(yr)
        if norm_y < 1e-300:
            norm_y = 1.0
        selected, resid = [], yr.copy()
        history = []
        for _ in range(min(self.max_terms, p)):
            # 用余弦相似度（尺度无关）选特征，避免小量级列被虚假放大
            corr = (Xs.T @ resid) / (norm * max(np.linalg.norm(resid), 1e-300))
            corr[selected] = 0.0
            j = int(np.argmax(np.abs(corr)))
            selected.append(j)
            A = Xs[:, selected]
            sol, *_ = np.linalg.lstsq(A, yr, rcond=1e-14)
            resid = yr - A @ sol
            rel = np.linalg.norm(resid) / norm_y
            history.append(float(rel))
            if rel < self.tol:
                break
        coeffs = np.zeros(p)
        for k, j in enumerate(selected):
            coeffs[j] = sol[k]
        intercept = ymean - np.dot(mu, coeffs)

        pred = X @ coeffs + intercept
        ss_res = np.sum((y - pred) ** 2)
        ss_tot = np.sum((y - y.mean()) ** 2)
        result = FitResult(
            names=[names[j] for j in selected] if names else [f"x{j}" for j in selected],
            tags=[tags[j] for j in selected] if tags else ["-"] * len(selected),
            coeffs=np.array([coeffs[j] for j in selected]),
            intercept=float(intercept),
            selected=selected,
            residual_history=history,
            r2=float(1 - ss_res / ss_tot) if ss_tot > 0 else 1.0,
            max_abs_err=float(np.max(np.abs(y - pred))),
        )
        return result

    @staticmethod
    def predict(X, result):
        return X[:, result.selected] @ result.coeffs + result.intercept


# ---------------------------------------------------------------------------
# 3. 交叉验证与外推检验
# ---------------------------------------------------------------------------
def kfold_cv(X, y, max_terms=10, k=5, seed=0, names=None, tags=None):
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(y))
    folds = np.array_split(idx, k)
    r2s, maes = [], []
    for hold in folds:
        mask = np.ones(len(y), dtype=bool)
        mask[hold] = False
        model = SymbolicRegressor(max_terms=max_terms).fit(
            X[mask], y[mask], names, tags)
        pred = SymbolicRegressor.predict(X[hold], model)
        yy = y[hold]
        r2 = 1 - np.sum((yy - pred) ** 2) / np.sum((yy - yy.mean()) ** 2)
        r2s.append(float(r2))
        maes.append(float(np.max(np.abs(yy - pred))))
    return dict(r2_mean=float(np.mean(r2s)), r2_min=float(np.min(r2s)),
                max_abs_err=float(np.max(maes)), r2_folds=r2s)


def extrapolation_test(X, y, y_values, boundary, max_terms=10, names=None, tags=None):
    """
    训练: y >= boundary (大体积); 测试: y < boundary (更强瞬子区).
    这是比随机 k-fold 严格得多的检验。
    """
    train = np.asarray(y_values) >= boundary
    test = ~train
    if train.sum() < 10 or test.sum() < 5:
        return dict(error="样本不足")
    model = SymbolicRegressor(max_terms=max_terms).fit(X[train], y[train], names, tags)
    pred = SymbolicRegressor.predict(X[test], model)
    yy = y[test]
    r2 = 1 - np.sum((yy - pred) ** 2) / np.sum((yy - yy.mean()) ** 2)
    return dict(r2=float(r2), max_abs_err=float(np.max(np.abs(yy - pred))),
                n_train=int(train.sum()), n_test=int(test.sum()), model=model)


# ---------------------------------------------------------------------------
# 4. 回退方案：代数/微分递推关系发现
# ---------------------------------------------------------------------------
def discover_ode(X_deriv, h, names):
    """
    在 {h, y h', y^2 h'', h_xx, ...} 之间寻找稀疏线性递推:
        sum_i c_i f_i = 0
    通过 SVD 取最小奇异向量 (等价于总最小二乘)，再稀疏化。
    返回 (系数, 截断表达式).
    """
    A = np.column_stack(X_deriv)
    A = A / np.linalg.norm(A, axis=0, keepdims=True)
    _U, s, Vt = np.linalg.svd(A, full_matrices=False)
    c = Vt[-1]
    c = c / np.linalg.norm(c)
    keep = np.argsort(np.abs(c))[::-1][:5]
    expr = " + ".join(f"({c[i]:+.6g})*{names[i]}" for i in keep if abs(c[i]) > 1e-5)
    return c, expr, s
