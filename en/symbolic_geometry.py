#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
symbolic_geometry.py
====================

Custom transcendental-basis symbolic regression engine (no black-box neural networks).

Design principles
--------
1. **Every basis function** of the feature library corresponds to a definite physical/geometric order:
      y^{-3} Re Li_3(q^d)   <->  triple-logarithm term of the d-instanton prepotential
      y^{-2} Re Li_2(q^d)   <->  first derivative of the d-instanton (Kähler connection)
      y^{-1} Re Li_1(q^d)   <->  second derivative / curvature term of the d-instanton
      Im Li_k              <->  odd-parity channel of the axion
      y^{-n} pure powers    <->  perturbative (alpha') corrections / tree level
   The regression result is therefore not a "hodgepodge"; every term can be attributed item by item.

2. Use sparse orthogonal matching pursuit (OMP) + least-squares refitting instead of a deep network:
   The model can be written out completely analytically, and the coefficients can be cross-checked against independent PF instanton numbers.

3. Provide rigorous k-fold cross-validation and **extrapolation-region** tests (train in the region of large y,
   test in the region of small y), to rule out overfitting/noise fitting.

4. Provide an "algebraic recursion relation" fallback: when the full closed form is hard to read off directly,
   fit a linear differential relation between g and its derivatives as a verifiable structural substitute.
"""

from __future__ import annotations

import numpy as np
from dataclasses import dataclass, field

from cy_periods import polylog_series


# ---------------------------------------------------------------------------
# 1. Transcendental-basis feature library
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
        Return (X, names, meta).
        X: (N, F) feature matrix; names: human-readable LaTeX names; meta: structural tag of each column.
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

        # --- Tree-level / perturbative powers ---
        if self.include_pure_powers:
            for p in range(1, 5):
                add(y ** p, f"y^{p}", f"perturb:y^{p}")
            for p in range(1, 7):
                add(y ** (-p), f"1/y^{p}", f"perturb:y^-{p}")
            add(np.ones_like(y), "1", "const")

        # --- d-instanton × polylog × y powers ---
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

        # --- Second-order (double-instanton mixing) features: keep only the most relevant few at the same order ---
        if self.include_products:
            base_idx = [i for i, m in enumerate(meta) if m.startswith("inst:")]
            extra, extra_names, extra_meta = [], [], []
            for i in base_idx:
                for j in base_idx:
                    if j < i:
                        continue
                    # Only allow cross terms with different d or different k, and with a not-too-high total y power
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
# 2. Sparse symbolic regression (OMP + exact least squares)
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
    Orthogonal matching pursuit (OMP) + sparse least squares.

    Standardize the feature columns to stabilize the Gram matrix, then transform the final coefficients back to the original basis.
    """

    def __init__(self, max_terms=10, tol=1e-13, ridge=0.0):
        self.max_terms = max_terms
        self.tol = tol
        self.ridge = ridge

    @staticmethod
    def _standardize(X, y):
        """Demean; return (Xc, yr, mu, norm, ymean). norm is the column norm, used only for correlation normalization."""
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
            # Select features using cosine similarity (scale-invariant), avoiding spurious amplification of small-magnitude columns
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
# 3. Cross-validation and extrapolation test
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
    Train: y >= boundary (large volume); test: y < boundary (stronger instanton region).
    This is a much stricter test than random k-fold.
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
# 4. Fallback: algebraic/differential recursion relation discovery
# ---------------------------------------------------------------------------
def discover_ode(X_deriv, h, names):
    """
    Find a sparse linear recursion among {h, y h', y^2 h'', h_xx, ...}:
        sum_i c_i f_i = 0
    Take the smallest singular vector via SVD (equivalent to total least squares), then sparsify.
    Return (coefficients, truncated expression).
    """
    A = np.column_stack(X_deriv)
    A = A / np.linalg.norm(A, axis=0, keepdims=True)
    _U, s, Vt = np.linalg.svd(A, full_matrices=False)
    c = Vt[-1]
    c = c / np.linalg.norm(c)
    keep = np.argsort(np.abs(c))[::-1][:5]
    expr = " + ".join(f"({c[i]:+.6g})*{names[i]}" for i in keep if abs(c[i]) > 1e-5)
    return c, expr, s
