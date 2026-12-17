# -*- coding: utf-8 -*-
"""
深度定理（周期群各层 = MZV 权重分次）：

设 p_k = Σ_i a_i^k - Σ_j b_j^k 为规范电荷的 k 次幂矩。对 Frobenius 参数 rho，
令 L(rho) = log c_{n+rho}。则对 k >= 2：

    (k 阶对数导数中 ζ(k) 的系数) = (-1)^k (k-1)! · p_k

且该系数只依赖规范电荷，与展开点 n 无关。

又因 Frobenius 解 c_{n+rho} = exp(L(rho))，其 k 阶导数由完全 Bell 多项式给出，
每一项的 MZV 权重不超过 k。故定义分次代数

    P = ⊕_{k>=0} P_k,   P_k ⊆ 权重 <= k 的 MZV 空间，

其中 P_0 = 周期群（权重 0 = ℚ 的部分），P_1 落 ℚ（调和和），
P_2 落 ℚ + ℚζ(2)，…… 每一层的 ζ(k) 顶层系数由电荷幂矩 p_k 精确给出。

验证：
 T1  sympy 独立确认 polygamma 恒等式 ψ^{(k-1)}(m+1) = (-1)^k (k-1)![ζ(k)-H^{(k)}_m]。
 T2  对 4 个模型、k=2..6、n=1,2,3，验证 ζ(k) 系数 = (-1)^k(k-1)! p_k。
 T3  完全 Bell 多项式展开的每一项 MZV 权重 <= k（把 ζ(s) 记权 s，形式验证）。
"""
import sympy as sp
from fractions import Fraction
from functools import lru_cache

MODELS = {
    "quintic": ((5,), (1, 1, 1, 1, 1)),
    "sextic": ((6,), (1, 1, 1, 1, 1, 1)),
    "bicubic": ((3, 3), (1, 1, 1, 1, 1, 1)),
    "X18": ((6, 3, 2, 1), (1,) * 12),
}


def Hk(m, k):
    """广义调和和 H^{(k)}_m = Σ_{j=1}^m 1/j^k，精确。"""
    return sum((Fraction(1, j ** k) for j in range(1, m + 1)), Fraction(0))


def moment(pos, neg, k):
    return sum(a ** k for a in pos) - sum(b ** k for b in neg)


def check_t1():
    """sympy 独立确认一般 polygamma 恒等式。"""
    print("[T1] ψ^{(k-1)}(m+1) = (-1)^k (k-1)! [ζ(k) - H^{(k)}_m]")
    all_ok = True
    for k in range(2, 7):
        for m in (1, 2, 4):
            lhs = sp.polygamma(k - 1, m + 1)
            h = Hk(m, k)
            rhs = (-1) ** k * sp.factorial(k - 1) * (
                sp.zeta(k) - sp.Rational(h.numerator, h.denominator)
            )
            ok = sp.simplify(sp.expand(lhs - rhs)) == 0
            all_ok &= ok
            if m == 1:
                print(f"  k={k},m=1: 恒等={ok}")
    print(f"  => T1 {'PASS' if all_ok else 'FAIL'}\n")
    return all_ok


def zeta_coeff_from_polygamma(pos, neg, n, k):
    """直接从 polygamma 展开提取 L^{(k)}(0) 中 ζ(k) 的系数（不预设公式）。
    sympy 对偶 k 把 ζ(2m) 写成 π^{2m}，对奇 k 保留 ζ(k)。分别提取：
      奇 k: 直接 coeff(ζ(k))；
      偶 k: coeff(π^k) 再乘 π^k→ζ(k) 的换算因子 2·k!/(|B_k|·2^k)。"""
    c = sp.Integer(0)
    for a in pos:
        c += a ** k * sp.polygamma(k - 1, a * n + 1)
    for b in neg:
        c -= b ** k * sp.polygamma(k - 1, b * n + 1)
    c = sp.expand(c)
    if k % 2 == 1:
        return sp.simplify(c.coeff(sp.zeta(k)))
    else:
        b = abs(sp.bernoulli(k))
        factor = sp.Rational(2 * sp.factorial(k), 1) / (b * 2 ** k)
        return sp.simplify(c.coeff(sp.pi ** k) * factor)


def check_t2():
    """ζ(k) 系数 = (-1)^k(k-1)! p_k，与 n 无关。"""
    print("[T2] ζ(k)系数 = (-1)^k (k-1)! · p_k，与 n 无关")
    all_ok = True
    for name, (pos, neg) in MODELS.items():
        for k in range(2, 7):
            expect = (-1) ** k * sp.factorial(k - 1) * moment(pos, neg, k)
            for n in (1, 2, 3):
                got = zeta_coeff_from_polygamma(pos, neg, n, k)
                ok = sp.simplify(got - expect) == 0
                all_ok &= ok
                if n == 1 and k in (2, 3, 4):
                    print(f"  {name:8s} k={k}: ζ({k})系数={got}, (-1)^k(k-1)!p_k={expect}, 相等={ok}")
    print(f"  => T2 {'PASS' if all_ok else 'FAIL'}\n")
    return all_ok


def bell_polynomials(K):
    """完全 Bell 多项式 B_k(x1..xk)，用 sympy 符号。"""
    xs = sp.symbols(f"x1:{K+1}")
    B = [sp.Integer(1)]
    for k in range(1, K + 1):
        # B_k = Σ_{j=1}^k C(k-1,j-1) x_j B_{k-j}
        b = 0
        for j in range(1, k + 1):
            b += sp.binomial(k - 1, j - 1) * xs[j - 1] * B[k - j]
        B.append(sp.expand(b))
    return B


def check_t3():
    """Bell 展开每项 MZV 权重 <= k（把 x_j 记为权重 j 的占位）。"""
    print("[T3] Frobenius 解 k 阶导 = Bell 多项式，每项权重 <= k")
    all_ok = True
    K = 6
    B = bell_polynomials(K)
    for k in range(1, K + 1):
        poly = sp.Poly(B[k], *sp.symbols(f"x1:{K+1}"))
        # x_j 的权重为 j；检查每个单项 Σ j·deg_{x_j} <= k
        maxw = 0
        for monom, _coeff in poly.terms():
            w = sum((j + 1) * monom[j] for j in range(K))
            maxw = max(maxw, w)
        ok = maxw <= k
        all_ok &= ok
        print(f"  B_{k}: 最大MZV权重={maxw} <= {k} -> {ok}")
    print(f"  => T3 {'PASS' if all_ok else 'FAIL'}\n")
    return all_ok


if __name__ == "__main__":
    r1 = check_t1()
    r2 = check_t2()
    r3 = check_t3()
    overall = r1 and r2 and r3
    print("=" * 55)
    print("深度定理 T 总体:", "ALL PASS" if overall else "CHECK FAILED")
    print("=" * 55)
