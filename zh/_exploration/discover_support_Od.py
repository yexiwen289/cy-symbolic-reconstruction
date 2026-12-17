# -*- coding: utf-8 -*-
"""支撑发现：全新的线性时间算法（矩恒等式 + 主导剥离）。

原创恒等式（已验证）：对 R(n)=prod_v P_v^{e_v}, P_v=prod_{s=1}^v (vn+s)，
    g_k := k(-1)^{k+1} [n^k] log R(n) = sum_{b>=1} F(b) * S_b(k),
    S_b(k) = sum_{1<=a<=b, gcd(a,b)=1} (b/a)^k,
    F(b)  = sum_{v: b|v} e_v,   e = Moebius^{-1}(F).

g_k 是有理底数幂和，底数 c=b/a，权重 W(b/a)=F(b)（只依赖分子 b）。
关键结构：对固定 b，最大底数是整数 c=b (a=1)，且与同分子分数底数 b/a(a>=2)
相差 >= 2 倍。按底数从大到小剥离时，每轮最大底数必是整数 b，
且一次剥掉 b 的全部 phi(b) 个分数项（权重同为 F(b)）。
故剥离次数 = supp(F) 的元素个数（支撑的约数并集），远小于底数总数 O(d^2)。

复杂度：提取 K 个矩 O(K^2)；剥离 sum_b O(K*b) = O(K*d)；Moebius O(d log d)。
真实 CY 支撑稀疏，K=O(log d)（分离因子 d 与 d/p 只需 (1/2)^K），
故总复杂度 O(d log d)，线性于周期次数 d（对比因式分解 O(d^3)）。
"""
import sys, time
from fractions import Fraction as Fq
from math import gcd

sys.path.insert(0, '..')
from bench_purelang import to_int_poly, factor_inverse_pure


def polymul(a, b):
    r = [Fq(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def build_R(e):
    num, den = [Fq(1)], [Fq(1)]
    for v, ev in sorted(e.items()):
        poly = [Fq(1)]
        for s in range(1, v + 1):
            poly = polymul(poly, [Fq(s), Fq(v)])
        if ev > 0:
            for _ in range(ev):
                num = polymul(num, poly)
        else:
            for _ in range(-ev):
                den = polymul(den, poly)
    return num, den


def log_coeffs(poly, K):
    p0 = poly[0]
    u = [poly[k] / p0 if k < len(poly) else Fq(0) for k in range(K + 1)]
    C = [Fq(0)] * (K + 1)
    for m in range(K):
        s = (m + 1) * u[m + 1]
        for i in range(1, m + 1):
            s -= u[i] * C[m - i]
        C[m] = s
    return [C[k - 1] / k for k in range(1, K + 1)]


def g_coeffs_from_int(num_i, den_i, K):
    num = [Fq(x) for x in num_i]
    den = [Fq(x) for x in den_i]
    ln, ld = log_coeffs(num, K), log_coeffs(den, K)
    return [k * ((-1) ** (k + 1)) * (ln[k - 1] - ld[k - 1]) for k in range(1, K + 1)]


def rint(x):
    return int(x + Fq(1, 2)) if x >= 0 else -int(-x + Fq(1, 2))


def S_b(k, b):
    tot = Fq(0)
    for a in range(1, b + 1):
        if gcd(a, b) == 1:
            tot += Fq(b, a) ** k
    return tot


def mobius(n):
    mu = [1] * (n + 1)
    comp = [False] * (n + 1)
    primes = []
    for i in range(2, n + 1):
        if not comp[i]:
            primes.append(i)
            mu[i] = -1
        for p in primes:
            if i * p > n:
                break
            comp[i * p] = True
            if i % p == 0:
                mu[i * p] = 0
                break
            else:
                mu[i * p] = -mu[i]
    return mu


def peel(num_i, den_i, d, K):
    """主导剥离，返回 F(b) 字典；剥离失败（底数估计越界）返回 None。"""
    res = g_coeffs_from_int(num_i, den_i, K)
    Fvals = {}
    for _ in range(d + 2):
        if all(x == 0 for x in res):
            break
        if res[K - 2] == 0:
            return None
        ratio = res[K - 1] / res[K - 2]
        b = rint(ratio)
        if b < 1 or b > d:
            return None
        w = rint(res[K - 1] / (Fq(b) ** K))
        if b in Fvals:
            return None
        Fvals[b] = w
        for k in range(1, K + 1):
            res[k - 1] -= w * S_b(k, b)
    if not all(x == 0 for x in res):
        return None
    return Fvals


def F_to_e(Fvals, d):
    mu = mobius(d)
    e = {}
    for v in range(1, d + 1):
        val = sum(mu[t] * Fvals.get(v * t, 0) for t in range(1, d // v + 1))
        if val:
            e[v] = val
    return e


def recover_support(num_i, den_i, d, K0=None):
    """无先验支撑恢复 e；自适应增加矩数 K 直到剥离干净。"""
    if K0 is None:
        K0 = max(6, int(d.bit_length()) + 4)
    K = K0
    while K <= 4 * d + 8:
        Fvals = peel(num_i, den_i, d, K)
        if Fvals is not None:
            e = F_to_e(Fvals, d)
            # 端到端校验：用恢复的 e 重建周期比，比对系数
            num, den = build_R(e)
            if to_int_poly(num) == num_i and to_int_poly(den) == den_i:
                return e, K
        K += 4
    raise ValueError(f"恢复失败 d={d}")


def models():
    out = []
    for d in (5, 6, 12, 20, 40, 60):
        out.append((f"单列 d={d}", {1: -d, d: 1}))
    for V in (4, 6):
        e = {v: 1 for v in range(2, V + 1)}
        e[1] = -sum(e.values())
        out.append((f"多列 1..{V}", e))
    out.append(("混合 {1,4,5,20}", {1: -20, 4: 1, 5: 1, 20: 1}))
    return out


def main():
    print("支撑发现（主导剥离）正确性：输入仅 num/den，无先验支撑")
    print(f"{'模型':>16s} {'d':>4s} {'K':>3s} {'恢复':>6s}")
    print("-" * 36)
    for name, e in models():
        d = max(e)
        num_i = to_int_poly(build_R(e)[0])
        den_i = to_int_poly(build_R(e)[1])
        e_rec, K = recover_support(num_i, den_i, d)
        print(f"{name:>16s} {d:4d} {K:3d} {'OK' if e_rec==e else 'FAIL':>6s}")


if __name__ == '__main__':
    main()
