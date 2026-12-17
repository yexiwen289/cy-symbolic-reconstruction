# -*- coding: utf-8 -*-
"""批量扫描：CY 电荷空间的 MZV 权重塌缩。

用快速反解算法端到端验证：构造周期比 -> 反解电荷 -> 算幂矩 p_k。
p_k = Σ e_v v^k 决定 Frobenius 解中 ζ(k) 的系数 = (-1)^k(k-1)! p_k。
扫描满足 CY 一阶条件 p1=0 的电荷，找 p2=0 (无 ζ2)、p2=p3=0 (无 ζ2,ζ3) 的塌缩模型。
"""
import sys, itertools
from math import comb
sys.path.insert(0, '.')
from discover_support_Od import build_R
from bench_purelang import to_int_poly
from peel_v4 import recover_v4


def pmom(e, k):
    return sum(ev * v ** k for v, ev in e.items())


def inverse_ok(e):
    num, den = build_R(e)
    ni, di = to_int_poly(num), to_int_poly(den)
    try:
        e2, K = recover_v4(ni, di, max(e))
        return (e2 == e), K
    except Exception as ex:
        return False, str(ex)


def binom_charge(n):
    """n 阶有限差分电荷 e_v = (-1)^v C(n,v), v=1..n。"""
    return {v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)}


def main():
    V, E = 6, 2
    configs = []
    for size in (2, 3, 4):
        for supp in itertools.combinations(range(1, V + 1), size):
            for vals in itertools.product(range(-E, E + 1), repeat=size):
                e = {v: c for v, c in zip(supp, vals) if c}
                if not e or pmom(e, 1) != 0:
                    continue
                if not (any(c > 0 for c in e.values()) and any(c < 0 for c in e.values())):
                    continue
                configs.append(e)

    print(f"[A] 满足 p1=0 的非平凡电荷配置: {len(configs)}")
    col2 = [e for e in configs if pmom(e, 2) == 0]
    col3 = [e for e in configs if pmom(e, 2) == 0 and pmom(e, 3) == 0]
    print(f"    ζ2 塌缩 (p2=0):        {len(col2)}")
    print(f"    ζ2+ζ3 塌缩 (p2=p3=0):  {len(col3)}")
    print("    ζ2+ζ3 塌缩样例（反解验证）:")
    for e in col3[:8]:
        ok, K = inverse_ok(e)
        s = dict(sorted(e.items()))
        print(f"      {s}  反解={'OK' if ok else 'FAIL'} K={K}")

    print("\n[B] 二项式差分电荷 e_v=(-1)^v C(n,v) 的幂矩:")
    for n in range(2, 8):
        e = binom_charge(n)
        ps = [pmom(e, k) for k in range(1, n + 1)]
        zeros = all(x == 0 for x in ps[:-1])
        print(f"    n={n}: p_1..p_{n}={ps}  前 n-1 阶全零={zeros}")

    print("\n[C] 端到端反解验证（构造周期比 -> 反解电荷）:")
    for n in range(3, 8):
        e = binom_charge(n)
        ok, K = inverse_ok(e)
        low = [pmom(e, k) for k in range(1, n)]
        print(f"    n={n} d={n}: 反解={'OK' if ok else 'FAIL'} K={K} "
              f"p_1..p_{n-1}={low} (全零={all(x==0 for x in low)})")

    print("\n[D] 有限差分定理: Σ_{v=0}^n (-1)^v C(n,v) v^k = 0 对 k<n")
    print("    => 二项式差分电荷 p_1..p_{n-1}=0")
    print("    => Frobenius 解不含 ζ(2)..ζ(n-1)，MZV 权重 ≥ n")


if __name__ == '__main__':
    main()
