# -*- coding: utf-8 -*-
"""公平端到端基准：两条路线都从同一个电荷 l 出发，各自恢复规范电荷。

路线 B（前人最强，真实模块）：pole_zero_mobius = sympy 约分因式分解 + Möbius 反演。
路线 C（矩反演，本工作）：build_R 构造周期比系数 + log 泰勒提矩 + 有理线性解。
两者都处理约分陷阱，都从电荷/周期数据完整走一遍，计时含各自全部步骤。
"""
import sys, time
sys.path.insert(0, '..')
import period_group as pg
import bench_fair as bf


def route_B(l, V):
    e, consistent, M = pg.pole_zero_mobius(l, V)
    return e


def route_C(l, V):
    e_canon = dict(pg.canonical_charge(l))
    num, den = bf.build_R(e_canon)
    support = list(range(1, V + 1))
    return bf.moment_inverse(num, den, support)


def models():
    out = []
    for d in (5, 6, 12, 20, 40):
        out.append((f"d={d}", tuple([d] + [-1] * d)))
    X18 = (6, -1, -2, -3, 3, -1, -1, -1)
    out.append(("X18(2参数切片)", X18))
    return out


def main():
    print("公平端到端：输入=电荷 l，输出=规范电荷；两路线都完整走提取+反演")
    print(f"{'模型':>16s} {'V':>3s} {'规范电荷':<28s} {'B因式s':>9s} {'C矩反s':>9s} {'C/B':>8s}  B校验 C校验")
    print("-" * 92)
    for name, l in models():
        V = max(x for x in l if x > 0)
        truth = pg.canonical_charge(l)
        t0 = time.perf_counter()
        eB = route_B(l, V)
        tB = time.perf_counter() - t0
        t0 = time.perf_counter()
        eC = route_C(l, V)
        tC = time.perf_counter() - t0
        okB = (eB == truth)
        eCn = tuple(sorted((int(v), int(e)) for v, e in (eC or {}).items() if e))
        okC = (eCn == truth)
        ratio = tB / tC if tC > 0 else float('inf')
        ts = str(truth)
        print(f"{name:>16s} {V:3d} {ts:<28.28s} {tB:9.4f} {tC:9.4f} {ratio:7.1f}x  "
              f"{'OK' if okB else 'FAIL':<6s} {'OK' if okC else 'FAIL':<6s}")
        if not okC:
            print(f"      C恢复={eCn}")


if __name__ == '__main__':
    main()
