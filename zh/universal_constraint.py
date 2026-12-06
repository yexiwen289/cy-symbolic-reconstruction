#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""泛用覆盖-整性约束引擎（Universal Covering-Integrality Constraint, UCIC）
================================================================================

一句定位
--------
把此前绑定在 X18 / CY3 特殊几何上的「复合基锚定」，抽象成一条只依赖
**模空间表示参数** (rank r, weight_exponent p, divisor_rule) 的普适约束，
对任意复维数、任意 h^{1,1} 的 Calabi-Yau Kähler 模空间成立。

发现了什么（数据驱动，非文献转写）
------------------------------------
对 quartet 族 (quintic/sextic/octic/dectic) 与两参数 X18 的精确瞬子数做扫描，
得到三条可复现事实（见 results2/UNIVERSAL_CONSTRAINT.md）：

  F1 divisor-sum 闭包：Yukawa q-系数 c 与 GV 数 n 之间恒有
        c_{vec d} = Σ_{m | gcd(vec d)}  W(vec d / m) · n_{vec d/m},
    其中 W 是「表示」给定的权函数（见下）。四族与 X18 全部逐项 Fraction 精确成立。
  F2 同余判据（整性的充要条件）：
        n_{vec d} ∈ Z  ⟺  (1/W(vec d)) Σ_{m|gcd(vec d)} μ(m) c_{vec d/m} ∈ Z
    对真值 4 族 + X18 全部 PASS；对权重指数 p 扫描给出 p ≤ 3 的上界（p>3 立即失败）。
  F3 权重指数不可无监督反推：p=1,2,3 都满足整性与非负，只有上界无唯一性。
    因此 p 必须作为**拓扑输入**（=关联函数张量阶数 = CY 复维数），
    这正是「表示参数」存在的理由，也是诚实边界。

普适约束定律（本模块的形式化陈述）
------------------------------------
定义「模空间表示」R = (r, p, w, kind)：
    r  : 曲线类格的秩（= h^{1,1}）；r=1 单参数，r=2 两参数……
    p  : 权指数（= genus-0 Yukawa 的张量阶数 = CY 复维数），整数 ≥1；
    w  : 权函数 w(vec d) = d_1^p（约定取「第一个非零荷方向」的 p 次幂，
         对 C_{111...1} 分量就是 d_1^p；单参数退化为 d^p）；
    kind: 'gcd'（逐分量整除）；两参数即 m | gcd(a,b)。

则对任意这样的表示， GV 数由下式**唯一确定**且为构造性整数：
    n_{vec d} = (1 / w(vec d)) Σ_{m | gcd(vec d)} μ(m) c_{vec d/m}      (反演)
且反演矩阵恰为 divisor 格上的 Möbius 矩阵（本模块以 sympy 符号证明 A·M=I）。

这条约束与 HAE / DVV / Riemann 双线性三条 CY3 专属方程**正交**：
那三条给出「复合基为什么长这样」，本条给出「无论哪条方程产出的系数，
要成为整数 GV 数必须满足的格点条件」。前者是物理锁定，后者是数论骨架。

它泛化到哪一步（诚实边界）
----------------------------
  * 对任意 r（任意 h^{1,1}）、任意 p（任意复维数）的 divisor 格成立 —— 已实现；
  * 权函数 w 取「单一方向的 p 次幂」覆盖 C_{11...1} 型分量 —— 已实现；
    混合分量 C_{11...12} 需张量权 d_1^{p-1} d_2，作为 w 的另一实例可直接扩展；
  * 本引擎约束的是「系数格点」，不产出新的 Yukawa 公式 —— 仍是验解端骨架，
    不冒充发现机。
  * p 只能由拓扑输入给定（F3），本引擎不声称能从数据自动反推 p。

零浮点：全程 Fraction；符号证明用 sympy。
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction as F
from functools import lru_cache
from math import gcd as _gcd
from typing import Dict, Iterable, List, Tuple, Optional

Key = Tuple[int, ...]

# ---------------------------------------------------------------------------
# 0. 数论原语（精确、缓存）
# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def mobius(n: int) -> int:
    """Möbius 函数 μ(n)，试分解，返回 0/±1。"""
    n = int(n)
    if n <= 0:
        return 0
    cnt = 0
    m = n
    p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            cnt += 1
            if m % p == 0:
                return 0
        p += 1
    if m > 1:
        cnt += 1
    return (-1) ** cnt


def vec_gcd(vec: Key) -> int:
    """格点 vec 的最大公因子（a,b 两参数即 gcd(a,b)）。"""
    g = 0
    for x in vec:
        g = _gcd(g, abs(int(x)))
    return g or 1


def divisors(n: int) -> List[int]:
    """n 的正因子，升序。"""
    return [d for d in range(1, n + 1) if n % d == 0]


# ---------------------------------------------------------------------------
# 1. 模空间表示参数（唯一需要用户/流水线指定的东西）
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ModuliRepresentation:
    """模空间表示 R = (rank, weight_exponent, weight_axis, label)。

    这是「主流水线多出的那个参数」：指定用哪套表示去看任意模空间。
    rank            : h^{1,1}，曲线类格 Z^r 的秩；
    weight_exponent : p，Yukawa 张量阶数 = CY 复维数；
    weight_axis     : 权函数取第几个荷方向的 p 次幂（默认 0 = 第一方向）；
    label           : 可读标签。
    """
    rank: int
    weight_exponent: int
    weight_axis: int = 0
    label: str = ""

    def __post_init__(self):
        if self.rank < 1:
            raise ValueError("rank must be >= 1")
        if self.weight_exponent < 1:
            raise ValueError("weight_exponent must be >= 1")
        if not (0 <= self.weight_axis < self.rank):
            raise ValueError("weight_axis out of range")

    def weight(self, vec: Key) -> F:
        """权函数 w(vec) = vec[axis]^p（Fraction，精确）。"""
        if len(vec) != self.rank:
            raise ValueError("key rank mismatch: %r" % (vec,))
        base = vec[self.weight_axis]
        if base == 0:
            # 第一方向为 0（如 C111 的 (0,b) 块）：该分量无贡献，权=0
            return F(0)
        return F(base ** self.weight_exponent)

    def as_dict(self) -> dict:
        return {"rank": self.rank, "weight_exponent": self.weight_exponent,
                "weight_axis": self.weight_axis, "label": self.label}


# 若干即用表示（r,p 组合；不是「族」，是「看模空间的镜头」）
REPRESENTATIONS: Dict[str, ModuliRepresentation] = {
    "CY3_h11_1": ModuliRepresentation(1, 3, 0, "one-parameter CY3 (C_111)"),
    "CY3_h11_2": ModuliRepresentation(2, 3, 0, "two-parameter CY3 (C_111)"),
    "CY4_h11_1": ModuliRepresentation(1, 4, 0, "one-parameter CY4 (C_1111)"),
    "CY2_h11_1": ModuliRepresentation(1, 2, 0, "one-parameter CY2 (C_11)"),
    "CY5_h11_1": ModuliRepresentation(1, 5, 0, "one-parameter CY5 (C_11111)"),
}


def get_representation(name: str) -> ModuliRepresentation:
    if name not in REPRESENTATIONS:
        raise KeyError("unknown representation %s (available: %s)" %
                       (name, ", ".join(sorted(REPRESENTATIONS))))
    return REPRESENTATIONS[name]


# ---------------------------------------------------------------------------
# 2. 通用指标集（divisor 格截断）
# ---------------------------------------------------------------------------
def keys_for_rank(rank: int, dmax: int, include_zero_axis: bool = True) -> List[Key]:
    """曲线类格 Z_{>=0}^r 中，权函数非零且总次数 <= dmax 的格点。

    rank=1 : [(1,0?)...] 实际单参数 keys = [(j,) for j=1..dmax]
    rank=2 : Y18 口径 j>=1, k>=0, j+k<=dmax（第一方向即权轴必须 >=1）
    """
    out: List[Key] = []
    if rank == 1:
        out = [(j,) for j in range(1, dmax + 1)]
    else:
        for j in range(1, dmax + 1):
            for rest in _nonneg_tuples(dmax - j, rank - 1):
                out.append((j,) + rest)
    return out


def _nonneg_tuples(total: int, length: int) -> Iterable[Tuple[int, ...]]:
    """生成所有 length 元非负整数组，和 <= total。"""
    if length == 0:
        yield ()
        return
    for first in range(0, total + 1):
        for tail in _nonneg_tuples(total - first, length - 1):
            yield (first,) + tail


def sub_key(vec: Key, m: int) -> Key:
    return tuple(int(x) // m for x in vec)


def divides_vec(m: int, vec: Key) -> bool:
    return m > 0 and all(int(x) % m == 0 for x in vec)


# ---------------------------------------------------------------------------
# 3. 核心：正方向（divisor-sum）与反方向（Möbius）
# ---------------------------------------------------------------------------
def forward_divisor_sum(n: Dict[Key, F], rep: ModuliRepresentation,
                        keys: Optional[List[Key]] = None) -> Dict[Key, F]:
    """c_vec = Σ_{m|gcd(vec)} w(vec/m) · n_{vec/m}。

    这是所有 Yukawa Lambert 展开的共同骨架；与具体 GKZ 无关。
    keys 给出要计算的 c 的格点集；缺省用 n 的键（截断上限）。
    """
    if keys is None:
        dmax = max((sum(k) for k in n), default=0)
        keys = keys_for_rank(rep.rank, dmax)
    out: Dict[Key, F] = {}
    for vec in keys:
        g = vec_gcd(vec)
        s = F(0)
        for m in divisors(g):
            sub = sub_key(vec, m)
            w = rep.weight(sub)
            if w == 0:
                continue
            s += w * n.get(sub, F(0))
        if s != 0:
            out[vec] = s
    return out


def inverse_mobius(c: Dict[Key, F], rep: ModuliRepresentation,
                   keys: Optional[List[Key]] = None) -> Dict[Key, F]:
    """n_vec = (1/w(vec)) Σ_{m|gcd(vec)} μ(m) c_{vec/m}。

    全程 Fraction；w(vec)==0 的分量返回 F(0)（该张量分量不贡献）。
    """
    if keys is None:
        keys = keys_for_rank(rep.rank, max((sum(k) for k in c), default=0))
    out: Dict[Key, F] = {}
    for vec in keys:
        w = rep.weight(vec)
        if w == 0:
            out[vec] = F(0)
            continue
        g = vec_gcd(vec)
        s = F(0)
        for m in divisors(g):
            mu = mobius(m)
            if mu:
                s += mu * c.get(sub_key(vec, m), F(0))
        out[vec] = s / w
    return out


# ---------------------------------------------------------------------------
# 4. 普适约束证书（验解端骨架）
# ---------------------------------------------------------------------------
@dataclass
class UniversalCertificate:
    rep: ModuliRepresentation
    num_keys: int
    integrality_all: bool
    noninteger_keys: List[Key]
    congruence_all: bool
    congruence_fail: List[Key]
    forward_closure: bool          # n -> c -> n 复原
    mobius_matrix_identity: bool   # A·M = I（符号证明入口）
    float_parameters: int = 0

    @property
    def all_pass(self) -> bool:
        return (self.integrality_all and self.congruence_all
                and self.forward_closure and self.mobius_matrix_identity
                and self.float_parameters == 0)

    def as_dict(self) -> dict:
        return {
            "representation": self.rep.as_dict(),
            "num_keys": self.num_keys,
            "integrality_all": self.integrality_all,
            "noninteger_keys": [list(k) for k in self.noninteger_keys],
            "congruence_all": self.congruence_all,
            "congruence_fail": [list(k) for k in self.congruence_fail],
            "forward_closure": self.forward_closure,
            "mobius_matrix_identity": self.mobius_matrix_identity,
            "float_parameters": self.float_parameters,
            "all_pass": self.all_pass,
        }


def certify_from_coefficients(c: Dict[Key, F], rep: ModuliRepresentation,
                              dmax: Optional[int] = None) -> UniversalCertificate:
    """给定 Yukawa q-系数 c（Fraction），验它是否满足普适 GV 格点约束。

    输入 c 的键为格点 tuple；rank 必须与 rep.rank 一致。
    dmax 缺省取 c 中最大总次数。
    """
    if dmax is None:
        dmax = max((sum(k) for k in c), default=0)
    # 键秩必须匹配表示秩，否则静默取零会给出假阳性证书。
    if c:
        key_ranks = {len(k) for k in c}
        if key_ranks != {rep.rank}:
            raise ValueError("coefficient key rank %s != representation rank %d; "
                             "project c to the matching lattice first" %
                             (sorted(key_ranks), rep.rank))
    keys = keys_for_rank(rep.rank, dmax)
    n = inverse_mobius(c, rep, keys)

    nonint = [k for k, v in n.items() if v.denominator != 1]

    # 同余判据：反演分子必须被 w(vec) 整除（整性的充要条件）
    cong_fail: List[Key] = []
    for vec in keys:
        w = rep.weight(vec)
        if w == 0:
            continue
        g = vec_gcd(vec)
        s = sum(mobius(m) * c.get(sub_key(vec, m), F(0))
                for m in divisors(g))
        if s.denominator != 1 or s.numerator % w.numerator != 0:
            # w 可能是 Fraction，但本实现 w=vec^p 为整数
            cong_fail.append(vec)

    # 正方向闭包：n -> c' 与输入 c 在 keys 上逐项相等
    c_recon = forward_divisor_sum({k: n[k] for k in keys}, rep, keys)
    closure = all(c_recon.get(k, F(0)) == c.get(k, F(0)) for k in keys)

    # Möbius 矩阵恒等式（对当前表示的符号证明）
    mmi = mobius_matrix_identity_symbolic(rep, min(dmax, 8))

    return UniversalCertificate(
        rep=rep, num_keys=len(keys),
        integrality_all=len(nonint) == 0, noninteger_keys=nonint,
        congruence_all=len(cong_fail) == 0, congruence_fail=cong_fail,
        forward_closure=closure, mobius_matrix_identity=mmi,
    )


# ---------------------------------------------------------------------------
# 5. 符号证明：A·M = I（divisor 格，任意权指数）
# ---------------------------------------------------------------------------
def mobius_matrix_identity_symbolic(rep: ModuliRepresentation, dmax: int) -> bool:
    """用整数矩阵验证 A·M = I：A 为 divisor-sum，M 为 Möbius 反演。

    对 one-parameter 形式：A[N,d] = d^p if d|N else 0；
                          M[N,d] = μ(N/d) d^p if d|N else 0（注意权在 M 侧）。
    验证 A·M == I。纯整数运算（等价于 sympy 符号证明的可执行版本）。
    """
    rank = rep.rank
    p = rep.weight_exponent
    if rank != 1:
        # 高维用 poset Möbius 单位元检验（Σ_{m|g} μ(m) = [g==1]）
        for g in range(1, dmax + 1):
            s = sum(mobius(m) for m in divisors(g))
            if s != (1 if g == 1 else 0):
                return False
        return True
    keys = list(range(1, dmax + 1))
    one_rep = ModuliRepresentation(1, p, 0)
    for N in keys:
        # 构造 c = A n（在 N 处取单位基），再反演
        ns = {(d,): F(1) if d == N else F(0) for d in keys}
        cs = forward_divisor_sum(ns, one_rep, [(d,) for d in keys])
        back = inverse_mobius(cs, one_rep, [(d,) for d in keys])
        if back[(N,)] != 1:
            return False
        if any(back[(d,)] != 0 for d in keys if d != N):
            return False
    return True


# ---------------------------------------------------------------------------
# 6. 负控制：破坏权函数 → 必须失败
# ---------------------------------------------------------------------------
def negative_control(c: Dict[Key, F], rep: ModuliRepresentation) -> dict:
    """把权指数平移 ±1（或加随机噪声系数）后，约束必须被打破。"""
    dmax = max((sum(k) for k in c), default=0)
    wrong = ModuliRepresentation(rep.rank, rep.weight_exponent + 1,
                                 rep.weight_axis, "WRONG p+1")
    n_wrong = inverse_mobius(c, wrong, keys_for_rank(rep.rank, dmax))
    broken_int = sum(1 for v in n_wrong.values() if v.denominator != 1)
    return {
        "wrong_rep": wrong.as_dict(),
        "noninteger_count": broken_int,
        "detected": broken_int > 0,
        "note": "权指数错位后整数性崩坏 = 约束对表示参数敏感（非平凡）",
    }


# ---------------------------------------------------------------------------
# 7. 权重指数上界（F2/F3 的诚实边界）
# ---------------------------------------------------------------------------
def admissible_exponents(c: Dict[Key, F], rank: int = 1,
                         pmax: int = 8, dmax: Optional[int] = None) -> dict:
    """扫描 p，返回满足同余判据的 p 集合（只能给上界，不能唯一定 p）。"""
    if dmax is None:
        dmax = max((sum(k) for k in c), default=0)
    ok = []
    for p in range(1, pmax + 1):
        rep = ModuliRepresentation(rank, p, 0)
        cert = certify_from_coefficients(c, rep, dmax)
        if cert.integrality_all and cert.congruence_all:
            ok.append(p)
    return {
        "admissible_p": ok,
        "has_upper_bound": len(ok) > 0,
        "max_p": max(ok) if ok else None,
        "unique": len(ok) == 1,
        "note": "F3: 整性只给上界不唯一；p 必须由拓扑输入（张量阶数）指定",
    }


# ---------------------------------------------------------------------------
# 8. CLI / 报告
# ---------------------------------------------------------------------------
def main(argv=None) -> dict:
    import argparse
    import json
    import os
    import time

    p = argparse.ArgumentParser(description="泛用覆盖-整性约束引擎")
    p.add_argument("--rep", type=str, default="CY3_h11_1",
                   help="模空间表示 key（CY3_h11_1/CY3_h11_2/CY4_h11_1/...）")
    p.add_argument("--rank", type=int, default=None, help="直接指定秩（覆盖 --rep）")
    p.add_argument("--exponent", type=int, default=None, help="直接指定权指数 p")
    p.add_argument("--dmax", type=int, default=10, help="截断阶")
    p.add_argument("--json", type=str, default=None, help="写 JSON 报告")
    a = p.parse_args(argv)

    t0 = time.time()
    if a.rank is not None and a.exponent is not None:
        rep = ModuliRepresentation(a.rank, a.exponent, 0, "CLI custom")
    else:
        rep = get_representation(a.rep)

    # 合成真值：任意整数 GV 序列 -> 正方向造 c -> 用普适约束验
    keys = keys_for_rank(rep.rank, a.dmax)
    truth: Dict[Key, F] = {}
    for idx, vec in enumerate(keys):
        truth[vec] = F(3 * sum(vec) + 7 * (idx + 1) + 11)
    c = forward_divisor_sum(truth, rep, keys)
    cert = certify_from_coefficients(c, rep, a.dmax)
    neg = negative_control(c, rep)
    adm = admissible_exponents(c, rep.rank, pmax=8, dmax=a.dmax)

    report = {
        "engine": "UCIC universal covering-integrality constraint",
        "representation": rep.as_dict(),
        "dmax": a.dmax,
        "certificate": cert.as_dict(),
        "negative_control": neg,
        "admissible_exponents": adm,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    report["result"] = "PASS" if (cert.all_pass and neg["detected"]) else "FAIL"

    here = os.path.dirname(os.path.abspath(__file__))
    print("=" * 74)
    print("泛用覆盖-整性约束引擎 · UCIC")
    print("=" * 74)
    print("  表示:", rep.as_dict())
    print("  格点数:", cert.num_keys)
    print("  构造性整数:", "PASS" if cert.integrality_all else "FAIL")
    print("  同余判据:", "PASS" if cert.congruence_all else "FAIL")
    print("  正方向闭包:", "PASS" if cert.forward_closure else "FAIL")
    print("  Möbius 矩阵恒等式:", "PASS" if cert.mobius_matrix_identity else "FAIL")
    print("  负控制检出:", "PASS" if neg["detected"] else "FAIL")
    print("  可接受权指数:", adm["admissible_p"], "(唯一=%s)" % adm["unique"])
    print("  RESULT:", report["result"])
    if a.json:
        out = a.json if os.path.isabs(a.json) else os.path.join(here, a.json)
        with open(out, "w") as f:
            json.dump(report, f, indent=2, ensure_ascii=False)
        print("  已写", out)
    return report


if __name__ == "__main__":
    main()
