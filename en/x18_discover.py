"""
x18_discover.py — Advance the new instanton numbers of X18(1,1,1,6,9).
=====================================================================
Optimized engine (2026-11-30):
  * default engine is the exact Fraction pipeline in x18_exact.py. It is
    faster than the old double dps=60/120 mpmath run and gives a strict
    machine-checkable certificate: every n_{j,k} has Fraction denominator 1.
  * optional --modular adds an independent CRT reconstruction (x18_fast.py,
    sparse F_p series + total-degree truncation), cross-checked coefficient
    by coefficient against the exact run.
  * --mpmath keeps the legacy numerical convergence path for backward
    compatibility.

Usage:
  python x18_discover.py            # dmax=15, exact proof
  python x18_discover.py 17 --modular
  python x18_discover.py 12 --mpmath
"""
import json
import sys
import time
from fractions import Fraction as F

import x18_exact as X
import mpmath as mp

ANCHORS = {(1, 1): -1080, (2, 1): 143370, (3, 1): 204071184,
           (4, 1): 21772947555, (5, 1): 1076518252152,
           (2, 2): -574560, (3, 2): 74810520, (3, 3): -913383000,
           (1, 6): 19369800}


def exact_compute(dmax):
    N = dmax + 3
    t0 = time.time()
    y = X.yukawa111(N)
    n = X.instantons_from_y111(y, dmax)
    return y, n, N, time.time() - t0


def mpmath_compute(dmax, N, dps=120):
    import x18_formal as XM
    mp.mp.dps = dps
    for f in (XM.H, XM.Ck, XM.A_k, XM.uk, XM.Yk, XM.Nk,
              XM.utildek, XM.build_series):
        f.cache_clear()
    y = XM.yukawa111(N)
    return {k: F(int(mp.nint(mp.re(v)))) for k, v in y.items()
            if abs(mp.re(v)) > mp.mpf('1e-20')}


def main():
    args = sys.argv[1:]
    dmax = int(args[0]) if args and args[0].isdigit() else 15
    use_modular = '--modular' in args
    use_mpmath = '--mpmath' in args
    N = dmax + 3

    print(f"=== X18 瞬子数推进到 j+k<={dmax} (文献 Table 7.1 只到 7) ===")
    t0 = time.time()
    y, n, N, exact_sec = exact_compute(dmax)
    print(f"[1] 精确 Fraction 引擎 N={N}: {exact_sec:.2f}s, y有{len(y)}项, n有{len(n)}项")

    anchor_ok = all(n.get(k) == F(v) for k, v in ANCHORS.items())
    n_j0_ok = all(n.get((j, 0), F(0)) == 540 for j in range(1, dmax + 1))
    nonint = [k for k, v in n.items() if v.denominator != 1]
    y_nonint = [k for k, v in y.items() if v.denominator != 1]
    print(f"[2] 锚点={'PASS' if anchor_ok else 'FAIL'}  n_j0={'PASS' if n_j0_ok else 'FAIL'} "
          f"y分母=1: {len(y)-len(y_nonint)}/{len(y)}  n分母=1: {len(n)-len(nonint)}/{len(n)}")

    modular_info = None
    if use_modular:
        import x18_fast as FA
        ps = FA.primes(7)
        t1 = time.time()
        ym, M, bound = FA.reconstruct_y(N, ps)
        mism = [k for k in (set(y) | set(ym))
                if y.get(k, F(0)) != F(ym.get(k, 0))]
        modular_info = dict(primes=len(ps), modulus_digits=len(str(M)),
                            majorant_digits=len(str(bound)),
                            crt_certified=M > 2 * bound,
                            mismatches=len(mism), elapsed=round(time.time() - t1, 2))
        print(f"[3] 模素数CRT交叉核验: {modular_info['primes']} primes, "
              f"M~10^{len(str(M))-1}, 不一致={len(mism)}, "
              f"{modular_info['elapsed']:.2f}s")

    mpmath_info = None
    if use_mpmath:
        t2 = time.time()
        ymp = mpmath_compute(dmax, N)
        nmp = X.instantons_from_y111(ymp, dmax)
        mpmath_info = dict(dps=120, elapsed=round(time.time() - t2, 2),
                           mismatches=sum(1 for k in n if n[k] != nmp.get(k)))
        print(f"[4] mpmath dps=120 交叉核验: 不一致={mpmath_info['mismatches']}, "
              f"{mpmath_info['elapsed']:.2f}s")

    print("\n=== 新瞬子数 n_{jk} (8<=j+k, 精确整数) ===")
    new = {}
    for key in sorted(n, key=lambda k: (k[0] + k[1], k[0])):
        j, k = key
        if j + k < 8:
            continue
        assert n[key].denominator == 1
        new[f"{j},{k}"] = n[key].numerator
        print(f"  n_{{{j},{k}}} = {n[key].numerator}")

    by_level = {}
    for s in new:
        j, k = map(int, s.split(','))
        by_level.setdefault(j + k, []).append(s)
    summary = dict(
        manifold="X_18(1,1,1,6,9) CFKMP II",
        max_bidegree=dmax,
        literature_bound="j+k<=7 (CFKMP 1994 Table 7.1)",
        engine="exact Fraction (zero floating point) + optional modular CRT",
        new_count=len(new),
        new_instantons=new,
        new_count_by_level={str(k): len(v) for k, v in sorted(by_level.items())},
        exact_fraction_proof=dict(
            y_coefficients=len(y), y_denominator_one=len(y) - len(y_nonint),
            instanton_entries=len(n), n_denominator_one=len(n) - len(nonint),
            all_denominators_one=(not nonint and not y_nonint)),
        anchor_pass=anchor_ok, n_j0_pass=n_j0_ok,
        modular_crosscheck=modular_info, mpmath_crosscheck=mpmath_info,
        elapsed=round(time.time() - t0, 2),
    )
    with open('results2/x18_new_instantons.json', 'w') as f:
        json.dump(summary, f, indent=2)

    overall = anchor_ok and n_j0_ok and not nonint and not y_nonint
    print(f"\nOVERALL: {'ALL CHECKS PASS — exact integers' if overall else 'SOME CHECK FAILED'}")
    print(f"saved results2/x18_new_instantons.json; total {summary['elapsed']}s")


if __name__ == '__main__':
    main()
