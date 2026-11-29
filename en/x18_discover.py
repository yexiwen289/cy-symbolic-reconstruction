"""
x18_discover.py — Advance the new instanton numbers of X18(1,1,1,6,9) for j+k>=8
=====================================================================
CFKMP II (1994) Table 7.1 only goes up to j+k<=7; this script advances into the literature gap.
Triple verification: (1) convergence under doubled dps (2) integrality (3) low-order anchoring.
"""
import sys
import os
import json
import time
import mpmath as mp
import x18_formal as X

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results2')


def clear_caches():
    for f in (X.H, X.Ck, X.A_k, X.uk, X.Yk, X.Nk, X.utildek, X.build_series):
        f.cache_clear()


def compute(dps, dmax, N):
    mp.mp.dps = dps
    clear_caches()
    y = X.yukawa111(N)
    n = X.instantons_from_y111(y, dmax)
    return n


def main():
    # default matches the paper: 38 new numbers at j+k <= 11 (dmax=11)
    dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    N = dmax + 3
    print(f"=== 推进 X18 瞬子数到 j+k<={dmax} (文献 Table 7.1 只到 7) ===")

    t0 = time.time()
    print(f"\n[1] dps=60 计算中... (N={N})")
    n60 = compute(60, dmax, N)
    print(f"    done in {time.time()-t0:.1f}s")

    t1 = time.time()
    print(f"[2] dps=120 计算中 (精度收敛对照)...")
    n120 = compute(120, dmax, N)
    print(f"    done in {time.time()-t1:.1f}s")

    # --- Convergence test ---
    print("\n=== 精度收敛测试: dps=60 vs 120 ===")
    max_reldiff = mp.mpf(0)
    conv_ok = True
    for key in sorted(n120):
        a, b = n60[key], n120[key]
        denom = max(1, abs(b))
        reldiff = abs(a - b) / denom
        max_reldiff = max(max_reldiff, reldiff)
        if reldiff > mp.mpf('1e-12'):
            conv_ok = False
            print(f"  CONVERGENCE FAIL n_{key}: {mp.nstr(a,15)} vs {mp.nstr(b,15)} reldiff={mp.nstr(reldiff,3)}")
    print(f"  max relative difference = {mp.nstr(max_reldiff,4)}")
    print(f"  CONVERGENCE: {'PASS' if conv_ok else 'FAIL'}")

    # --- Truncation-order convergence: N vs N+4 (14 vs 18 for dmax=11) ---
    dps_high = 120
    print(f"\n=== 截断阶收敛测试: N={N} vs {N+4} ===")
    nN_low = n120
    nN_high = compute(dps_high, dmax, N + 4)
    max_trunc_absdiff = max(abs(nN_low[k] - nN_high[k]) for k in nN_low)
    trunc_ok = max_trunc_absdiff == 0
    print(f"  max absolute difference = {mp.nstr(max_trunc_absdiff, 6)}")
    print(f"  TRUNCATION: {'PASS' if trunc_ok else 'FAIL'}")

    # --- Integrality + extraction of new numbers ---
    print("\n=== 新瞬子数 n_{jk} (j+k>=8, 文献空白区) ===")
    new_numbers = {}
    int_ok = True
    for key in sorted(n120, key=lambda k: (k[0] + k[1], k[0])):
        j, k = key
        if j + k < 8:
            continue
        val = n120[key]
        nearest = mp.nint(val)
        dev = abs(val - nearest)
        ok_int = dev < mp.mpf('1e-6') * max(1, abs(val))
        int_ok = int_ok and ok_int
        iv = int(nearest)
        new_numbers[f"{j},{k}"] = iv
        print(f"  n_{{{j},{k}}} = {mp.nstr(val, 18):>22}  -> integer {iv:>18}  "
              f"{'INT' if ok_int else 'NON-INT (dev='+mp.nstr(dev,3)+')'}")

    # --- Low-order anchor re-check ---
    print("\n=== 低阶锚定复核 (j+k<=7) ===")
    anchor = {(1, 1): -1080, (2, 1): 143370, (3, 1): 204071184,
              (4, 1): 21772947555, (5, 1): 1076518252152,
              (2, 2): -574560, (3, 3): -913383000, (1, 6): 19369800}
    anchor_ok = True
    for key, tg in anchor.items():
        got = n120.get(key, mp.mpf(0))
        ok = abs(got - tg) < mp.mpf('1e-6') * max(1, abs(tg))
        anchor_ok = anchor_ok and ok
        if not ok:
            print(f"  ANCHOR FAIL n_{key}: {mp.nstr(got,15)} vs {tg}")
    print(f"  anchors: {'ALL PASS' if anchor_ok else 'FAIL'}")

    # --- n_{j,0}=540 check ---
    n_j0_ok = all(abs(n120.get((j, 0), 0) - 540) < mp.mpf('1e-6') for j in range(1, dmax + 1))
    print(f"  n_{{j,0}}=540: {'PASS' if n_j0_ok else 'FAIL'}")

    summary = dict(
        manifold="X_18(1,1,1,6,9) CFKMP II",
        max_bidegree=dmax,
        literature_bound="j+k<=7 (CFKMP 1994 Table 7.1)",
        new_instantons=new_numbers,
        convergence_pass=conv_ok,
        truncation_pass=trunc_ok,
        truncation_N_low=N,
        truncation_N_high=N + 4,
        max_trunc_absdiff=mp.nstr(max_trunc_absdiff, 6),
        max_reldiff=mp.nstr(max_reldiff, 6),
        integer_pass=int_ok,
        anchor_pass=anchor_ok,
        n_j0_pass=n_j0_ok,
        dps_low=60, dps_high=120,
    )
    with open(os.path.join(OUT, 'x18_new_instantons.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    print("\n=== 总判定 ===")
    print(f"  convergence={conv_ok}  truncation={trunc_ok}  integer={int_ok}  anchor={anchor_ok}  n_j0={n_j0_ok}")
    overall = conv_ok and trunc_ok and int_ok and anchor_ok and n_j0_ok
    print(f"  OVERALL: {'ALL CHECKS PASS — new numbers validated' if overall else 'SOME CHECK FAILED'}")
    print(f"\nsaved results2/x18_new_instantons.json")
    print(f"total elapsed {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
