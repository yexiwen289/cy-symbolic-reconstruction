#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent reproducibility + speed benchmark: can the traditional chain independently reach our 92 new instanton numbers?

Three mutually independent chains compute X18 instanton numbers from zero instanton input at the
same dmax=15 (j+k<=15), compare item-by-item against the 92 authoritative entries, and time the
two stages separately (y111 generation vs inversion):

  traditional : charges -> GKZ Frobenius -> CFKMP Yukawa -> bivariate Moebius (pure Fraction)
  coefficient : GKZ y111 (mpmath 80dps) -> anchored linear system lu_solve (our method core)
  exact       : x18_exact y111 (pure Fraction) -> bivariate Moebius

Each chain runs cold in an independent subprocess to avoid global mp.dps cross-contamination.
Writes results2/INDEPENDENT_REPRODUCTION.json.

Honesty note: this script only measures "independent reproducibility" and "real wall-clock time";
it does not overstate the novelty of any method.
"""
import os
import sys
import json
import time
import textwrap
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
DMAX = 15
N = 18

TRAD_CODE = textwrap.dedent('''
    import time, json, sys
    sys.path.insert(0, '.')
    import gkz_two_param as G
    truth = json.load(open('results2/x18_new_instantons.json'))['new_instantons']
    m = G.get_model('6,-1,-2,-3;3,-1,-1,-1')
    t0 = time.perf_counter(); y = m.yukawa111(N); t1 = time.perf_counter()
    n = {}
    for j in range(1, DMAX + 1):
        for k in range(0, DMAX + 1):
            if j + k > DMAX: continue
            s = G.F(0)
            for mm in range(1, j + 1):
                if j % mm == 0 and k % mm == 0:
                    s += G.mobius(mm) * y.get((j // mm, k // mm), G.F(0))
            n[(j, k)] = s / G.F(j ** 3)
    t2 = time.perf_counter()
    match = sum(1 for kk, tv in truth.items() if n.get(tuple(map(int, kk.split(',')))) == tv)
    print(json.dumps({"gen": t1-t0, "inv": t2-t1, "total": t2-t0, "match": match,
                      "total_truth": len(truth), "count": len(n),
                      "all_integer": all(v.denominator == 1 for v in n.values())}))
''')

COEFF_CODE = textwrap.dedent('''
    import time, json, sys
    sys.path.insert(0, '.')
    import mpmath as mp; mp.mp.dps = 80
    import sr_coefficient_solver as S
    truth = json.load(open('results2/x18_new_instantons.json'))['new_instantons']
    t0 = time.perf_counter(); y = S.yukawa_coefficients(N, 80); t1 = time.perf_counter()
    n = S.solve_instantons(y, DMAX); t2 = time.perf_counter()
    match = sum(1 for kk, tv in truth.items()
                if tuple(map(int, kk.split(','))) in n and abs(n[tuple(map(int, kk.split(',')))] - tv) < 1)
    print(json.dumps({"gen": t1-t0, "inv": t2-t1, "total": t2-t0, "match": match,
                      "total_truth": len(truth), "count": len(n),
                      "all_integer": all(abs(v - mp.nint(v)) < mp.mpf('1e-20') for v in n.values())}))
''')

EXACT_CODE = textwrap.dedent('''
    import time, json, sys
    sys.path.insert(0, '.')
    import x18_exact as X
    truth = json.load(open('results2/x18_new_instantons.json'))['new_instantons']
    t0 = time.perf_counter(); y = X.yukawa111(N); t1 = time.perf_counter()
    n = X.instantons_from_y111(y, DMAX); t2 = time.perf_counter()
    match = sum(1 for kk, tv in truth.items() if n.get(tuple(map(int, kk.split(',')))) == tv)
    print(json.dumps({"gen": t1-t0, "inv": t2-t1, "total": t2-t0, "match": match,
                      "total_truth": len(truth), "count": len(n),
                      "all_integer": all(v.denominator == 1 for v in n.values())}))
''')

CHAINS = {
    "traditional_fraction": TRAD_CODE,
    "coefficient_solver": COEFF_CODE,
    "x18_exact_fraction": EXACT_CODE,
}


def run_chain(code):
    env = dict(os.environ)
    env['PYTHONPATH'] = HERE
    prefix = (
        "import json\n"
        "truth = json.load(open('results2/x18_new_instantons.json'))\n"
        "DMAX = %d\nN = %d\n" % (DMAX, N)
    )
    p = subprocess.run([sys.executable, '-c', prefix + code],
                       cwd=HERE, env=env, capture_output=True, text=True, timeout=900)
    if p.returncode != 0:
        return {"error": p.stderr[-500:]}
    return json.loads(p.stdout.strip().splitlines()[-1])


def main():
    results = {}
    for name, code in CHAINS.items():
        results[name] = run_chain(code)
        d = results[name]
        if "error" not in d:
            print("[%s] gen=%.3fs inv=%.4fs total=%.3fs match=%d/%d integer=%s" % (
                name, d['gen'], d['inv'], d['total'], d['match'], d['total_truth'], d['all_integer']))
        else:
            print("[%s] ERROR: %s" % (name, d['error'][:200]))

    trad = results.get("traditional_fraction", {})
    coeff = results.get("coefficient_solver", {})
    summary = {
        "dmax": DMAX, "N": N,
        "traditional_reproduces_all_new_numbers": bool(
            trad.get("match") == trad.get("total_truth") == 92),
        "coefficient_reproduces_all_new_numbers": bool(
            coeff.get("match") == coeff.get("total_truth") == 92),
        "all_chains_all_integer": all(
            d.get("all_integer") for d in results.values() if "error" not in d),
        "speed_total_seconds": {k: v.get("total") for k, v in results.items() if "error" not in v},
        "speed_inversion_seconds": {k: v.get("inv") for k, v in results.items() if "error" not in v},
        "fastest_chain": min(
            (k for k, v in results.items() if "error" not in v),
            key=lambda k: results[k]["total"], default=None),
        "chains": results,
    }
    path = os.path.join(HERE, "results2", "INDEPENDENT_REPRODUCTION.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print("Evidence written:", path)
    return summary


if __name__ == "__main__":
    main()
