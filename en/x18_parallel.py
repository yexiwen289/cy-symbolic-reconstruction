"""
x18_parallel.py — parallel + Horner-composed majorant upper-bound engine.

Two exact, bound-preserving optimizations over x18_fast:

  1. Horner composition:  compose(f,g1,g2) = sum_i g1^i * (sum_j c_ij g2^j).
     Reduces the O(N^2) per-term mulps inside x18_fast.compose to O(N),
     i.e. compose drops from O(N^6) to O(N^5).  Truncation is a ring
     homomorphism, so the result is coefficient-for-coefficient identical.

  2. Selective parallel mulp: products with |f|*|g| >= THRESHOLD are split
     across a persistent process pool.  Majorant coefficients are nonnegative
     integers, so partial-sum merge order is irrelevant (bit-identical).

Both are installed by monkeypatching x18_fast, so every other algebraic step
(invp, expp, T1..T4, Moebius inversion) stays exactly the original code.

CLI:
  python x18_parallel.py 30          # bounds for 8<=j+k<=30
  python x18_parallel.py 35 --json   # save results2/x18_bounds_parallel_N35.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from fractions import Fraction as F
from multiprocessing import Pool, get_context

import x18_fast as XF
from x18_fast import addp, scalep, invp, MajorRing

_POOL = None
_NW = 0
_THRESHOLD = 30000          # |f|*|g| below this stays sequential
_TASKS = 0                  # diagnostic counters
_PARALLEL_CALLS = 0
_COMPOSE_CALLS = 0


def _init_pool(nw: int):
    global _POOL, _NW
    _NW = nw
    ctx = get_context('spawn')
    _POOL = ctx.Pool(nw)


def _mulp_chunk(task):
    chunk, g_items, N, p = task
    o = {}
    for i, j, a in chunk:
        for k, l, b in g_items:
            if i + k + j + l > N:
                continue
            key = (i + k, j + l)
            v = a * b
            if p:
                v %= p
            o[key] = o.get(key, 0) + v
    if p:
        return {k: v % p for k, v in o.items() if v % p}
    return {k: v for k, v in o.items() if v}


def mulp_par(f, g, N, R):
    """Drop-in replacement for x18_fast.mulp with selective parallel dispatch."""
    global _TASKS, _PARALLEL_CALLS
    fi = [(i, j, a) for (i, j), a in f.items() if a]
    gi = [(k, l, b) for (k, l), b in g.items() if b]
    if not fi or not gi:
        return {}
    if _POOL is None or len(fi) * len(gi) < _THRESHOLD:
        return _SEQ_MULP(f, g, N, R)
    _PARALLEL_CALLS += 1
    p = getattr(R, 'p', None)
    chunks = [fi[i::_NW] for i in range(_NW)]
    tasks = [(c, gi, N, p) for c in chunks if c]
    _TASKS += len(tasks)
    partials = _POOL.map(_mulp_chunk, tasks, chunksize=1)
    o = {}
    for part in partials:
        for k, v in part.items():
            o[k] = o.get(k, 0) + v
    if p:
        return {k: v % p for k, v in o.items() if v % p}
    return {k: v for k, v in o.items() if v}


_SEQ_MULP = XF.mulp
_SEQ_INVERT = XF.invert_mirror
_SEQ_COMPOSE = XF.compose


def build_powers(g1, g2, N, R):
    """p1[i]=g1^i, p2[j]=g2^j, truncated to total degree N."""
    one = R.coerce(F(1)) if hasattr(R, 'coerce') else 1
    p1 = [{(0, 0): one}]
    p2 = [{(0, 0): one}]
    for _ in range(N):
        p1.append(mulp_par(p1[-1], g1, N, R))
        p2.append(mulp_par(p2[-1], g2, N, R))
    return p1, p2


def compose_horner(f, g1, g2, N, R, powers=None):
    """compose(f,g1,g2) via Horner: sum_i g1^i * (sum_j c_ij g2^j)."""
    global _COMPOSE_CALLS
    _COMPOSE_CALLS += 1
    p1, p2 = powers if powers is not None else build_powers(g1, g2, N, R)
    # group f's coefficients by their g1 exponent i
    rows = {}
    for (i, j), c in f.items():
        if i + j <= N and c:
            rows.setdefault(i, {})[j] = c
    o = {}
    one = {(0, 0): R.coerce(F(1))}
    for i, cs in rows.items():
        row = {}
        for j, c in cs.items():
            row = addp(row, scalep(p2[j], c, R), N, R)
        if row:
            o = addp(o, mulp_par(p1[i], row, N, R), N, R)
        elif 0 in cs:
            o = addp(o, scalep(one, cs[0], R), N, R)
    return o


def invert_mirror_parallel(N, R, v0, S1, S2, iters=None):
    """Same algebra as x18_fast.invert_mirror, powers reused 3x per step."""
    one = R.coerce(F(1))
    minus1 = R.coerce(F(-1))
    three = R.coerce(F(3))
    w1 = {(1, 0): minus1}
    w2 = {(0, 1): minus1}
    for _ in range(iters if iters is not None else N + 3):
        p1, p2 = build_powers(w1, w2, N, R)
        a0 = compose_horner(v0, w1, w2, N, R, (p1, p2))
        a1 = compose_horner(S1, w1, w2, N, R, (p1, p2))
        a2 = compose_horner(S2, w1, w2, N, R, (p1, p2))
        iv0 = invp(a0, N, R)
        r1 = scalep(mulp_par(a1, iv0, N, R), minus1, R)
        r2 = scalep(mulp_par(a2, iv0, N, R), three, R)
        w1n = mulp_par({(1, 0): minus1}, XF.expp(r1, N, R), N, R)
        w2n = mulp_par({(0, 1): minus1}, XF.expp(r2, N, R), N, R)
        if w1n == w1 and w2n == w2:
            break
        w1, w2 = w1n, w2n
    return w1, w2


def install():
    """Activate the parallel pipeline inside x18_fast (idempotent)."""
    XF.mulp = mulp_par
    XF.compose = compose_horner
    XF.invert_mirror = invert_mirror_parallel


def uninstall():
    XF.mulp = _SEQ_MULP
    XF.compose = _SEQ_COMPOSE
    XF.invert_mirror = _SEQ_INVERT


def bounds_report_parallel(N=30, start=8, nw=None):
    t0 = time.time()
    global _TASKS, _PARALLEL_CALLS, _COMPOSE_CALLS
    _TASKS = _PARALLEL_CALLS = _COMPOSE_CALLS = 0
    if nw is None:
        nw = max(2, min(15, (os.cpu_count() or 4) - 1))
    _init_pool(nw)
    install()
    try:
        ymaj = XF.yukawa111(N, MajorRing())
        nb = XF.instanton_upper_bounds(N, ymaj)
        rows = {}
        for key, b in nb.items():
            j, k = map(int, key.split(','))
            d = j + k
            if d < start or b == 0:
                continue
            rows[key] = dict(j=j, k=k, degree=d,
                             log10_upper=round(math.log10(b), 3),
                             upper_digits=len(str(b)),
                             lower=540 if k == 0 else 1,
                             lower_kind=("exact 540" if k == 0 else "trivial >=1"))
        by_level = {}
        for r in rows.values():
            by_level.setdefault(r['degree'], []).append(r['log10_upper'])
        cross = {k: v for k, v in rows.items() if not k.endswith(',0')}
        peak_key = max(cross, key=lambda k: cross[k]['log10_upper'])
        summary = dict(
            N=N, bound_scope=f"8<=j+k<={N}", entries=len(rows), workers=nw,
            method="nonnegative integer majorant; Horner compose + parallel mulp; "
                   "|y|<=B; |n|<=ceil(sum_{m|gcd} B_{j/m,k/m}/j^3)",
            parallel_tasks=_TASKS, parallel_calls=_PARALLEL_CALLS,
            compose_calls=_COMPOSE_CALLS,
            peak_cross_term=peak_key, peak_upper_integer=str(nb[peak_key]),
            max_log10_upper=max((r['log10_upper'] for r in rows.values()), default=0),
            level_max_log10_upper={str(d): max(v) for d, v in sorted(by_level.items())},
            elapsed=round(time.time() - t0, 2),
            rows=rows)
        return summary
    finally:
        _POOL.close()
        _POOL.join()
        uninstall()


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 30
    save = '--json' in sys.argv
    res = bounds_report_parallel(N)
    print(f"parallel bounds: 8<=j+k<={N}, {res['entries']} entries, "
          f"max log10 upper={res['max_log10_upper']}, "
          f"peak={res['peak_cross_term']} log10={res['level_max_log10_upper'][str(N)]}, "
          f"{res['elapsed']}s, workers={res['workers']}, "
          f"parallel calls={res['parallel_calls']} tasks={res['parallel_tasks']} "
          f"compose calls={res['compose_calls']}")
    if save:
        path = f'results2/x18_bounds_parallel_N{N}.json'
        with open(path, 'w') as f:
            json.dump(res, f, indent=2)
        print('saved', path)
