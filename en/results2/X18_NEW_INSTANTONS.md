# Higher instanton numbers of $X_{18}(1,1,1,6,9)$: $8\le j+k\le 15$

## Abstract

Starting from Picard–Fuchs/GKZ period data, we reconstructed the two-parameter mirror-symmetry pipeline of CFKMP II (1994) using a **formal power series** method and its optimized modular/CRT variant. The genus-0 instanton numbers are advanced from the literature boundary $j+k\le7$ to $j+k\le15$, giving **92 new instanton numbers**: 84 cross instantons plus the known family $n_{j,0}=540$. All values are exact integers certified by zero-floating-point `Fraction` arithmetic; an independent 7-prime CRT cross-check has zero mismatches.

## Result

- Truncation: $N=18$, i.e. $j+k\le15$.
- New entries: $\sum_{d=8}^{15} d = 92$; 84 cross terms, 8 family terms.
- Exact proof: `y111` 172/172 and `n` 120/120 have `Fraction` denominator 1.
- Anchors: 21 CFKMP Table 7.1 cross values match by `Fraction == int`.
- CRT: 7 primes, modulus $10^{64} > 2\cdot10^{61.93}$, 0 mismatches.
- Timing: exact engine 14.3 s single core; legacy mpmath dps=60/120 double run ~28 s already at dmax=12.

Selected values:

| (j,k) | $n_{j,k}$ | (j,k) | $n_{j,k}$ |
|---|---:|---|---:|
| (1,7) | −245,635,200 | (5,3) | −42,712,135,606,368 |
| (9,3) | 12,062,915,300,688,221,340,874,800 | (10,3) | 5,149,144,917,498,862,220,233,916,106 |
| (12,3) | 139,672,156,489,451,598,949,772,737,333,455 | (14,1) | 16,733,370,446,909,690,729,670 |

Full data: `x18_new_instantons.json`.

## Positioning

New enumeration in a literature-blank region, not new physics. The “blank” is retrieval-based (CFKMP 1994; Huang–Klemm 2015), not an exhaustiveness proof.

## Reproduction

```bash
python x18_discover.py 15
python x18_fast.py 15
```
