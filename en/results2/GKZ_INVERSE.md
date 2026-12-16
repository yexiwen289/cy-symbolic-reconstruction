# Universal GKZ Inverse Solver: Blind Inversion of Any Legal Charge (2026-12 addition)

## What is new here (not a repackaged special case)

1. **No factorization**: existing `formal_discovery*.py` read R(n) slopes by factorization, broken by cancellation (X18's `6i+3j+3=3(2i+j+1)` drops a column), and cover only "each charge has exactly one positive component". This module uses "bounded partition enumeration + exact pointwise matching", immune to cancellation.

2. **Covers multi-positive-component charges**: e.g. `(3,3,-2,-2,-1,-1)`, structurally out of reach for existing methods.

3. **Corrects an over-claim**: period data uniquely determines the **equivalence class** of `R(n)=c_{n+1}/c_n` after reduction, NOT a particular charge representation. `(-2,2)`, `(-1,-1,1,1)`, `(-3,3)` give the identical `c_n=1` and cannot be distinguished. This module returns the canonical equivalence-class representative, not pretending "unique charge recovery".

## Identifiability theorems (measured)

- Theorem 1 (well-defined): two charges have the same period sequence iff their unreduced rational ratios are equal after reduction. 5 pairs (3 same-class, 2 different-class) all agree.

- Theorem 2 (completeness): enumerating all legal charges (positive/negative sums=d, component count<=2d) always hits the true charge. Measured d=1..6: 1/1,4/4,9/9,25/25,49/49,121/121 all complete.

- Complexity: legal-charge count is partition-square order, only 1764 at d=10, millisecond scale; no sympy factorization, better than brute-force charge search.

## Results

Single-parameter new cases:

| Case | True charge | Observations | Matches | Canonical | Hit |
|---|---|---:|---:|---|:---:|
| multi_pos_33_2211 | [3, 3, -2, -2, -1, -1] | 9 | 1 | [-2, -2, -1, -1, 3, 3] | True |
| multi_pos_22_1111 | [2, 2, -1, -1, -1, -1] | 7 | 1 | [-1, -1, -1, -1, 2, 2] | True |
| multi_pos_421_3321 | [4, 2, 1, -3, -3, -2, 1] | 11 | 4 | [-3, -3, -2, 1, 1, 2, 4] | True |
| X18_strong_cancel | [6, -1, -2, -3] | 9 | 1 | [-3, -2, -1, 6] | True |
| X18_permuted | [6, -3, -2, -1] | 9 | 1 | [-3, -2, -1, 6] | True |

Two parameters (layered inversion):

| Case | Row1 candidates | Row2 candidates | Pairings | Success |
|---|---:|---:|---:|:---:|
| bicubic | 1 | 1 | 1 | True |
| X18 | 1 | 1 | 1 | True |
| multi_pos_2d | 4 | 1 | 1 | True |

- Negative control (random period sequences): all rejected.

- Overall verdict **ALL PASS**. 

## Honest boundaries

1. What is discovered is a hypergeometric period equivalence class (R-reduced class), not new physics; different charge representations may give the same period, this module honestly returns the class, not an invented unique charge.

2. Bounded enumeration depends on the total-degree bound dmax and component bound 2d; charges beyond the bound need a larger bound.

3. Two-parameter layering relies on axis slices fixing rows; general multi-positive rows are covered, but degenerate cases (axis slice itself a large equivalence class) increase pairing combinations.

4. Exact Fraction arithmetic throughout, zero floating point; noisy data must be exactified first.

## Reproduction

```bash
cd en && python3.11 gkz_inverse.py     # or cd zh
# evidence: results2/GKZ_INVERSE.json / .md
```
