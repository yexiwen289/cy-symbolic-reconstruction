# The Period Group — Executable Theorem Report

This is the first object defined by this project together with its own proved theorems, rather than an application of formulas from the literature.

## Object

One-parameter CY period sequences form a group Π under pointwise multiplication; the canonical charge N(l)={e_v} (signed counts) is its coordinate.
A trivial pair (a,-a) does not change the canonical charge, hence is the 'zero element' mechanism of the group.

## Theorem verification

- **Theorem 1 identifiability**: 209 charges -> 83 periods -> 83 canonical charges, 0 contradictions. period <=> canonical charge bijective: **HOLD**.

- **Theorem 2 group structure**: closure/associativity/identity/inverse = True/True/True/True, mul<=>add 300/300: **HOLD**.

- **Theorem 3 explicit basis**: Π ≅ ⊕_(v≥2) ℤ, basis g_v=c(v,-1×v), generated 209/209: **HOLD**.

- **Theorem 4 Möbius inversion**: exactly recover charge from pole/zero multiplicities of R via Möbius inversion, 5/5 cases + full scan 209/209 hits: **HOLD**.

- **Theorem 5 identifiability boundary**: trivial pairs (a,-a) indistinguishable (same period): **HOLD**.

## Möbius inversion examples

- quintic [5, -1, -1, -1, -1, -1]: truth [[1, -5], [5, 1]] -> recovered [[1, -5], [5, 1]] (✓)
- multi_pos [3, 3, -2, -2, -1, -1]: truth [[1, -2], [2, -2], [3, 2]] -> recovered [[1, -2], [2, -2], [3, 2]] (✓)
- X18_1p [6, -1, -2, -3]: truth [[1, -1], [2, -1], [3, -1], [6, 1]] -> recovered [[1, -1], [2, -1], [3, -1], [6, 1]] (✓)
- with_trivial_pair [5, -1, -1, -1, -1, -1, 2, -2]: truth [[1, -5], [5, 1]] -> recovered [[1, -5], [5, 1]] (✓)
- sextic [6, -1, -1, -1, -1, -1, -1]: truth [[1, -6], [6, 1]] -> recovered [[1, -6], [6, 1]] (✓)

## Honest boundaries

- This is the structure of one-parameter CY principal periods; two-parameter group structure is not included in this version.
- Inversion needs exact period ratios (zero floating point); noisy data is out of scope.
- 'New' means the first systematic study of the object and theorems, not new physics; periods still come from the existing GKZ formula.

## Overall verdict **ALL PASS**.
