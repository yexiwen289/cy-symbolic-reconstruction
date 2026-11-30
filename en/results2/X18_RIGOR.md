# Rigor report on the X18 instanton-number pipeline

## 0. Summary

| Layer | Method | Nature | Result |
|---|---|---|---|
| Legacy | mpmath dps 60/120 convergence + near-integrality | Numerical evidence | PASS, not a proof |
| Strict layer 1 | sympy exact symbolic identities | Machine-checkable algebra | 10/10 proved |
| Strict layer 2 | zero-floating-point `Fraction` rerun | Constructive integrality proof | 172/172 + 120/120 denominator = 1 |
| Cross-check | modular F_p + 7-prime CRT vs exact | Independent implementation | 0 mismatches, certified modulus |

## 1. What is proved

1. The fractional-power and `iπ` cancellations of CFKMP (7.2) are exact rational identities; `T1..T4` reduce to rational scalars.
2. The whole Yukawa expansion lies in ℚ; the mirror inversion and Möbius inversion are exact algebraic operations.
3. Every delivered instanton number has `Fraction` denominator exactly 1. This is constructive: no rounding is involved.
4. CFKMP Table 7.1 anchors match exactly; `n_{j,0}=540` holds through j=15.

## 2. What is not proved

- Engine semantics are not formalized in Coq/Lean; two implementations prove equivalence, not source fidelity.
- Low-order anchoring assumes CFKMP 1994 is correct.
- “Literature blank” is retrieval-based, not exhaustive.
- X18 monodromy symmetry is `NOT_IMPLEMENTED`, not a PASS.
- Padé extrapolation to j+k=25 is numerical evidence, not a proof; strict cross-term lower bounds remain trivial.

## 3. Rigorous statement

Under the premise that the engine formulas are faithful to CFKMP, the 92 new instanton numbers at $8\le j+k\le15$ are machine-checkably proved exact integers, and two independent implementations agree coefficient by coefficient.

Evidence: `x18_new_instantons.json`, `x18_fast_results.json`, `x18_symbolic_proof.py`, `x18_exact.py`.
