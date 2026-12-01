# Formal verification of the new route: machine-checkable proofs for coefficient-domain anchored solving

This directory records formal verification of the **new route (coefficient-domain anchored solving)**,
with academic-evidence standards matching the old route's `x18_symbolic_proof.py`. Core upgrade:
`sr_coefficient_solver.py` (mpmath numerical, integrality a numerical near-integer 1.7e-36) is
upgraded to `sr_exact_solver.py` (**pure Fraction exact**), yielding a constructive integrality
proof that eliminates the precision wall entirely.

## 1. Exact solver (`sr_exact_solver.py`)

| Item | Value |
|---|---|
| target | Fraction coefficients of `x18_exact.yukawa111(18)` (172 terms, all denominator 1) |
| Anchored matrix A | integer matrix, entries locked by the a³/(a/m)³ geometric structure |
| Solve | Fraction Gauss-Jordan elimination, zero float, zero dps parameter |
| Unknowns | 120 (`j+k<=15`) |
| Constructive integrality | **120/120 denominator 1** (not a numerical near-integer) |
| vs authority table | **92/92 `Fraction == int` exact equality** |
| vs Moebius inversion | item-wise exact equality, 0 mismatch |
| Runtime | ~22 s |

## 2. Formal verification suite (`sr_formal_verification.py`, 7/7 PASS)

| Level | Verification | Method | Result |
|---|---|---|---|
| L1 | A inverse = Moebius inversion matrix | sympy Rational, 21x21, A·M=M·A=I | PASS |
| L2 | Lambert geometric identity | sympy symbolic extraction of [q1^j q2^k], 21 rows | PASS, 0 mismatch |
| L3 | Anchored matrix invertible | Fraction exact: lower-triangular, diagonal j³, non-singular | PASS |
| L4 | Constructive integrality | Fraction solve, all denominators 1, zero float | PASS, 0/120 non-integer |
| L5 | Three-way exact equality | linear solve = Moebius = authority 92-table | PASS, 92/92 |
| L6 | Finite-field CRT consistency | independent solve A n=c (mod p) over 7 true primes, 147 comparisons | PASS, 0 mismatch |
| L7 | Target independence audit | source has no instanton/mobius dependency + runtime monkeypatch | PASS |

Reproduce: `python sr_exact_solver.py` and `python sr_formal_verification.py` (~90 s).

## 3. Academic significance

1. **A⁻¹ = Moebius matrix is symbolically proven** (L1), not a numerical coincidence —
   "solving the anchored linear system ≡ Moebius inversion" has rigorous algebraic backing.
2. **Integrality is constructive** (L4): Fraction denominators are identically 1, not mpmath's
   1.7e-36 near-integer. The precision wall is confirmed as a representation problem — switching
   to Fraction eliminates both the double 12-term failure and the 80-dps requirement.
3. **Three independent cross-checks** (L5): the linear solve from a pure-GKZ target, Moebius
   inversion, and the authority table agree exactly.
4. **Target independence proven at runtime** (L7): y111 still generates correctly after
   monkeypatching away the inversion function, confirming the target contains no instanton input.

## 4. Honest boundaries

- L1/L2 prove the solving mechanism is correct (equivalence and structural identity), not that
  the GKZ transcription is error-free.
- The exact route is mathematically equivalent to Moebius inversion, not a new physical formula;
  the contribution is methodological repositioning (replay → solver) plus a constructive integrality certificate.
- Still an inverter: y111 comes from GKZ data; geometry and method are known.
- Machine evidence: `SR_FORMAL_VERIFICATION.json`, `SR_COEFFICIENT_SOLVER.json`.
