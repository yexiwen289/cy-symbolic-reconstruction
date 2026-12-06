# General Two-Parameter Instanton Engine: Admissible Charges Are All Integral, Term-by-Term Match to HKTY Independent Anchors

## One-sentence conclusion

We promote the two-parameter instanton engine into a **general entry point**: input any two-parameter GKZ charges, decide purely from charges whether it lies in the well-formed CY class covered by the skeleton; admissible charges output **all-integer** instanton numbers, inadmissible charges are **explicitly rejected** rather than emitting junk. X18 matches the published independent anchors of HKTY (1993) Appendix B **term-by-term Fraction-exactly (15/15)**.

## Core mathematics (all charge-derived, zero family table, zero anchors)

### 1. Skeleton (gkz_two_param.py, previous commit)

The Yukawa tensor C111 of the two-parameter K3-fibration is given by the CFKMP skeleton, with all constants derived from charges:

- `d1 = sum_pos(l1)`, `d2 = sum_pos(l2)`;
- `Δ1 = zc_inv(l1)`, `Δ2 = zc_inv(l2)` (discriminant-point inverses, purely charge-derived);
- discriminant `D = (1+Δ1·w1)^d2 − Δ2·Δ1^d2·w1^d2·w2`;
- periods `w1,w2` via mirror-map inversion; Jacobian `A1=∂log w1/∂log q1`, `B1=∂log w2/∂log q1`;
- Yukawa = (T1+T2+T3+T4)/varpi0(q)², then bivariate Möbius inversion `n_{j,k}=j⁻³Σ_{m|gcd}μ(m)y_{j/m,k/m}`.

### 2. Admissibility criterion (new contribution of general_two_param)

Topological instanton counts must be integers. If a charge yields a non-integer, the only correct interpretation is: **the charge does not belong to the well-formed CY class described by the skeleton**. Criterion (purely charge-derived):

| Criterion | Meaning | Rejected charge example |
|---|---|---|
| l2 is K3-fiber type `(d2,−1,…,−1)` | ensures the discriminant functional form | — |
| **d2 = 3** | skeleton derived and verified strictly for d2=3 | X8(2,2,2,1,1) with d2=2 |
| Δ1 = zc_inv(l1) is an integer | necessary for a well-formed weighted hypersurface | l1=(5,−1,−1,−3), Δ1=3125/27 |
| charge primitive (gcd=1) | exclude Mori-cone multiple covers | l1=(6,−2,−2,−2) |

Classes with d2≠3 (e.g. d2=2 X8) need a different Yukawa combination structure: a controlled experiment changing the discriminant exponent 3→d2 still gave non-integers, showing the T1..T4 coefficient structure also depends on d2 and must be re-derived from CFKMP for d2=2 — research-grade follow-up. The current engine **explicitly rejects** them rather than emitting junk.

### 3. Coordinate convention (explains the earlier "j≥2 deviation")

Engine instantons `n(j,k)` use (j,k) as degrees of the **Mori basis** q1,q2. The HKTY paper uses the **integral cohomology basis** t̃ with `m=[[1,1],[0,−3]]`:

```
t1 = t̃1 + t̃2,  t2 = −3 t̃2   =>   q1 = Q1·Q2,  q2 = Q2^(−3)
q1^j q2^k = Q1^j Q2^(j−3k)   =>   HKTY label (p,q) = (j, j−3k)
```

The earlier "general formula j≥2 deviation" was rooted in mixing these two coordinate systems, not a formula error.

## Verification results (verify_all, bilingual ALL PASS)

### HKTY Appendix B X18 independent anchors: 15/15 term-by-term exact match

| HKTY (p,q) | Expected | Engine | OK |
|---|---|---|---|
| (1,1) | 540 | 540 | ✓ |
| (2,2) | 540 | 540 | ✓ |
| (1,−2) | −1080 | −1080 | ✓ |
| (2,−1) | 143370 | 143370 | ✓ |
| (3,0) | 204071184 | 204071184 | ✓ |
| (3,−3) | 74810520 | 74810520 | ✓ |
| (1,−8) | −17280 | −17280 | ✓ |
| (4,1) | 21772947555 | 21772947555 | ✓ |
| … (15 terms total) | | | all ✓ |

(Pure-fiber terms with p=0 such as (0,−3) are outside the engine d1≥1 scan range, marked OUT_OF_RANGE not DIFF.)

### Admissible families all integral

| Family | Charge l1 | Δ1 | n(1,0) | n(1,1) | all integral |
|---|---|---|---|---|---|
| X18 | (6,−1,−2,−3) | 432 | 540 | −1080 | ✓ |
| X12 slice | (4,−2,−1,−1) | 64 | 108 | −216 | ✓ |
| cubic | (3,−1,−1,−1) | 27 | 54 | −108 | ✓ |
| X18 permuted | (6,−3,−2,−1) | 432 | 540 | −1080 | ✓ |

### Inadmissible charges explicitly rejected

d2=2, non-integer Δ1, and non-primitive charges are all rejected by the criterion, no junk output.

## Deliverables

- `gkz_general_two_param.py` (zh/en, code token 1536/1536 isomorphic): general entry, admissibility criterion, HKTY coordinate transform, verify_all.
- Bilingual `verify_all` runs both ALL PASS.

## Honest boundaries

1. The current skeleton strictly covers the **d2=3 K3-fibration class**; d2=2 and other fiber degrees require re-deriving the Yukawa combination structure per CFKMP — research-grade follow-up.
2. X12(6,3,1,1,1) is actually three-modulus (K⁰=18J³+9E₁³+9E₂³); its Appendix B table is a two-modulus slice of the three-modulus model with a factor-2 normalization difference, so it is not used as a two-parameter independent anchor.
3. The engine does not claim "all two-parameter charges are integral" — that is mathematically false; the correct assertion is "admissible charges are all integral, inadmissible charges are rejected".
