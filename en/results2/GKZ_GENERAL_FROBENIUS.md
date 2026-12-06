# General Two-Parameter Engine: Frobenius Period Layer (general) + Yukawa Layer Boundary

## Conclusion of This Round (one sentence)

We advanced the two-parameter engine from the CFKMP K3-fibration-specific skeleton toward general special
geometry by a significant step: the **Frobenius period layer is now fully general** (input: arbitrary HKTY
two-parameter GKZ charges, allowing multiple positive components per charge), reproducing CFKMP term by term
exactly on X18. But promoting periods to **integer instanton numbers** additionally requires the intersection
tensor κ and the GKZ discriminant (fan/triangulation) as widened inputs — this is exactly the tensor meant by
"widen the input until the tensor is determined".

## Delivered (reproducible, verified)

### 1. `gkz_frobenius.py`: general Frobenius period engine

Input: two charge rows in the HKTY (4.2) convention (equal length, Σ=0, multiple positive components allowed).
For example X18: `-6,3,2,0,0,0,1;0,0,0,1,1,1,-3`.

Output (all Fraction, zero floating point, no family names / degree tables / instanton anchors):

- principal period `c(n1,n2) = Γ(1-<a0,n>)/Π_{i>0}Γ(1+<a_i,n>)` from charge columns `a_i=(l¹_i,l²_i)`;
- log periods `S_k = Σ c(n)·A_k(n)`, `A_k = -l^k_0 H(-<a0,n>) - Σ_{i>0} l^k_i H(<a_i,n>)`;
- mirror map `t_k = S_k/w0`.

Coverage: weighted hypersurfaces and CICYs (multiple positive components); no longer requires "exactly one
positive component per charge".

### 2. External anchor check: `verify_gkz_frobenius.py` (4/4 PASS)

X18 charges reproduce CFKMP/HKTY published periods term by term:

| quantity | key | expected | engine | PASS |
|---|---|---|---|---|
| w0 | (1,0) | 60 | 60 | ✓ |
| w0 | (3,1) | 24504480 | 24504480 | ✓ |
| S1 | (3,1) | 185835696 | 185835696 | ✓ |
| S2 | (3,1) | -73513440 | -73513440 | ✓ |

Truncation stability: N=4 and N=6 agree term by term at low orders.

## Why the Old Skeleton Gives Non-Integers After Changing Charges (root cause found)

The existing `gkz_two_param.py` uses the CFKMP T1..T4 combination for K111. Algebraic factorization shows its
numerator is

```
P = A1 + B1/d2 + (1/3 + d2·Δ1·w1·3/d2 related)·B1   (with w1 dependence)
K111 = [d2²(P+144·w1·Q)³ - D·Q³/(3(1-Δ2 w2))] / (D·w0²),  Q=B1
```

where the `w1` dependence in `P=A1+B1/d2+144·w1·B1` and the exponent `d2=3` in the discriminant
`D=(1+Δ1 w1)^d2-Δ2·Δ1^d2 w1^d2 w2` are both **K3-fibration fiber-degree specific structures**, not a general
κ-tensor contraction. Numerical verification:

| charges | d1,d2 | Δ1,Δ2 | all integers |
|---|---|---|---|
| X18 (6,-1,-2,-3);(3,-1,-1,-1) | 6,3 | 432,27 | ✓ |
| X8 (4,-1,-1,-1,-1);(2,-1,-1) | 4,2 | 256,4 | ✗ |
| bicubic-type (3,-1,-1,-1);(2,-1,-1) | 3,2 | 27,4 | ✗ |
| swapped order | 3,6 | 27,432 | ✗ |

Conclusion: the non-integers are not "non-integer instanton numbers" (topological counts must be integers);
rather these charges were fed into a K3-fibration Yukawa function form that does not belong to them, producing
junk that should be rejected rather than output.

## The Real Boundary of the General Yukawa Layer (next step)

general special geometry (HKTY (5.18)) gives:

```
K_{t̃i t̃j t̃k}(t̃) = (1/w0²) Σ_{l,m,n} (∂x_l/∂t̃_i)(∂x_m/∂t̃_j)(∂x_n/∂t̃_k) K_{x_l x_m x_n}(x)
```

where the constant term of the algebraic Yukawa `K_{x_l x_m x_n}` at large radius is exactly the intersection
tensor κ_{ijk}. To promote general Frobenius periods to integer instanton numbers, one must explicitly input:

1. **intersection tensor** κ_{111}, κ_{112}, κ_{122}, κ_{222} (4 integers) — fixes the classical normalization;
2. **GKZ discriminant / fan triangulation data** — fixes the pole structure of the algebraic Yukawa denominator;
3. from (1)(2) + Frobenius periods → full Yukawa tensor → mirror inversion → bivariate Möbius inversion → integers.

In the one-parameter case these three degenerate: `κ=degree`, `discriminant=1-zc⁻¹z`, `Jacobian=1+zΦ'`, all
already fully generally implemented in `gkz_native.py` (quintic 2875, bicubic 1053, etc. all integers).
In two parameters κ and the discriminant are no longer single functions of the charges and must be given by the
widened inputs above.

## Bilingual and DAG

- `zh/gkz_frobenius.py` / `en/gkz_frobenius.py`: code tokens 1537/1537 isomorphic, zero Chinese residue;
- `zh/verify_gkz_frobenius.py` / `en/verify_gkz_frobenius.py`: tokens 290/290 isomorphic;
- `unified_pipeline.py` (zh/en) DAG registers `gkz_frobenius.py` in S1 and `verify_gkz_frobenius.py` in S3,
  no orphan modules.


## Addendum: Measured obstacles in debugging the general Yukawa layer (honest record)

This round attempted to tensorize general Frobenius periods directly into a Yukawa coupling (without the CFKMP
skeleton): `K_abc = κ_abc · (J⁻¹)_a(J⁻¹)_b(J⁻¹)_c / (disc · w0²)`, with κ=(9,3,1,0) and the CFKMP discriminant.
Measured results:

- k direction (second Kähler modulus): `K(1,k)` matches the legacy path term by term (540, −1080, 2700,
  −17280, …);
- j direction (first Kähler modulus): `K(j,0)` matches at j=1 (540) but deviates for j≥2
  (K(2,0): CFKMP 4860 vs general −694980; K(3,0): 15120 vs −48273840);
- the d2-rescaling hypothesis `q2^cfkmp=(q2^g)^d2` was checked and does not hold.

We also tried constructing the prepotential from Frobenius ρ-derivatives
(`F=½(ω3/ω0 − t·ω2/ω0)+κ/6·t³`, HKTY (4.6)(4.7)); on the quintic anchor the mirror map z(q) is correct
(q−770q²+171525q³−…), but after triple differentiation a t·log residue remains and instanton terms cancel —
showing the prepotential's algebraic-Yukawa normalization (with (2πi)^k and intersection matching) is not yet
pinned down and cannot be guessed.

Conclusion: the general Yukawa layer cannot be finished by tweaking constants/powers; it requires rigorous
handling of (i) the Griffiths-Dwork normalization of the prepotential, (ii) the dual coordinate conventions
(CFKMP w1/w2 vs HKTY x1/x2 signs and d1/d2 scalings), and (iii) complete input of the intersection tensor κ
and discriminant poles. This is research-grade work; this round produces no unverified integer results, to
avoid presenting junk as instanton numbers.
