# The Scope of the Dependency-Free GKZ Engine: What Generalizes and What Does Not

## Bottom line

After decisive experiments, "broaden the engine to any moduli space" splits cleanly in two:

1. **One-parameter: truly universal, zero extra input.** A single Yukawa formula covers BOTH weighted hypersurfaces AND complete intersections (CICYs). Input is one charge vector; output is entirely integral instanton numbers matching literature.
2. **Two-parameter: the CFKMP skeleton is specific to the K3-fibration geometric class**, not a universal function of the charge. Non-integers after changing charges are NOT "non-integer instanton numbers" (instantons are topological counts, necessarily integral — a theorem); they are junk from applying the wrong Yukawa function skeleton, and the correct behaviour is to reject.

Key lesson: last round's characterization of "non-integer after changing charge" as "integrality self-filter / honest boundary" was a conceptual error. Instanton numbers are always integers; non-integers can only come from an inapplicable formula or insufficient input.

## I. The truly universal part (one-parameter)

Universal Yukawa formula (all derived from charge l, no family table, no intersection numbers, no geometry-class input):

```
κ = Π_{l_j>0} l_j / Π_{l_j<0} (-l_j)          (classical intersection)
z_c⁻¹ = Π_{l_j>0} l_j^l_j / Π_{l_j<0} (-l_j)^{-l_j}
K(z) = κ / [(1 − z_c⁻¹ z) · ϖ₀(z)² · (1 + z Φ′(z))³]
n_d = d⁻³ Σ_{m|d} μ(m) · K_{d/m}(q)            (Möbius inversion)
```

After relaxing `validate` to allow multiple positive components, two one-parameter geometry classes share the same formula:

| Geometry | Charge form | Example |
|---|---|---|
| Weighted hypersurface Pⁿ(w)[d] | `(d, −w₁, …, −w_k)` exactly one positive | quintic `(5,−1×5)` |
| Complete intersection CICY Pⁿ[ℓ₁,…,ℓᵣ] | `(ℓ₁,…,ℓᵣ,−1,…,−1)` multiple positives | bicubic `(3,3,−1×6)` |

### Measured: all 9 charges integral and matching literature

| Family | Charge | n₁ | n₂ | n₃ |
|---|---|---|---|---|
| quintic (5) | (5,−1×5) | 2875 | 609250 | 317206375 |
| sextic (2,4) | (2,4,−1×6) | 1280 | 92288 | — |
| bicubic (3,3) | (3,3,−1×6) | 1053 | 52812 | 6424326 |
| CI(2,2,3) | (2,2,3,−1×7) | 720 | 22428 | — |
| tetraquadric (2,2,2,2) | (2,2,2,2,−1×8) | 512 | 9728 | — |
| P⁴(1,1,1,1,2)[6] | (6,−1,−1,−1,−1,−2) | 7884 | 6028452 | — |
| P⁴(1,1,1,1,4)[8] | (8,−1,−1,−1,−1,−4) | 29504 | 128834912 | — |
| P⁴(1,1,1,2,5)[10] | (10,−1,−1,−1,−2,−5) | 231200 | — | — |

The first five are the CICY multidegrees of NumberDB T689, the last four weighted hypersurfaces; all have denominator 1 and self-consistent PF recurrence. bicubic n₁=1053 and tetraquadric n₁=512 are standard literature values.

**This is the real generalization — "input is the charge, zero family table, zero intersection-number input"**: the engine is never told whether it is quintic or bicubic; it only reads the integer charge.

## II. The honest two-parameter boundary

The two-parameter Yukawa of X18 = P⁴(1,1,1,6,9)[18] uses the CFKMP T1–T4 combination:

```
phat = B1/d₂ + A1,   Q = B1,
D = (1 + Δ₁ w₁)^d₂ − Δ₂ Δ₁^d₂ w₁^d₂ w₂,
T1 = κ₁₁₁ phat³/D,  T2 = κ₁₁₁ Δ₁ w₁ phat² Q/D,
T3 = κ₁₁₂ Δ₁² w₁² phat Q²/D,
T4 = (κ₁₂₂/d₂)[Δ₁^d₂ w₁^d₂/D − 1/(1 − Δ₂ w₂)] Q³,
C₁₁₁ = (T1+T2+T3+T4) / ϖ₀(q)²
```

For X18 charges `l1=(6,−1,−2,−3), l2=(3,−1,−1,−1)` (Δ₁=432, Δ₂=27, d₁=6, d₂=3) it equals legacy `x18_exact.yukawa111` term by term:

- 37 Yukawa coefficients equal termwise (Fraction)
- 21 instanton numbers equal termwise (n₁₁=−1080, n₂₁=143370, …)
- 15 legacy baseline artifacts, 0 mismatches

### Why changing charges cannot simply work

Decisive experiments (change `l2=(4,−1,−1,−2)` etc.):

- Low-order instantons (j+k≤4) stay integral (n₁₀=960, n₁₁=−5760, n₂₀=52800)
- Higher order (n₅₀, n₃₃) become non-integer
- **Scanning intersection numbers κ₁₁₁,κ₁₁₂,κ₁₂₂ over all integral combinations cannot rescue integrality** → the cause is not missing intersection numbers but the T1–T4 function skeleton (discriminant factor structure, phat/Q combination) being K3-fibration specific
- Raising the Yukawa truncation order (extra 3→13) leaves non-integers unchanged → not a truncation artefact

So the two-parameter skeleton is not a universal function of the charge. Truly supporting arbitrary two-parameter CYs requires general special geometry (full Frobenius period basis + intersection form Σ + monodromy) — a larger undertaking that cannot be faked with one template.

## III. Engineering status

- `gkz_native.py`: `validate` supports multiple positive components; 9 charge anchors all PASS in `verify_gkz_native.py`
- `gkz_two_param.py` + `verify_gkz_two_param.py`: X18 termwise legacy reproduction, promoted from temporary to formal modules
- `unified_pipeline.py`: 63 modules all registered, no DAG orphans
- `--gkz` with multi-positive charge: `GKZ_PIPELINE_BICUBIC/` all 10 stages PASS, 7/7 verification, n₁=1053
- Bilingual zh/en artifact directories each 12 files symmetric; 5 changed modules code-token isomorphic
- Backward compatible: quintic legacy path n₁=2875 unchanged, X18 legacy path `--moduli X18` unchanged
