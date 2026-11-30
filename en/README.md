# Composite-Basis Anchoring: Reconstructing Calabi–Yau Moduli Spaces from Picard–Fuchs Data

Paper: [Chinese](../zh/PAPER.md) · [English](PAPER.md) · [PDF ZH](../zh/PAPER_ZH.pdf) · [PDF EN](PAPER_EN.pdf)

**Language**: [中文版 README](../zh/README.md) · [English README](README.md) · [full bilingual index / 全仓库双语对照](../LANGUAGE.md)

> **One-sentence positioning**: the method is an **inversion machine, not a discovery machine** — given the PF/GKZ data of a known CY, it inevitably inverts to its known instanton numbers. Its value lies in: for orders not yet computed in the literature, a verifiable pipeline yields **new enumerations** (not new physics); and negative controls show that "high R² ≠ discovering physics".

## Core Method

| Pillar | Problem solved | Approach |
|---|---|---|
| **I. Composite-basis anchoring** | In the large-volume region `Li_k(Q)≈Q`, the features within a single instanton block are nearly collinear, with condition number `10⁶–10⁸`; free regression produces spurious coefficients of order `10⁴–10⁸` | Use **exact physical equations** to lock the coefficient ratios within a block, compressing multiple collinear features into a single composite basis; the only quantity left to regress is the integer GV number, turning an ill-conditioned continuous fit into a well-conditioned integer identification |
| **II. Formal power-series pipeline** | On X₁₈, the GKZ radius of convergence 432, complex branches, and high-precision cancellations make the numerical route fail | Move the entire chain GKZ → period → mirror map → Yukawa → Möbius inversion into `ℚ[[q₁,q₂]]`: exact rational arithmetic, with no radius of convergence, no branches, and no precision loss |

The anchoring equation is **not unique**: HAE / prepotential (target `e^(−K)`), Yukawa holomorphy + DVV (targets `C₁₁₁`, `C₁₁₂`) can each independently anchor the same set of integers. What matters is the mechanism of "locking collinear features with exact equations", not HAE itself.

## Main Results

1. **X₈(1,1,2,2,2) two-parameter geometric reconstruction**: data generated from the PF equations, Möbius inversion gives `n₀₁=4, n₁₀=n₁₁=640, n₂₀=10032, n₂₁=72224, n₃₀=288384` (consistent with the CFKMP table). A large-volume closed form of `e^(−K)` is given, containing cross polylogarithms and the `u_R ImLi₂ + u_I ReLi₂` axionic combination; the metric is anisotropic and the off-diagonal `g₁₂` is nonzero already classically. A KKLT-type potential scan yields stable AdS₄ vacua, with cross instantons raising the potential energy by about 3 orders of magnitude; no dS uplift within this truncation.

2. **92 new instanton numbers for X₁₈(1,1,1,6,9)**: literature tables stop at `j+k≤7` (CFKMP 1994; Huang–Klemm 2015 also stops at `d_E≤6`). Optimized formal power series push this to `j+k≤15`. CFKMP anchors match exactly in rational arithmetic; `n_{j,0}=540` continues through `j=15`; all 92 new numbers have Fraction denominator 1, independently cross-checked by 7-prime CRT. **Positioning: new enumeration, not new physics.** Magnitude-only rigorous upper bounds extend to `j+k≤25` (`x18_fast.py 25 --bounds`).

3. **Three-channel cross-locking**: CH1 (HAE), CH2 (DVV `C₁₁₁`), CH3 (DVV `C₁₁₂`) have condition numbers about `1.1–1.5`, integer deviations `10⁻¹¹–10⁻⁹`, and a maximum relative difference CH1↔CH2 of `1.36×10⁻⁹`. With locking removed (free radical), the condition number is `3.78×10¹⁶`, coefficients reach `2.85×10⁸`, and the resampling jump is `184%`. See `paper_images/fig6.png`.

4. **Negative report on relation search**: constant-coefficient linear recurrences, P-recursive / D-finite fingerprints, asymptotic exponential laws, and the symmetry `n_{j,k}=n_{k,j}` all fail; the only strictly valid "equation" is the Yukawa definition itself yielding the instanton numbers via Möbius inversion.

## Verification Protocol

`verify_levels.py` reproduces all eight verification levels with one command (~25 s); the evidence is in `results2/verification/`:

| Level | Content | Result |
|---|---|---|
| L0 | Algebra and truncation | PASS |
| L1 | Integrality: 66/66, all `Fraction` denominators equal to 1 | PASS |
| L2 | Literature anchors: all 9 hit | PASS |
| L3 | Out-of-sample: HAD error `1.5×10⁻¹¹`; free-radical extrapolation degrades by `4.2×10⁶×` | PASS |
| L4 | Single dynamical symmetry `n_{j,k}=n_{j,j−k}` (X₁₈ marked NOT_IMPLEMENTED) | PASS |
| L5 | Truncation scan N=8…14: monotone detections, zero low-order drift | PASS |
| L6 | Negative control: free radical has `R²≈1` yet `10⁷` spurious coefficients, decoy features, and a 75% jump | PASS |
| L7 | Overall cross-dimension consistency verdict | PASS |

**8/8 PASS**; among these, the only constructive integrality proof is `Fraction` denominator `==1` (zero floating point); the near-integrality of the anchoring channels is numerical evidence.

## Honest Boundaries

- Low-order ground truth comes from CFKMP 1994 and shares its origin with the forward computation; what it proves is "this pipeline = literature/forward computation", not the physical correctness of the literature values.
- No full formalization of the derivation in Coq/Lean; the `T₁–T₄` coefficients were transcribed from CFKMP and cross-checked with sympy.
- The monodromy symmetry of X₁₈ is not implemented; no fake PASS.
- The "92 new numbers" are a **new enumeration** in a gap in the literature; the gap was verified by literature review, not by an exhaustiveness proof.
- CH3 and CH2 are the same equation with different components; the genuinely independent cross-lock is CH1↔CH2.

## Reproduction

Environment: Python 3.11; dependencies `numpy / matplotlib / mpmath / sympy / reportlab / fonttools / cu2qu`.

```bash
cd en
python x18_formal.py          # mirror map inversion + Yukawa + low-order anchor self-check
python x18_discover.py 15     # push to j+k<=15, output 92 new numbers + denominator=1 proof
python x18_fast.py 15         # modular F_p + CRT independent path
python x18_fast.py 25 --bounds # rigorous magnitude upper bounds to j+k<=25
python x18_pade.py             # exact-Fraction Pade extrapolation to j+k=25
python x18_exact.py           # Fraction zero-floating-point integrality proof
python x18_symbolic_proof.py  # proofs of 10 symbolic identities
python verify_levels.py       # eight-level verification, ~25 s
python metric_reconstruct2.py # X₈ metric, curvature, monodromy
python flux_scan3.py          # KKLT vacuum scan
python equation_basis.py      # three-channel anchoring cross-lock + free-radical control
```

## File Guide

| Path | Content |
|---|---|
| `PAPER_ZH.md` / `PAPER_EN.md` | Paper main text (same content, different languages) |
| `equation_basis.py` | Pillar I: three anchoring channels, cross-locking, free-radical negative control |
| `x18_formal.py` / `x18_discover.py` / `x18_exact.py` / `x18_symbolic_proof.py` | Pillar II: formal power series, new instanton numbers, exact integrality, symbolic identities |
| `symbolic_geometry2.py` / `metric_reconstruct2.py` | HAE composite basis, metric, curvature, and symmetry of X₈ |
| `cy_periods.py` / `cy_periods2.py` | PF/Frobenius/mirror map/Yukawa for the one-parameter Quintic and two-parameter X₈ |
| `verify_levels.py` | Eight-level verification suite |
| `flux_*.py` / `finalize_flux.py` | flux potential and KKLT vacuum scan, validity checks |
| `results/REPORT.md` | One-parameter results report |
| `results2/PAPER.md` | Two-parameter JHEP draft |
| `results2/FLUX_RESULTS.md` | flux vacua and cross-instanton comparison |
| `results2/EQUATION_ANCHOR_REPORT.md` | Anchoring experiment report |
| `results2/x18_new_instantons.json` / `X18_RIGOR.md` | The 92 new numbers and rigor notes |
| `results2/X18_OPTIMIZATION_REPORT.md` | Engine optimization and the mathematical wall |
| `results2/X18_MAGNITUDE_BOUNDS.md` / `x18_bounds.json` | Rigorous magnitude upper bounds through `j+k≤25` |
| `results2/X18_PADE_EXTRAPOLATION.md` / `x18_pade.py` | Exact-Fraction Pade extrapolation to `j+k=25` |
| `results2/verification/` | Machine-verifiable evidence for the eight verification levels |
| `METHODOLOGY.md` / `DISCOVERY_JOURNEY.md` / `GENERALIZATION_BOUNDARY.md` / `NEW_PHYSICS_STRATEGY.md` | Methodology, discovery journey, generalization boundary, new-physics strategy memos |
