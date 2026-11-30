# Composite-Basis Anchoring: Reconstructing Calabi–Yau Moduli from Picard–Fuchs Data

Paper: [Chinese](../zh/PAPER.md) · [English](PAPER.md) · [PDF ZH](../zh/PAPER_ZH.pdf) · [PDF EN](PAPER_EN.pdf)

**Language**: [中文版 README](../zh/README.md) · [English README](README.md) · [bilingual index](../LANGUAGE.md)

> **Positioning**: this is an **inversion machine, not a discovery machine**. Given complete PF/GKZ data of a known CY, the chain deterministically returns its instanton numbers. The contribution is a verifiable **new enumeration** in literature-blank orders, strict integrality certificates, and honest boundaries — not new physics.

## Two pillars

| Pillar | Problem solved | Approach |
|---|---|---|
| **I. Composite-basis anchoring** | In the large-volume region `Li_k(Q)≈Q`, features inside one instanton block are nearly collinear (`cond 10⁶–10⁸`); free regression produces spurious `10⁴–10⁸` coefficients | Lock exact physical equations (HAE, Yukawa holomorphy + DVV) into one composite basis per block; regress only the integer GV number |
| **II. Formal power-series pipeline** | On X₁₈, convergence radius 432, complex branches, and high-precision cancellations break numerical summation | Move GKZ → periods → mirror map → Yukawa → Möbius into `ℚ[[q₁,q₂]]`: exact rational arithmetic, no radius/branches/precision loss |

The anchoring equation is not unique: CH1 (HAE/`e^(−K)`), CH2/CH3 (DVV/`C₁₁₁`,`C₁₁₂`) independently recover the same integers; CH0 free basis has `cond 3.8×10¹⁶` and a 184% resampling jump.

## Main results

1. **X₈ reconstruction**: `n₀₁=4`, `n₁₀=n₁₁=640`, `n₂₀=10032`, `n₂₁=72224`, `n₃₀=288384`, agreeing with CFKMP Table 8.1. `e^(−K)` contains cross polylogarithms and the special-geometry axionic combination. A KKLT scan finds stable AdS₄ vacua; cross instantons raise the potential by ~3 orders of magnitude.

2. **92 new X₁₈ instanton numbers**: `j+k≤15` (N=18), literature stops at `j+k≤7`. 84 cross instantons + 8 known `n_{j,0}=540`. Exact-Fraction proof: `y111` 172/172 and `n` 120/120 denominators equal 1; 21 CFKMP anchors exact; 7-prime CRT cross-check has 0 mismatches (`10⁶⁴ > 2·10⁶¹·⁹³`). Exact engine 14.3 s; legacy mpmath dps=60/120 double run already ~28 s at dmax=12.

3. **Optimization and wall**: sparse truncation + Newton `invp`; F_p/CRT gives ~3× constant speedup; P-recursive recurrence not found (0/9 out-of-sample); no local Yukawa coefficient extraction. The wall is information-dependency + polynomial-exponent, not floating point.

4. **Rigorous magnitude bounds**: nonnegative integer majorant reaches `j+k≤25` (297 entries, 61 s). Cross-term max `log₁₀` upper bounds: d=16 → 50.31, d=18 → 56.89, d=20 → 63.48, d=25 → 79.96. Strict lower bound for cross terms is only trivial `≥1`; `k=0` is exactly 540.

5. **Padé extrapolation**: exact-Fraction `[L/M]` Padé on data through `j+k≤18` (171 entries). Fixed-j sequences converge: `(1,24) log₁₀=28.6165` (mantissa 4.135, backtest 1.2e−7), `(2,23) 30.6924`, `(3,22) 32.5505`, `(4,21) 34.2393`, `(5,20) 35.7845`. Fixed-k only k=1 is stable (`(24,1)≈30.384`), k≥2 diverges. `A=|n|/10^79.96≈10⁻⁵⁰`, **not** in `[1,10)`: the majorant bound is ~50 orders too loose.

6. **Negative reports**: no P-recursive recurrence, no asymptotic law with out-of-sample power; the only valid “equation” is the Lambert/Möbius definition.

## Verification

`verify_levels.py` reproduces eight levels (~25 s); evidence in `results2/verification/`. L4 X18 monodromy is explicitly `NOT_IMPLEMENTED` and excluded from the pass numerator. Constructive integrality comes only from `Fraction` denominator == 1; anchored-channel near-integrality is numerical.

## Honest boundaries

- Low-order anchors come from CFKMP 1994; “literature blank” is retrieval-based, not exhaustive.
- Engine semantics are not fully formalized in Coq/Lean; two implementations prove equivalence, not source fidelity.
- X₁₈ monodromy symmetry is not implemented; no fabricated PASS.
- Padé extrapolation is numerical evidence, not proof; strict cross-term lower bounds remain trivial.
- New enumeration, not new physics.

## Reproduction

```bash
cd en
python x18_discover.py 15         # 92 new numbers + Fraction denominator=1 proof
python x18_fast.py 15             # modular F_p + CRT independent path
python x18_fast.py 25 --bounds    # rigorous magnitude upper bounds
python x18_pade.py                # exact-Fraction Padé extrapolation
python x18_exact.py               # zero-floating-point integrality proof
python verify_levels.py           # eight-level verification
python equation_basis.py          # three-channel cross-lock + free control
```

## File guide

| Path | Content |
|---|---|
| `PAPER.md` | Main paper (English); `../zh/PAPER.md` Chinese edition |
| `equation_basis.py` | Pillar I: anchoring cross-lock and free control |
| `x18_formal.py`, `x18_exact.py`, `x18_fast.py`, `x18_discover.py`, `x18_pade.py` | Pillar II: formal series, exact proof, modular CRT, bounds, Padé |
| `verify_levels.py` | Eight-level verification suite |
| `results2/x18_new_instantons.json` | 92 new numbers + denominator-1 certificate |
| `results2/X18_OPTIMIZATION_REPORT.md` | Optimization paths and mathematical wall |
| `results2/X18_MAGNITUDE_BOUNDS.md`, `x18_bounds.json` | Rigorous upper bounds through j+k≤25 |
| `results2/X18_PADE_EXTRAPOLATION.md`, `x18_pade_*.json` | Padé estimates and convergence evidence |
| `results2/verification/` | Machine evidence for eight levels |
