# Composite-Basis Anchoring: Reconstructing Calabi–Yau Moduli from Picard–Fuchs Data, New Instanton Numbers, and Verifiability Boundaries

*Methodology, results, and the boundaries of what is verified*

Human Scholar + AI Agent Collaboration · 2026-11-30

---

## Abstract

An inverter is not a discoverer: once the Picard–Fuchs/GKZ data of a known Calabi–Yau threefold are supplied, the mirror-symmetry chain deterministically returns its instanton numbers. We therefore reposition the work as **composite-basis anchoring** plus **new enumeration in literature-blank orders**. Two pillars are validated. (I) In the large-volume region the features inside one instanton block are nearly collinear (`cond ≈ 10⁶–10⁸`); locking them into a single composite basis using an exact physical equation turns ill-conditioned continuous regression into well-conditioned integer recognition. Three independent anchoring equations (HAE/prepotential, Yukawa holomorphy + DVV, and a free-basis control) are compared. (II) A fully formal power-series pipeline over ℚ converts the GKZ → periods → mirror map → Yukawa → Möbius chain into exact algebra. For `X₁₈(1,1,1,6,9)` we advance the instanton numbers from the literature boundary `j+k≤7` to **`j+k≤15`**, obtaining **92 new numbers** (`8≤j+k≤15`; 84 cross instantons plus the known `n_{j,0}=540` family). The integrality certificate is strict: zero-floating-point `Fraction` rerun gives 172/172 Yukawa coefficients and 120/120 instanton numbers with denominator exactly 1; an independent 7-prime modular CRT cross-check has 0 mismatches and a certified uniqueness modulus `10⁶⁴ > 2·10⁶¹·⁹³`. We further give rigorous magnitude upper bounds through `j+k≤42`, enabled by an exact Horner-composed, selectively parallel majorant engine (`x18_parallel.py`): two bit-identical optimizations that lower `compose` from `O(N⁶)` to `O(N⁵)` and split large products over 15 cores, together with exact-Fraction Padé extrapolations to `j+k=25`. The extrapolation shows that the majorant bound is ~50 orders too loose (`A=|n|/10^79.96≈10⁻⁵⁰`, not in `[1,10)`), that fixed-j Padé sequences converge, and that fixed-k sequences largely diverge. The optimization wall is an information-dependency and polynomial-exponent wall, not a floating-point wall. This is a **new enumeration, not new physics**.

> Keywords: Calabi–Yau moduli · Picard–Fuchs · composite-basis anchoring · formal power series · instanton numbers · Möbius inversion · modular CRT · Padé extrapolation · verifiability boundaries

---

# 1　The inverter ceiling

Special geometry determines the Kähler potential `K` from the holomorphic prepotential `F`, whose non-perturbative corrections are instanton expansions. The chain “known geometry → GKZ → Frobenius periods → Yukawa coefficients → Möbius inversion → instanton numbers” is lossless and deterministic: with complete input, an inverter necessarily returns the original answer. The only viable route to genuinely new numbers is to **change the problem**: choose a manifold whose low orders are anchored in the literature but whose higher orders are blank. We select `X₁₈(1,1,1,6,9)`; CFKMP II (1994) Table 7.1 stops at `j+k≤7`, and Huang–Klemm (2015) stops at `d_E≤6`. The scholar rule was “do not feed the answer”: literature tables are used only post hoc.

# 2　Two methodological pillars

## 2.1　Composite-basis anchoring

For one instanton block `(d₁,d₂)`, a free-feature library places `{Re Li₃(Q), Re Li₂(Q), Im Li₂(Q), Li₁(Q)}` in the regression target. Since `Li_k(Q)≈Q` as `Q→0`, the columns are nearly proportional; condition numbers reach `10⁶–10⁸` and sparse regression selects arbitrary columns, producing spurious coefficients of order `10⁴–10⁸`. This is representational redundancy, not noise.

The holomorphic anomaly equation fixes the exact coefficient ratios within each block. Define

$$\Phi_{d_1,d_2}=\frac{1}{2\pi^3}\mathrm{Re\,Li}_3(Q)+\frac{1}{\pi^2}\big(u_R\,\mathrm{Im\,Li}_2(Q)+u_I\,\mathrm{Re\,Li}_2(Q)\big),$$

with `Q=q₁^{d₁}q₂^{d₂}=e^{2πiu}`, `u=d₁t₁+d₂t₂`. The regression target becomes sparse recovery of **integers** `n_{d₁,d₂}` from the composite basis. Three anchoring equations were tested: CH1 HAE/prepotential, CH2/CH3 Yukawa holomorphy + DVV (`C₁₁₁`, `C₁₁₂`), and CH0 free basis. The two locked channels independently recover the same GV integers; the free control has condition number `3.8×10¹⁶` and a 184% coefficient jump under resampling. Cross-locking on six shared coefficients gives maximum relative difference `1.36×10⁻⁹`.

![Figure 6. Three anchored channels versus the free basis.](../paper_images/fig6.png) The X₈ reconstruction (`n₀₁=4`, `n₁₀=n₁₁=640`, `n₂₀=10032`, `n₂₁=72224`, `n₃₀=288384`) agrees with CFKMP Table 8.1; the large-volume `e^(−K)` contains cross polylogarithms and the axionic combination forced by special geometry. The KKLT application finds stable AdS₄ vacua and shows cross instantons raising the potential by ~3 orders of magnitude; this is a rediscovery of KKLT-type vacua, not new physics.

## 2.2　Fully formal power-series pipeline

Set `w_i=1/X_i`. The CFKMP periods are formal series in `Q[[w₁,w₂]]` with rational and harmonic-number coefficients. Mirror map:

$$q_1=-w_1\exp(S_1/\varpi_0),\qquad q_2=-w_2\exp(-3S_2/\varpi_0).$$

Fixed-point iteration inverts to `w(q)`. The Yukawa coupling contains fractional powers and `iπ`, but the identities `(18ψ)¹⁸=1/(w₁³w₂)`, `φ³=1/(27w₂)`, and `1/(\tilde φ³−1)=27·432³w₁³w₂/D` cancel them exactly. With `u=2πi`, the factors `i/π³` cancel into rational constants; the entire chain lives in ℚ. Two-dimensional Möbius inversion gives

$$n_{j,k}=\frac{1}{j^3}\sum_{m\mid\gcd(j,k)}\mu(m)\,c_{j/m,k/m},\qquad c_{a,b}=[q_1^a q_2^b](y_{111}-9).$$

This representation change eliminates convergence radii, complex branches, and precision loss; a conditional portability theorem (A1–A4) covers GKZ models with nonzero base-period constant, invertible mirror map, nonzero Yukawa denominator at the origin, and Lambert integer expansion.

# 3　Result I: 92 new instanton numbers of X₁₈

We use the exact-Fraction engine (`x18_exact.py`) with truncation `N=18`, i.e. `j+k≤15`. It returns 92 new numbers. CFKMP Table 7.1 anchors are reproduced by `Fraction == int`; `n_{j,0}=540` holds through `j=15`. Examples:

| (j,k) | n_{j,k} | (j,k) | n_{j,k} |
|---|---:|---|---:|
| (1,7) | −245,635,200 | (5,3) | −42,712,135,606,368 |
| (9,3) | 12,062,915,300,688,221,340,874,800 | (10,3) | 5,149,144,917,498,862,220,233,916,106 |
| (12,3) | 139,672,156,489,451,598,949,772,737,333,455 | (14,1) | 16,733,370,446,909,690,729,670 |

*Table 1. Selected new values; all 92 are in `results2/x18_new_instantons.json`.*

| Verification item | Result |
|---|---|
| CFKMP Table 7.1 cross anchors (21) | exact `Fraction == int` equality |
| `n_{j,0}=540` | j=1…15 |
| `y111` coefficients with denominator 1 | 172/172 |
| instanton numbers with denominator 1 | 120/120 |
| 7-prime CRT cross-check, `F_p → CRT` | 0 mismatches; `10⁶⁴ > 2·10⁶¹·⁹³` |
| single-core timing | exact engine 14.3 s at N=18; legacy mpmath dps=60/120 double run ~28 s already at dmax=12 |

*Table 2. Verification of the new numbers.*

**Positioning**: a new enumeration in a literature-blank region, not new physics. Of the 92 numbers, 84 are cross instantons and 8 are the known `n_{j,0}=540` family. Among the earlier 38 values at `8≤j+k≤11`, 0 were table anchors, 4 were the known family, and 34 had no external constraint.

# 4　Result II: engine optimization and the mathematical wall

| Path | Outcome |
|---|---|
| Sparse truncation | Already present; Newton `invp` reduces `O(N)` to `O(log N)` multiplications. Constant-factor gain only. |
| Modular arithmetic + CRT | `x18_fast.py`: F_p series, CRT reconstruction, integer majorant. ~3× constant gain; independent cross-check. Exponent unchanged. |
| Horner composition | `x18_parallel.py`: `compose(f,g1,g2)=sum_i g1^i*(sum_j c_ij g2^j)` lowers `compose` from `O(N⁶)` to `O(N⁵)`. Truncation is a ring homomorphism, so the result is coefficient-identical. |
| Selective parallel `mulp` | `x18_parallel.py`: 15-worker persistent process pool; products with `|f|·|g|≥30000` are split across cores. Majorant coefficients are nonnegative integers, so merge order is irrelevant. Bit-identical to the sequential engine. |
| P-recursive / holonomic recurrence | Not found. 10/10 constant-coefficient and 0/9 polynomial-coefficient candidates fail out of sample; new data do not change this. |
| Yukawa coefficient localization | No local residue shortcut. `w(q)` is a globally coupled triangular system; extracting `(a,b)` requires all lower-order coefficients. |

The truncated bidegree space has size `~N²/2` (172 terms at N=18). In the original engine a single sparse `compose` is `O(N⁶)`-class — each of the `O(N²)` terms of `f` triggers a full sparse product — and fixed-point mirror inversion repeats it `O(N)` times. Horner composition lowers `compose` to `O(N⁵)` and selective parallelism lowers the constant factor; both were verified bit-identical to the sequential majorant at `N=8,12,14,16` and with the parallel path forced on at `N=14` (0 mismatches), and all other algebra remains the original `x18_fast.py` code. A Newton mirror-map variant attempted here converged only linearly and was removed. The wall is therefore an **information-dependency wall plus polynomial-exponent wall**, not a floating-point or gcd-reduction wall: these two optimizations lower the exponent and the constant, but do not remove the underlying structural dependency. See `results2/X18_OPTIMIZATION_REPORT.md`.

# 5　Result III: rigorous magnitude bounds beyond the exact frontier

Dropping exact values but retaining a nonnegative integer majorant gives rigorous upper bounds through **`j+k≤42`** (875 entries, 182.93 s on 15 workers; machine evidence `results2/x18_bounds_parallel_N42.json`). An earlier sequential run with `x18_fast.py 25 --bounds` reached `j+k≤25` (297 entries, 61 s; `x18_bounds.json`). The majorant replaces each rational input by `ceil(|q|)`, each `1/n!` by `1`, and uses a geometric-series inverse (Newton's `2−fg` is not monotone and is disabled). Then

$$|n_{j,k}|\le\Big\lceil\frac{1}{j^3}\sum_{m\mid\gcd(j,k)}B_{j/m,k/m}\Big\rceil.$$

| `j+k` | max cross-term `log₁₀\|n\|` upper bound | rigorous lower bound |
|---:|---:|---|
| 16 | 50.314 | ≥1 (nonzeroness unproved) |
| 18 | 56.892 | ≥1 |
| 20 | 63.476 | ≥1 |
| 25 | 79.961 | ≥1 |
| 30 | 96.472 | ≥1 |
| 35 | 113.004 | ≥1 |
| 40 | 129.552 | ≥1 |
| 42 | 136.175 | ≥1 |

The argmax is always `(d−1,1)`; at `j+k=42` the peak is `(41,1)` with a 137-digit rigorous integer upper bound:

```
14978511778568064765859304579798084248613942669449064252838090218636372597203893876268108359201307199831713673702900839828847929207613723
```

Do not confuse this with the level-max including the trivial `k=0` family: at d=42 that is `log₁₀=137.182` (`n_{j,0}=540` exactly), whereas the meaningful cross-term max is `log₁₀=136.175`. At `N=35` the cross-term peak is `(34,1)` with `log₁₀=113.003` (level-max 114.068; `x18_bounds_parallel_N35.json`, 602 entries, 75.19 s). Extrapolating the `~N⁵` scaling with 15 cores, `N=50` would take ~7–10 min and `N=60` ~25–40 min; these are extrapolations, not measurements. Cross-term nonzeroness remains unproved, so the strict lower bound is still the trivial `|n|≥1`; the majorant is ~50 orders looser than the Padé estimate at d=25 and loose by about `10¹⁶` at N=18. These are rigorous upper bounds, not tight estimates. See `results2/X18_MAGNITUDE_BOUNDS.md`.

# 6　Result IV: Padé extrapolation to `j+k=25`

Using exact-Fraction data through `j+k≤18` (171 entries), we form the generating series of a fixed-j (or fixed-k) sequence and construct exact `[L/M]` Padé approximants. All linear systems and extrapolations are in Fraction; floating point is used only for the final `log₁₀`.

| point | `[L/M]` | `log₁₀\|n\|` | mantissa | one-step backtest rel. |
|---|---|---:|---:|---:|
| (1,24) | [10/7] | 28.6165 | 4.135 | 1.2×10⁻⁷ |
| (2,23) | [9/7] | 30.6924 | 4.925 | 1.0×10⁻⁷ |
| (3,22) | [9/6] | 32.5505 | 3.552 | 8.2×10⁻⁸ |
| (4,21) | [8/6] | 34.2393 | 1.735 | 3.6×10⁻⁷ |
| (5,20) | [7/5] | 35.7845 | 6.088 | 5.0×10⁻⁶ |
| (24,1) | [10/7] | 30.384 | 2.421 | 2.0×10⁻⁴ |

Fixed-j sequences converge across `M=3…7` (spread <0.08 in `log₁₀` for j=1); fixed-k sequences are stable only for k=1 and diverge for k≥2. The normalized coefficient `A=|n|/10^79.96≈10⁻⁵⁰` is **not** in `[1,10)`: the majorant upper bound is ~50 orders looser than the extrapolated magnitude. A tight asymptotic constant would require analytic singularity/saddle-point input, not a fitted majorant. See `results2/X18_PADE_EXTRAPOLATION.md`.

# 7　Verification protocol and negative reports

![Figure 1. Two-dimensional profiles of e^(−K), metric and scalar curvature.](../paper_images/fig1.png)

An eight-level protocol is maintained; L4 (X18 monodromy) remains explicitly `NOT_IMPLEMENTED` and is excluded from the pass numerator.

![Figure 2. Integrality-deviation histograms.](../paper_images/fig2.png)

![Figure 3. HAD-SR versus free-basis SR.](../paper_images/fig3.png)

![Figure 4. In-sample versus out-of-sample residuals.](../paper_images/fig4.png)

![Figure 5. Convergence scan.](../paper_images/fig5.png) Constructive integrality comes only from Fraction denominator==1; the anchored-channel integrality deviations of `10⁻⁹–10⁻¹¹` are numerical near-integrality. The relation search is a negative report: constant-coefficient recurrences, P-recursive fingerprints up to `r=3,d=3`, asymptotic exponential laws, and the symmetry `n_{j,k}=n_{k,j}` all fail out of sample. The only strictly valid “equation” is the Lambert/Möbius definition itself. Delivering a rigorous “no” under the expectation of a breakthrough is part of the result.

# 8　Honest boundaries and limitations

1. Engine semantics are not formalized in Coq/Lean; agreement of two implementations proves equivalence, not fidelity to CFKMP.
2. Low-order anchoring assumes the correctness of CFKMP 1994; “literature blank” is retrieval-based, not exhaustive.
3. X₁₈ monodromy symmetry is not implemented, marked `NOT_IMPLEMENTED`, not a fabricated PASS.
4. Anchored-channel integrality is numerical; the only constructive proof is the Fraction denominator==1 of §3.
5. Padé extrapolation is numerical evidence, not a proof; strict lower bounds for cross terms remain trivial. The Horner/parallel extension is bit-identical to the original majorant, but the majorant itself is only a rigorous *upper* bound: it stays ~50 orders looser than the Padé estimates at d=25, and cross-term nonzeroness (hence any nontrivial lower bound) remains unproved.
6. This work delivers a new enumeration, not new physics.

# 9　Conclusion

The value is not “new physics” but rigorously validated new numbers plus a reproducible, boundary-aware methodology. Composite-basis anchoring turns ill-conditioned regression into integer recognition; the formal power-series representation change turns a divergent numerical problem into exact algebra; modular CRT provides an independent cross-check; Horner composition and selective parallelism extend the rigorous majorant frontier from `j+k≤25` to `j+k≤42` without changing a single coefficient; majorant bounds and Padé extrapolation delimit what can be said beyond the exact frontier. Every “not achieved” is written down. In one sentence: the method is an inverter, not a discovery machine; yet where the literature has not finished computing, an honest inverter can still produce genuinely new numbers.

# Appendix A　Reproduction guide

```bash
cd verification/en
python x18_discover.py 15        # 92 new numbers + Fraction denominator=1 proof
python x18_fast.py 15            # modular F_p + CRT independent path
python x18_fast.py 25 --bounds   # sequential majorant bounds (earlier j+k<=25 milestone)
python x18_parallel.py 42 --json  # parallel majorant bounds to j+k<=42
python x18_pade.py               # exact-Fraction Padé extrapolation
python verify_levels.py          # eight-level verification protocol
python equation_basis.py         # three-channel cross-lock + free control
```

Machine evidence: `results2/x18_new_instantons.json`, `x18_fast_results.json`, `x18_bounds.json`, `results2/x18_bounds_parallel_N35.json`, `results2/x18_bounds_parallel_N42.json`, `x18_pade_report.json`, `x18_pade_estimates.json`, and the X18 reports in `results2/`.

---

> This paper was written through human-scholar + AI-agent collaboration; all facts and numbers were cross-checked against the deliverables. Chinese and English editions are identical in content and differ only in language.
