# Project Handoff — Symbolic Reconstruction of Calabi–Yau Moduli

> **Update (2026-11-30)**: X18 result extended from 38 to **92 new instanton numbers** (`8≤j+k≤15`); exact-Fraction proof + 7-prime CRT; rigorous magnitude bounds through `j+k≤25`. See `results2/X18_OPTIMIZATION_REPORT.md`.

> For the incoming agent: this document is self-contained. No prior conversation history is needed. Treat this entire document as your starting context.

---

## 1. One-sentence overview

The user asked for symbolic reconstruction of the Kähler potential and metric of Calabi–Yau threefolds from Picard–Fuchs (PF) data, with the ultimate goal of **discovering new instanton numbers**. Four phases have been completed with a full set of code and reports. A critical review produced the pivotal conclusion: **the current method is an inverter, not a discoverer; producing new numbers requires switching to a manifold whose literature tables are unfinished**. We therefore pivoted to $X_{18}(1,1,1,6,9)$ and **successfully produced 38 new instanton numbers in a literature-blank region ($8\le j+k\le11$)** (see §8), with all four validation checks passing.

## 2. Completed work (all under `/workspace`)

| Phase | Content | Key result |
|---|---|---|
| One-parameter | Quintic PF/Frobenius/mirror map/Yukawa; symbolic reconstruction of $e^{-K}$, $g_{t\bar t}$ | Rediscovered $n_1=2875,\dots$; integers recovered on the HAE basis |
| Two-parameter | $X_8(1,1,2,2,2)$: 2D PF / 2D Möbius inversion / cross polylogarithms | Rediscovered $n_{1,1}=640,\ n_{2,1}=72224,\dots$; JHEP draft `results2/PAPER.md` |
| Three-parameter | Attempt to fill gaps with new cross instanton numbers | **Failed; honestly reported no new numbers** |
| Flux | KKLT flux-vacuum scan using the two-parameter result | Stable AdS₄ vacua; measurable cross-instanton $\Delta V$ ($10^{-13}\to10^{-10}$) |

**Core methodological innovation (in essence)**: symbolic regression driven by the HAE (holomorphic anomaly equation) structural prior — hard-code the exact intra-block coefficient ratio $1/(2\pi^3):1/\pi^2$ as the composite basis $\Phi_{d_1,d_2}$, reducing an ill-conditioned collinear continuous fit to integer recognition. Validation relies on: integrality (error $10^{-8}$), negative control (free basis produces $10^8$ spurious coefficients), out-of-sample extrapolation, and monodromy symmetry.

## 3. The decisive cognitive pivot (understand this first to avoid repeating the mistake)

The user proposed an information-conservation argument, which was fully accepted:

> Instanton numbers and PF data are linked by a **deterministic bijection** (with the classical term known, the $q$-expansion coefficients of the Yukawa coupling are obtained from instanton numbers by Möbius transformation, and the inversion is reversible). All data are generated from the period system of the same known geometry → the output necessarily equals the input. Quintic and $X_8$ are "open-book exams" (closed forms and higher-order tables have existed since 1994); convergence to the known expressions is a mathematical certainty, not a method failure.

**One-sentence positioning: this is an inverter, not a discoverer.** The three-parameter attempt used the CICY of HKTY94 §5(v), namely $(3,1;0,2;0,2)$ in $\mathbb P^3\times\mathbb P^1\times\mathbb P^1$, whose literature table only reaches $d_1+d_2+d_3\le6$ — the low-order numbers were already public. It was another open-book exam, regardless of the number of parameters.

## 4. Way forward (core; focus of the handoff)

### 4.1 The only viable direction: switch to a manifold whose literature is unfinished

Path A (most realistic): the geometry is known (PF system in the literature), but the cross instanton numbers are only tabulated to low order → push $d$ further with the existing pipeline = new numbers.
Path B: the same manifold is only computed to $d\le7$ in the literature; push to $d=10,20$ = extrapolative discovery.
Common requirement: **low orders must match the literature exactly (the only anchor); only high orders are new**.

### 4.2 Preferred target (literature checked, solid evidence): $X_{18}(1,1,1,6,9)$ — CFKMP II

- Literature: hep-th/9403187 (Candelas–Font–Katz–Morrison 1994), two parameters, with PF system, mirror map, and $Sp(6,\mathbb Z)$ monodromy all available.
- **Knowledge boundary**: Table 7.1 (genus-0) and 7.2 (genus-1) only reach $j+k\le7$. The PDF was downloaded and checked line by line; a recent literature search found no higher-order table → **$j+k\ge8$ is a blank region, unadvanced for 30 years**.
- **Perfect low-order anchor**: $n_{j0}=540$ for all $j$ ($SL(2,\mathbb Z)$ symmetry); negative instanton numbers (−17064, −574560, …) confirm genuine enumerative geometry; the full table is extracted in the derivation in `NEW_PHYSICS_STRATEGY.md`.
- **Pipeline adaptation**: the two-parameter HAE framework in `cy_periods2.py` transfers directly; replace the PF coefficients and the classical Yukawa term ($y^0=(9,3,1,0)$ at $q_2=0$; rederive the full tensor from the source paper).

### 4.3 Secondary targets

- **Three-modulus CICY** (HKTY94 §5v): $d_1+d_2+d_3\ge7$ entirely blank, with $d_2\leftrightarrow d_3$ symmetry; risk is combinatorial explosion plus precision (the previous failure point). Attack only after Path A succeeds.
- **bicubic** $\mathbb P^2\times\mathbb P^2[3,3]$: two parameters, strong symmetry; check the blank region first.

### 4.4 Three hard constraints against "fake discovery" (execution checklist)

1. **Digit-by-digit low-order continuity**: $j+k\le7$ must match CFKMP II Table 7.1 to order $10^{-8}$; any mismatch invalidates all higher orders.
2. **Precision convergence test**: double dps (200→400) and check stability of $j+k\ge8$. High-order Möbius inversion is extremely phase-sensitive; this is the engineering bottleneck.
3. **Symmetry + integrality double sieve**: continued $n_{j0}=540$, $SL(2,\mathbb Z)$ constraints, and integrality must hold simultaneously.

### 4.5 Positioning statement (mandatory in the paper)

Matching literature at low order = validation; going beyond the literature at high order = **new enumeration, not a new physical principle**. This framing is the most defensible — "anchor + extrapolate" is more solid than "discover from scratch", and maps directly onto the four gates in the methodology paper §6.2. The user strongly rejects fabrication and rediscovery presented as new physics. Be honest.

## 5. Code and file map

- One-parameter: `cy_periods.py`, `symbolic_geometry.py`, `metric_reconstruct.py` → `results/REPORT.md`
- Two-parameter: `cy_periods2.py`, `symbolic_geometry2.py`, `metric_reconstruct2.py` → `results2/PAPER.md`
- Flux: `flux_final.py`, `flux_scan3.py`, `finalize_flux.py` → `results2/FLUX_RESULTS.md`, `flux_vacua.json`
- Methodology draft: `METHODOLOGY.md` (full text, including §3 HAE principle and §6 honesty criteria)
- Strategy memo: `NEW_PHYSICS_STRATEGY.md` (with candidate-check evidence)
- **GitHub status**: all 40 files were committed (commit `724f654`, branch `master`, clean tree) but not yet pushed (connector unauthorized). The full zip was packaged as `cy-symbolic-reconstruction.zip`; the user chose to push locally.

## 6. User preferences (important)

- Extreme emphasis on **honesty**: no fabricated data, no rediscovery presented as new physics. Report failures as failures.
- **Check the literature before acting**; no candidates invented from memory.
- Prefers direct conclusions + tables + explicit next steps; no long buildup.
- Communicates in Chinese.

## 7. Suggested opening line for the incoming agent

> "I have read the handoff document. The current method is an inverter; we must switch to $X_{18}(1,1,1,6,9)$, the two-parameter manifold whose literature only reaches $j+k\le7$." — **This opening is obsolete**; the discovery task is in fact complete. Go directly to §8.

## 8. [COMPLETED] Discovery of new $X_{18}$ instanton numbers (latest status)

**Result**: 38 genus-0 instanton numbers with $8\le j+k\le11$. The literature (CFKMP II 1994 Table 7.1; Huang–Klemm 2015 Table 2) only reaches $j+k\le7$ / $d_E\le6$.

**Methodological breakthrough**: numerical differentiation was abandoned (the GKZ series diverges in the large-volume region and is sensitive to complex branches) in favor of a **fully formal power series** over $\mathbb Q[[q_1,q_2]]$; mirror-map inversion completes in 0.5 seconds. Three key bugs were fixed: (1) $q=0.01\Rightarrow|X|=433>432$, outside the convergence radius; (2) `utilde_k(0)` omitted the $N_0$ term; (3) $\tilde\phi=\phi(1+X_1/432)$ mistakenly used 864.

**Core files**:
- `x18_formal.py` — formal power-series engine (addition/multiplication/division/exp/log/composition/inversion/Yukawa/Möbius). Key identities cancel all fractional powers $\phi^{1/3}$ exactly: $(18\psi)^{18}=1/(w_1^3w_2)$, $\phi^3=1/(27w_2)$, $1/(\tilde\phi^3-1)=27\cdot432^3w_1^3w_2/D$.
- `x18_discover.py` — extension + four-fold validation; outputs `results2/x18_new_instantons.json`.
- Report `results2/X18_NEW_INSTANTONS.md`, full table `..._TABLE.txt`, figure `...png`.

**Four-fold validation (all passing)**: 16 low-order anchors at relative error $10^{-49}$; $n_{j0}=540$ preserved; max difference between dps 60 and 120 is $4.6\times10^{-31}$; truncation order $N=14$ vs 18 gives difference 0; all 38 new numbers are exact integers.

**Reproduction**: `python3.11 x18_formal.py` (self-check), `python3.11 x18_discover.py 11` (discovery).

**Positioning**: new enumeration, not a new physical principle. The user strongly rejects fabrication; state this honestly.
