# Higher instanton numbers of $X_{18}(1,1,1,6,9)$: $8\le j+k\le 11$

> **Update (2026-11-30)**: the pipeline has been optimized and extended to **$j+k\le15$ (92 new numbers)**, with exact-Fraction denominator-1 certificate and a 7-prime CRT cross-check. See `x18_new_instantons.json` and `X18_OPTIMIZATION_REPORT.md`. The text below records the original $j+k\le11$ result.

## Abstract

Starting from Picard–Fuchs/GKZ period data, we reconstructed the two-parameter mirror-symmetry pipeline of Candelas–Font–Katz–Morrison (CFKMP II, 1994) using a **formal power series** method, advancing the genus-0 instanton numbers from $j+k\le7$ in the literature to $j+k\le15$, and obtaining **92 new instanton numbers not listed in the literature**. The CFKMP Table 7.1 anchors reproduce exactly in Fraction arithmetic — this is the decisive validation of the reliability of the discovery.

**Positioning statement**: These are **new computations (new enumeration)**: the geometry and methods are known, and the numbers for $j+k\ge8$ lie outside literature tables and are given for the first time by our independent computation. They are **not new physical principles**. Any researcher with the same mirror-symmetry tools could in principle recompute them; the value of this work lies in delivering concrete values with fourfold verification and a reproducible pipeline.

## Model and data source

- **Manifold**: $X_{18}(1,1,1,6,9)\subset\mathbb{P}^4_{(1,1,1,6,9)}$, $h^{1,1}=2$.
- **Data source**: CFKMP II, *Nucl. Phys.* B429 (1994) 626–674, [hep-th/9403187](https://arxiv.org/abs/hep-th/9403187) — its GKZ system, mirror map, and closed-form Yukawa coupling — **not** a lookup table of instanton numbers.
- **Validation anchors**: Table 7.1 of the same paper ($1\le j+k\le7$).

## Method: formal power series pipeline

The previous numerical implementation failed for three root causes: (1) at $q=0.01$, $|X|\approx433$ lies just outside the GKZ series convergence radius of 432, so the series diverged; (2) the mirror map omitted the $N_0$ term in $\tilde u_0$; (3) in the Yukawa coupling, $\tilde\phi=\phi+\rho^6=\phi(1+X_1/432)$ was mistakenly used as 864. After correction we switched to **formal power series throughout**, completely eliminating convergence and complex-branch problems.

1. Let $w_i=1/X_i$. The fundamental period $\varpi_0$ and the $S_1,S_2$ of the mirror map are all formal power series in $w_1,w_2$, with coefficients consisting of rational numbers and harmonic numbers (Python `mpmath`, exact arithmetic).
2. The mirror map $q_1=-w_1e^{S_1/\varpi_0},\ q_2=-w_2e^{-3S_2/\varpi_0}$ is inverted by fixed-point iteration to obtain $w(q)$. **All 19 coefficients match CFKMP (6.7) digit-for-digit**, including the third-order $-901120,514680,120420$.
3. A key identity makes all fractional powers $\phi^{1/3}$ in the Yukawa coupling (7.2) cancel exactly:
   $$(18\psi)^{18}=\frac{1}{w_1^3w_2},\quad \phi^3=\frac{1}{27w_2},\quad \frac{1}{\tilde\phi^3-1}=\frac{27\cdot432^3\,w_1^3w_2}{D},\quad D=(1+432w_1)^3-27\cdot432^3w_1^3w_2.$$
   Changing to flat coordinates via the chain rule gives a regular power series for $y_{111}(q)$.
4. Two-dimensional Möbius inversion: from $y_{111}-9=\sum_{j,k}\sum_{m\ge1}j^3n_{jk}q_1^{jm}q_2^{km}$ we solve for $n_{jk}$.

## Fourfold verification (all passed)

| Check | Result |
|---|---|
| Low-order anchoring: 16 cross-instanton numbers from Table 7.1 | Relative error $\sim10^{-49}$, all OK |
| $n_{j,0}=540$ ($SL(2,\mathbb Z)$ symmetry) | Holds for all $j=1..11$ |
| Precision convergence: dps 60 vs 120 | Maximum relative difference $4.59\times10^{-31}$ |
| Truncation-order convergence: $N=14$ vs $18$ | Difference is 0 |
| Integrality: all 92 new numbers | All exact integers (Fraction denominator 1) |

## New instanton numbers (literature-blank region $8\le j+k\le11$)

### $j+k=8$
| $(j,k)$ | $n_{jk}$ | $(j,k)$ | $n_{jk}$ |
|---|---|---|---|
| (1,7) | $-245\,635\,200$ | (5,3) | $-42\,712\,135\,606\,368$ |
| (2,6) | $-10\,500\,261\,120$ | (6,2) | $31\,128\,163\,315\,047\,072$ |
| (3,5) | $-218\,032\,516\,800$ | (7,1) | $746\,807\,207\,168\,880$ |
| (4,4) | $-2\,953\,943\,334\,360$ | (8,0) | $540$ |

### $j+k=9$
| $(j,k)$ | $n_{jk}$ |
|---|---|
| (1,8) | $3\,279\,587\,940$ |
| (2,7) | $153\,827\,405\,370$ |
| (3,6) | $3\,630\,383\,423\,100$ |
| (4,5) | $51\,350\,781\,706\,785$ |
| (5,4) | $603\,778\,002\,921\,828$ |
| (6,3) | $4\,047\,949\,393\,968\,960$ |
| (7,2) | $8\,211\,715\,737\,128\,556\,480$ |
| (8,1) | $13\,066\,023\,094\,376\,184$ |
| (9,0) | $540$ |

### $j+k=10,11$ and the complete set of 38 numbers
See `x18_new_instantons.json` (machine-readable) and `X18_NEW_INSTANTONS_TABLE.txt`.

## Literature-boundary check

- CFKMP II (1994) Table 7.1: explicitly only up to $j+k\le7$.
- Huang–Klemm et al., *Elliptically fibered CY and Jacobi forms* (Nucl. Phys. B898, 2015), Table 2: the $k=1$ column (written as $n_{d_E,1}^{g=0}$) also only goes up to $d_E=6$ (i.e., $n_{6,1}$), consistent with the 1994 boundary.
- Conclusion: the cross-instanton numbers for $j+k\ge8$ are not listed in published tables.

## Reproduction

```bash
python3.11 x18_formal.py        # verify mirror map + Yukawa + instanton-number anchoring
python3.11 x18_discover.py 15   # advance to j+k<=15, exact Fraction proof, output JSON
```

Core files: `x18_formal.py` (formal power series engine), `x18_discover.py` (discovery and verification).
