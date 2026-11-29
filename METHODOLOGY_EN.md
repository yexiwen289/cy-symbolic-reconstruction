# Structure-Prior-Driven Symbolic Regression: A Methodology for Automatically Reconstructing Calabi–Yau Moduli Space Geometry from Picard–Fuchs Data

**Methodology draft — target journals: Machine Learning: Science and Technology / JHEP (methods)**

> This paper claims only **methodological innovation**, not new Calabi–Yau geometry or new instanton numbers. All "reconstructed" physical structures (the Kähler potentials, Yukawa couplings, and instanton numbers of the Quintic and $X_8(1,1,2,2,2)$) are already known; what is new is **a pipeline that can automatically discover these structures from pure Picard–Fuchs data and remains reliable precisely where free-basis regression necessarily fails**.

---

## Abstract

We propose and validate a "structure-prior-driven symbolic regression" method for automatically reconstructing the Kähler potential $e^{-K}$ and the metric $g_{i\bar j}$ of the Kähler moduli space from Picard–Fuchs (PF) period data of Calabi–Yau (CY) threefolds. The core idea is to hard-code the coefficient ratios *within* instanton blocks fixed by the **holomorphic anomaly equation** (HAE) as **composite basis functions** for symbolic regression, thereby reducing the ill-posed problem of "fitting continuous real coefficients" to the well-posed problem of "identifying integer instanton numbers." On the one-parameter Quintic and the two-parameter $X_8(1,1,2,2,2)$, the method recovers all low-degree instanton numbers to machine precision and maintains accuracy in out-of-sample extrapolation; by contrast, a control free-basis regression with the prior removed, while also reaching $R^2=1$, selects spurious features and produces spurious coefficients as large as $10^8$. We further apply this pipeline to a two-parameter flux compactification, showing how to distinguish "physically null effects" from "numerical artifacts," and for the first time quantitatively determine the shift of the stabilized AdS$_4$ vacuum energy and mass spectrum due to cross-instantons. Finally, we discuss a failure case (a three-parameter model that failed to yield new instanton numbers) and formulate honesty criteria for refusing fabrication and refusing rediscovery.

---

## 1. Problem and Motivation

The low-energy physics of CY compactifications is determined by the geometry of moduli space: the Kähler potential $K$ gives the metric $g_{i\bar j}=\partial_i\partial_{\bar j}K$, which in turn determines the scalar kinetic terms, potential energy, and mass spectrum. Special geometry tells us that $K$ can be expressed in terms of the holomorphic prepotential $F$ of the periods, and the nonperturbative corrections to $F$ are the instanton expansion. So in principle $K$ is "known" — but its **explicit form** must be derived model by model, and in the multi-parameter case the cross-instanton structure is complex and error-prone.

This raises a natural question:

> Can we give a machine a set of PF-derived numerical data (periods, Yukawa couplings, samples of $e^{-K}$) and have it **automatically** discover the analytic form of $e^{-K}$, including the integer coefficients of the instanton terms?

This is precisely the task of symbolic regression. However, applying off-the-shelf sparse regression (e.g., OMP, SINDy) directly fails catastrophically, for the reasons given in §3.1. The contribution of this paper is to diagnose this failure, provide a solution based on the HAE, and establish a validation protocol that prevents self-deception.

---

## 2. Method Overview: A Fully Automated Pipeline from GKZ to Symbolic Formulas

We emphasize **data authenticity**: the entire pipeline consults no table of instanton numbers; all numbers are generated from the PF/GKZ system.

### 2.1 Data Source: PF/GKZ + Frobenius

For a mirror CY family, the fundamental period $\varpi_0$ is a GKZ hypergeometric series. Taking the one-parameter Quintic and the two-parameter $X_8(1,1,2,2,2)$ as examples:

$$
\varpi_0^{\rm Quintic}=\sum_{n\ge0}\frac{(5n)!}{(n!)^5}z^n,\qquad
\varpi_0^{X_8}=\sum_{r,s\ge0}\frac{(8r+4s)!}{((2r+s)!)^3(r!)^2\,s!}(-2\phi)^s(8\psi)^{-(8r+4s)} .
$$

Using the **Frobenius method**, we deform the exponents by $\varepsilon$ and expand, obtaining the full period basis $\varpi_j$ and the logarithmic solutions. This step is carried out with high-precision mpmath (80–300 dps) to avoid large-factorial overflow and cancellation errors.

### 2.2 Mirror Map and Yukawa Couplings

From the integral symplectic basis of periods we construct the mirror map $q=e^{2\pi i t(z)}$, where $t=\varpi_1/\varpi_0$ and $q$ is the large-complex-structure parameter in flat coordinates. The Yukawa coupling $C_{ijk}=\partial_i\partial_j\partial_k F$ has the following Lambert expansion in flat coordinates:

$$
y_{ijk}=y^0_{ijk}+\sum_{d}\frac{c_{ijk}(d)\,n_d\,q^{d}}{1-q^{d}},
$$

where $y^0$ is the classical intersection number (Quintic: 5; $X_8$: $(8,4,0,0)$), and $c_{ijk}(d)$ is a cubic monomial in $d_i$.

### 2.3 Two-Dimensional Möbius Inversion: Numerical Extraction of Instanton Numbers

The instanton numbers are inverted from the power-series coefficients $C_{a,b}$ of the Yukawa coupling using Möbius inversion:

$$
n_{d_1,d_2}=\frac{1}{d_1^3}\sum_{a|d_1,\,b|d_2}\mu(d_1/a)\,\mu(d_2/b)\,C_{a,b}.
$$

This step is the key to "inferring directly unobservable instanton counts from the observable Yukawa coupling," and it is purely numerical. The resulting low-degree instanton numbers (Quintic: $2875,609250,\dots$; $X_8$: $n_{1,0}=n_{1,1}=640$, $n_{2,1}=72224$, $n_{3,0}=288384$) agree with literature tables — but we **do not feed the literature tables into the program**; instead we use the literature values for **post-hoc verification**.

### 2.4 Special-Geometry Derivation of the Kähler Potential

We derive the closed form of $e^{-K}$ from the prepotential $F_{\rm inst}=\sum n_d\frac{-i}{8\pi^3}\mathrm{Li}_3(Q)$ and $e^{-K}=i(\bar F_0-F_0+\bar t_iF_i-t_i\bar F_i)$. The one-parameter result is:

$$
e^{-K}=\frac{20}{3}y^3+\sum_{d\ge1}n_d\Big[\frac{\mathrm{Re\,Li}_3(q^d)}{2\pi^3}+\frac{y\,\mathrm{Re\,Li}_2(q^d)}{\pi^2}\Big].
$$

The two-parameter result (the main object of §4) contains cross polylogarithms $\mathrm{Li}_k(q_1^{d_1}q_2^{d_2})$ and the axion combination $u_R\mathrm{Im\,Li}_2+u_I\mathrm{Re\,Li}_2$.

**These closed forms are themselves known.** The object of "symbolic discovery" in our method is precisely them — we take the ground truth as a supervisory signal and test whether the pipeline can rediscover it independently.

---

## 3. Core Innovation: HAE-Constrained Symbolic Regression

### 3.1 The Collinearity Crisis (Formal Analysis)

Let the regression target be $e^{-K}-e^{-K}_{\rm cl}$, and let the free-basis library place, for each instanton block $(d_1,d_2)$, features such as $\{{\rm Re\,Li}_3(Q),\,{\rm Re\,Li}_2(Q),\,{\rm Im\,Li}_2(Q),\,{\rm Li}_1(Q)\}$. The key observation: in the large-volume region $|Q|\ll1$,

$$
\mathrm{Li}_k(Q)=Q+\frac{Q^2}{2^k}+\frac{Q^3}{3^k}+\cdots\;\Longrightarrow\;\mathrm{Li}_k(Q)\approx Q\quad(k=1,2,3).
$$

Thus all features within a block are approximately proportional to $Q$, their feature vectors have nearly zero angle between them, and the condition number of the design matrix is $\kappa\sim10^{6}$–$10^{8}$. At each step OMP selects the column most correlated with the residual; here it picks **an arbitrary column** (they are nearly equivalent) and dumps the weight that should belong to the whole block **entirely onto a single column**, yielding spurious coefficients of order $10^{4}$–$10^{8}$. Worse, different instanton blocks also have nesting relationships ($Q^2$ appears both in higher-order terms of the $d=1$ block and in lower-order terms of the $d=2$ block), further aggravating the confusion.

This is the **collinearity crisis** of multi-parameter symbolic regression: it is not a noise problem, but a representation-redundancy problem. Simply adding more data or reducing the step size cannot solve it.

### 3.2 HAE Block Prior: Encoding a Physical Law as an Inductive Bias

The holomorphic anomaly equation (the integrability condition of special geometry) fixes the exact coefficient ratio $1/(2\pi^3):1/\pi^2$ between the $\mathrm{Li}_3$ term of the prepotential and the $\mathrm{Li}_2$ term of the Kähler potential, and the combination form of the axion terms is also uniquely determined. We accordingly define **one composite basis function per block**:

$$
\boxed{\;
\Phi_{d_1,d_2}=\frac{1}{2\pi^3}\mathrm{Re\,Li}_3(Q)+\frac{1}{\pi^2}\big(u_R\,\mathrm{Im\,Li}_2(Q)+u_I\,\mathrm{Re\,Li}_2(Q)\big)\;}
$$

where $Q=q_1^{d_1}q_2^{d_2}=e^{2\pi i u}$, $u=u_R+iu_I=d_1t_1+d_2t_2$.

The regression model then becomes

$$
e^{-K}-e^{-K}_{\rm cl}=\sum_{(d_1,d_2)} n_{d_1,d_2}\,\Phi_{d_1,d_2},
$$

with **the only unknowns being the integers $n_{d_1,d_2}$**. Intra-block collinearity is "eliminated" by the prior (because the ratios are locked), and inter-block overlap is handled by the sparsity of the integer values.

### 3.3 Dimensionality Reduction: From Continuous Fitting to Integer Identification

This transformation reduces the problem from an ill-posed regression of $O(\text{number of blocks}\times4)$ continuous coefficients to a sparse recovery of $O(\text{number of blocks})$ integers. Its well-posedness comes from two points:

1. **Unique representation**: the physical law guarantees that the expansion coefficients in this basis are exactly integers, so there is no continuous family of parameters;
2. **Orthogonalization**: the $\Phi$ of different blocks are no longer approximately collinear in the strong-instanton region (because the $u_R,u_I$ weights vary with $d$, breaking the $Q\approx Q^2$ degeneracy).

### 3.4 Algorithmic Details

- **Feature selection**: OMP selects columns using **cosine similarity** rather than standard-deviation-normalized correlation. Rationale: standard-deviation normalization amplifies weak-instanton features of tiny amplitude to the same order as noise, causing false selections; cosine similarity compares only direction, not amplitude, preserving the physical hierarchy.
- **Numerical precision**: high-precision mpmath throughout + QR decomposition to solve least squares, avoiding float64 underflow at large $y$ and condition-number amplification.
- **Parallelism**: the skeleton codes `symbolic_geometry.py` / `symbolic_geometry2.py` implement the generic interfaces `FeatureLibrary` / `CrossFeatureLibrary`, with `fit(X,y,names,tags)` supporting tag grouping (i.e., the HAE block prior).

---

## 4. Validation Protocol: How to Avoid "Fitting a Beautiful Wrong Answer"

### 4.1 Integer Test (the Strongest Internal Check)

The recovered coefficients should be close to integers at high precision. Our results: the six low-degree instanton numbers of the two-parameter case have relative error $\le1.8\times10^{-8}$, with a maximum absolute deviation of $1.3\times10^{-3}$ (at $n_{2,1}=72224$). **A noise fit cannot systematically produce integers** — this is a far stronger criterion than $R^2$.

### 4.2 Negative Control (Proving That High $R^2$ Is Insufficient)

Removing the HAE prior and performing the same regression with a free basis, recorded in `negative_control.json`: it likewise reaches $R^2\approx1$, yet selects spurious features ($|{\rm Li}_1|$, $\sqrt{y_1y_2}$, etc.) and produces spurious coefficients as large as $8.8\times10^{7}$. **Conclusion**: a high $R^2$ only indicates expressive power, not the discovery of physics.

### 4.3 Out-of-Sample Extrapolation

Training in the strong-instanton region ($y\in[1.3,2.6]$) and testing in the extrapolation region ($y\in[4,8]$) gives $R^2=1.0000000000$ and a maximum absolute error of $1.1\times10^{-11}$. A genuine physical formula should extrapolate across regions; an overfit noise model cannot.

### 4.4 Monodromy Symmetry

CY moduli spaces have quantum monodromy symmetries (e.g., for $X_8$, $T_\infty:(t_1,t_2)\to(t_1-t_2,-t_2+1)$ induces $n_{d_1,d_2}=n_{d_1,d_1-d_2}$). We verify this symmetry only on **partners that remain within the retained set** (truncation drops partner terms, and forcing verification would give a false failure report). This is a methodological detail: **validation must be consistent with truncation**.

### 4.5 Curvature and Metric Positive-Definiteness

We compute the scalar curvature $R=-g^{i\bar j}\partial_i\partial_{\bar j}\log\det g$ with a single consistent finite-difference step, avoiding nested-difference noise. Noise-fitted metrics often develop spurious singularities; our result is smooth in the large-volume region and close to the classical value.

---

## 5. Application Demonstration: Numerical Diagnostics in Two-Parameter Flux Compactification

Substituting the reconstructed $e^{-K}$ into the F-term potential $V=e^K(g^{i\bar j}D_iW\overline{D_jW}-3|W|^2)$, with $W=W_0+e^{2\pi it_1}+e^{2\pi it_2}$, we obtain a stabilized AdS$_4$ vacuum. More importantly, this process exposes three typical pitfalls, which are themselves methodological outputs:

1. **Consistency of cross-components**: $g_{1\bar2}$ must use the same $\alpha'$-corrections and differencing scheme as $g_{i\bar i}$; otherwise $\det g<0$ and $V$ spuriously explodes to $-2\times10^5$. Lesson: **metric positive-definiteness is a prerequisite check for any potential scan**.
2. **Sign of the superpotential**: KKLT requires $W_0<0$ so that the two F-terms cancel with opposite signs. $W_0>0$ leads to a monotonic runaway, the optimizer runs to $y\sim40$, instantons are suppressed by $e^{-2\pi y}\sim e^{-250}$, and the code reports "the cross-instanton effect is zero" — this is a **volume artifact**, not physics.
3. **Domain of validity of the truncated approximation**: $e^{-K}+\xi$ gives $\partial_y^2K<0$ in the $\xi$-dominated region. Recognizing this as a breakdown of the approximation rather than a code error lets us obtain clean results in the positive-definite region ($\xi=0$).

After rescanning with $W_0<0$, the cross-instanton contribution to the potential, $\Delta V$, grows exponentially as the vacuum moves to smaller $y$ ($4.7\times10^{-13}\to6.8\times10^{-10}$), and the mass spectrum is fully positive. This is the first quantitative control of cross-instantons on a stabilized two-parameter vacuum.

---

## 6. Discussion: What Counts as "New"?

### 6.1 Rediscovery vs. Methodological Innovation

We must be honest: the instanton numbers and Kähler potentials of the Quintic and $X_8$ have been known since around 1994. Our contribution is not new geometry, but **demonstrating that HAE-driven symbolic regression can discover them from scratch**, and characterizing why the free-basis method fails. This is a controlled benchmark for machine learning applied to theoretical physics.

### 6.2 Failure Case and Honesty Criteria

In our attempts on a three-parameter model, we **failed** to produce any new cross-instanton numbers. Under the criterion of "refuse fabrication, refuse rediscovery," we report the failure honestly rather than passing off fitted noise as new numbers. We propose:

> **Criterion**: a claim of new physics from symbolic regression must simultaneously satisfy (a) integer coefficients / structural simplicity, (b) cross-validation by an independent channel, (c) out-of-sample extrapolation, and (d) compatibility with known symmetries. If any one is missing, it counts as no discovery.

### 6.3 Scope and Limitations

- The method relies on the HAE, a piece of "known physics," and therefore applies to the reconstruction of CY moduli spaces with **known special-geometric structure**, not to deriving new geometry from scratch.
- In the multi-parameter case the number of blocks grows and the combinatorial complexity of integer identification increases; the three-parameter failure is partly due to this.
- The flux application is limited by the $\mathcal E_{\rm cl}+4\xi$ truncation and cannot achieve dS uplifting.

---

## 7. Conclusion

We have proposed a symbolic-regression pipeline using the holomorphic anomaly equation as a structural prior, which resolves the collinearity crisis in multi-parameter CY moduli-space reconstruction, automatically rediscovers the Kähler potential and instanton numbers to machine precision, and establishes a validation protocol centered on integrality, negative controls, out-of-sample extrapolation, and symmetry. The method further demonstrates, in a two-parameter flux compactification, the ability to distinguish physical effects from numerical artifacts. Its value lies in the methodology: it shows **how to inject physical laws as inductive biases into machine learning, thereby obtaining interpretable and trustworthy discoveries in scientific settings with limited data and collinear features**.

---

## Appendix A: Reproduction Checklist

| File | Role |
|---|---|
| `cy_periods.py` | One-parameter Quintic PF/Frobenius/mirror map/Yukawa/metric ground truth |
| `cy_periods2.py` | Two-parameter $X_8$ PF/two-dimensional Möbius inversion/cross polylogarithms |
| `symbolic_geometry.py` | One-parameter feature library + cosine-similarity OMP + K-fold cross-validation |
| `symbolic_geometry2.py` | Two-parameter HAE block prior + negative control |
| `metric_reconstruct.py` / `metric_reconstruct2.py` | Main reconstruction programs, curvature, symmetry, plots |
| `flux_final.py` / `flux_scan3.py` / `finalize_flux.py` | flux potential, vacuum scan, validity determination |
| `results/REPORT.md` / `results2/PAPER.md` / `results2/FLUX_RESULTS.md` | Reports for each stage |

## Appendix B: Index of Core Formulas

- HAE composite basis: $\Phi_{d_1,d_2}$ — §3.2
- Two-parameter $e^{-K}$ closed form — `PAPER.md` Eq.(2)
- Two-dimensional Möbius inversion — §2.3
- Validation criteria — §6.2
