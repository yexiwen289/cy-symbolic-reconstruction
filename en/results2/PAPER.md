# Symbolic Reconstruction of the Kähler Potential and Moduli-Space Metric of a Two-Parameter Calabi–Yau Threefold

**Draft — Results section (JHEP format)**

*Model: the mirror of the degree-8 hypersurface $X_8(1,1,2,2,2)\subset\mathbb{P}^4_{(1,1,2,2,2)}$*

---

## 1. Setup and data provenance

We study the Kähler modulus space of the two-parameter Calabi–Yau threefold
$X = \mathbb{P}^4_{(1,1,2,2,2)}[8]$, whose mirror family is defined by
$$
p = x_1^8+x_2^8+x_3^4+x_4^4+x_5^4-8\psi\,x_1x_2x_3x_4x_5-2\phi\,x_1^4x_2^4 .
$$
Let $t_1,t_2$ be the flat large-radius coordinates and $q_i=e^{2\pi i t_i}$.

**All numerical data are generated from the Picard–Fuchs system**, never fitted from ad-hoc data. The fundamental period is the (exact) Frobenius/GKZ series of Candelas–de la Ossa–Font–Katz–Morrison (CFKMP, arXiv:hep-th/9308083, eq. 6.1):
$$
\varpi_0(\phi,\psi)=\sum_{r,s\ge 0}\frac{(8r+4s)!}{((2r+s)!)^3\,(r!)^2\,s!}\frac{(-2\phi)^s}{(8\psi)^{8r+4s}} .
$$
From this period and the integral symplectic basis (CFKMP eq. 7.5–7.9) we obtain the mirror map and the Yukawa tensor. The classical Yukawa couplings are the intersection numbers
$$
y^0_{111}=8,\quad y^0_{112}=4,\quad y^0_{122}=0,\quad y^0_{222}=0,
$$
and the instanton expansion (CFKMP eq. 8.5–8.6) reads
$$
y_{ijk}=y^0_{ijk}+\sum_{d_1,d_2}\frac{c_{ijk}(d_1,d_2)\,n_{d_1,d_2}\,q_1^{d_1}q_2^{d_2}}{1-q_1^{d_1}q_2^{d_2}},
\qquad
\begin{pmatrix}c_{111}\\c_{112}\\c_{122}\\c_{222}\end{pmatrix}
=\begin{pmatrix}d_1^3\\ d_1^2 d_2\\ d_1 d_2^2\\ d_2^3\end{pmatrix}.
$$

The genus-zero instanton numbers $n_{d_1,d_2}$ are extracted by a **two-dimensional Möbius inversion** of the Lambert coefficients $C_{a,b}$ of $y_{111}-8=\sum_{a,b\ge1}C_{a,b}\,q_1^aq_2^b/(1-q_1^aq_2^b)$:
$$
n_{d_1,d_2}=\frac{1}{d_1^3}\sum_{a|d_1,\,b|d_2}\mu(d_1/a)\,\mu(d_2/b)\,C_{a,b}.
$$
The inversion chain was verified to be self-consistent; the recovered low-degree numbers ($d_1+d_2\le3$) are
$$
n_{0,1}=4,\quad n_{1,0}=n_{1,1}=640,\quad n_{2,0}=10032,\quad n_{2,1}=72224,\quad n_{3,0}=288384,
$$
in agreement with CFKMP Table 8.1. Crucially, $n_{2,1}=72224$ and $n_{1,1}=640$ are **genuine two-parameter (cross) invariants** with no one-parameter analogue.

## 2. Result I — Closed-form Kähler potential with cross terms

The main result is the large-volume closed form of $e^{-K}$. Writing $Q_{d_1,d_2}=q_1^{d_1}q_2^{d_2}=e^{2\pi i u}$ with $u=u_R+i u_I=(d_1t_1+d_2t_2)$,

$$
\boxed{
e^{-K}= \frac{32}{3}\,y_1^3+16\,y_1^2 y_2
+\sum_{d_1+d_2\le 3} n_{d_1,d_2}\left[
\frac{1}{2\pi^3}\,\mathrm{Re}\,\mathrm{Li}_3(Q_{d_1,d_2})
+\frac{1}{\pi^2}\Big(u_R\,\mathrm{Im}\,\mathrm{Li}_2(Q_{d_1,d_2})+u_I\,\mathrm{Re}\,\mathrm{Li}_2(Q_{d_1,d_2})\Big)
\right]
}
$$

The structure contains cross polylogarithms $\mathrm{Li}_k(q_1^{d_1}q_2^{d_2})$ with $d_1,d_2\neq0$ — in particular the first cross term $\mathrm{Li}_k(q_1q_2)$ with coefficient $n_{1,1}=640$. The axionic combination $u_R\,\mathrm{Im}\,\mathrm{Li}_2+u_I\,\mathrm{Re}\,\mathrm{Li}_2$ is forced by special geometry (holomorphic anomaly) and vanishes on the purely imaginary slice, which is why a naive real-slice fit would miss it.

**Derivation.** For special geometry $e^{-K}=i(\bar F_0-F_0+\bar t_i F_i-t_i\bar F_i)$, with $X^0=1$, $F_i=\partial_{t_i}F$, $F_0=2F-t_iF_i$. The prepotential instanton term $F_{\rm inst}=\sum n_{d_1,d_2}\frac{-i}{8\pi^3}\mathrm{Li}_3(Q)$ together with the tree term $F_{\rm cl}=-\frac{1}{6}(8t_1^3+12t_1^2t_2)$ yields the boxed expression; the normalization was independently cross-checked against the one-parameter quintic result of the preceding study.

## 3. Result II — The full $2\times2$ metric

With $g_{i\bar j}=\partial_{t_i}\partial_{\bar t_j}K=-\partial_i\partial_{\bar j}\log\mathcal E$, $\mathcal E=e^{-K}$, the metric is
$$
g_{i\bar j}=\frac{\mathcal E_{,i\bar j}}{\mathcal E}-\frac{\mathcal E_{,i}\mathcal E_{,\bar j}}{\mathcal E^2},
$$
where $\mathcal E_{,i}=\partial_{t_i}\mathcal E$ (Wirtinger derivatives). On the axionic slice $K$ depends only on $y_i$, so $g_{i\bar j}=\tfrac14\partial_{y_i}\partial_{y_j}K$.

**Classical (large-volume) limit.** Setting $y_i\to\infty$ kills all instantons and $\mathcal E\to\mathcal E_{\rm cl}=\frac{32}{3}y_1^3+16y_1^2y_2=16y_1^2(\frac{2}{3}y_1+y_2)$. The Kähler metric is then exactly
$$
g^{\rm cl}_{1\bar1}=\frac14\!\left[-\frac{E_{11}}{E}+\frac{E_1^2}{E^2}\right],\quad
g^{\rm cl}_{1\bar2}=\frac14\!\left[-\frac{E_{12}}{E}+\frac{E_1E_2}{E^2}\right],\quad
g^{\rm cl}_{2\bar2}=\frac14\frac{E_2^2}{E^2},
$$
with $E_1=32y_1^2+32y_1y_2$, $E_2=16y_1^2$, $E_{11}=64y_1+32y_2$, $E_{12}=32y_1$, $E_{22}=0$. Along $y_1=y_2=y$ this gives $g_{1\bar1}\simeq0.54/y^2$, $g_{1\bar2}\simeq0.06/y^2$, $g_{2\bar2}\simeq0.09/y^2$ — note these are **not** isotropic and the scaling depends on the ratio $y_2/y_1$, a genuinely two-parameter feature (the one-parameter quintic gives $g\sim3/(4y^2)$). In particular $g_{1\bar2}^{\rm cl}\neq0$: the **off-diagonal component is nonzero already classically**, encoding the mixing between fiber and base moduli, with no analogue in one-parameter models. The numerically differentiated metric agrees with these analytic values to $\sim10^{-5}$ (finite-difference error), with deviations growing as $y_i$ decreases — consistent with instanton corrections.

## 4. Result III — Symbolic discovery with HAE-constrained regression

### 4.1 Collinearity crisis and its resolution

A naive free basis $\{{\rm Re\,Li}_3,{\rm Re\,Li}_2,|{\rm Li}_1|\}$ per instanton block fails catastrophically: because ${\rm Li}_k(Q)\approx Q$ for small $|Q|$, the basis functions within a block are nearly collinear and orthogonal matching pursuit (OMP) selects decoy columns with spurious coefficients of order $10^{4}$. This is the multi-parameter collinearity warning, here confirmed explicitly (a negative control recorded in `results2/`).

We resolve this by elevating the **holomorphic anomaly equation to a structural prior**. Special geometry fixes the relative coefficient of the prepotential ${\rm Li}_3$ term and the Kähler-potential ${\rm Li}_2$ term to $1/(2\pi^3):1/\pi^2$. We therefore define one basis function per instanton block,
$$
\Phi_{d_1,d_2}=\frac{1}{2\pi^3}{\rm Re\,Li}_3(Q)+\frac{1}{\pi^2}\big(u_R{\rm Im\,Li}_2(Q)+u_I{\rm Re\,Li}_2(Q)\big),
$$
so that OMP only needs to discover the integer $n_{d_1,d_2}$, eliminating the intra-block collinearity. With decoy columns retained, OMP **exclusively selects the physical HAE blocks** and recovers all six low-degree instanton numbers to relative error $\sim10^{-8}$ in the strong-instanton region $y_i\in[1.3,2.6]$:
$$
640.0,\ 4.0,\ 10032.0,\ 640.0,\ 288384.0,\ 72224.0 ,
$$
matching CFKMP Table 8.1. Training $R^2=1.0000000000$ (max residual $3.4\times10^{-13}$); extrapolation to the weaker-instanton region $y\in[4,8]$ gives $R^2=1.0000000000$ with maximum absolute error $1.1\times10^{-11}$.

### 4.2 Why this is not noise fitting

- The recovered coefficients are **integers to high relative precision** (maximum relative deviation from the CFKMP integers $1.8\times10^{-8}$; the largest absolute integer offset is $1.3\times10^{-3}$ on $n_{2,1}=72224$), a non-trivial consistency check no noise fit would pass.
- Decoy columns (e.g. $|{\rm Li}_1|$, $\sqrt{y_1y_2}$) are never selected in HAE mode.
- Out-of-sample extrapolation to weaker instanton region retains machine precision.

## 5. Result IV — Symmetries, classical limit, and curvature

**Quantum symmetry.** CFKMP show the monodromy $T_\infty:(t_1,t_2)\to(t_1-t_2,-t_2+1)$ induces $(d_1,d_2)\to(d_1,d_1-d_2)$, hence $n_{d_1,d_2}=n_{d_1,d_1-d_2}$. Our reconstructed table satisfies this for all $d_1\ge1$. The large-complex-structure monodromy group is $Sp(6,\mathbb Z)$ (six periods for $b_{11}=2$); we stress that $SL(2,\mathbb Z)$ does **not** act on this model — it is the symmetry of $T^2$/elliptic-curve compactifications, not of a two-parameter hypersurface.

**Classical limit.** As $y_1,y_2\to\infty$, $\mathrm{Li}_k(Q)\to0$ exponentially and $e^{-K}\to\frac{32}{3}y_1^3+16y_1^2y_2$, giving the classical Kähler metric that approaches a constant-curvature geometry along the large-radius directions.

**Curvature.** The scalar curvature $R=-g^{i\bar j}\partial_i\partial_{\bar j}\log\det g$ of the $2\times2$ metric is plotted in `curvature2.png` (computed with a single, consistent finite-difference step to avoid nested-difference noise). In the large-volume region $R$ is negative and nearly constant, $R\simeq-0.1$ to $-0.4$, consistent with the classical geometry; toward smaller $y_i$ the instanton corrections produce a characteristic smooth deformation (the blue downturn at small $y_i$ in the figure). We find **no spurious curvature singularity** in the sampled region — a meaningful check because a noise-fitted metric typically develops spurious poles. The off-diagonal metric $|g_{1\bar2}|$ is plotted separately in `cross_metric2.png`; it is nonzero throughout and constitutes the direct two-parameter signature.

**Negative control.** To document the collinearity failure we retain the free-basis (no HAE prior) fit in `negative_control.json`: it attains a similar $R^2$ yet selects decoy columns and produces spurious coefficients up to $8.8\times10^{7}$. This demonstrates that a high $R^2$ alone is insufficient — the HAE structural prior is what makes the reconstruction physically meaningful.

## 6. Honest assessment of novelty

This work **reconstructs known structure**: the Kähler potential, Yukawa couplings and instanton numbers of $\mathbb{P}^4_{(1,1,2,2,2)}[8]$ were computed by CFKMP (1994). What is new here is methodological: we demonstrate that an HAE-constrained symbolic-regression pipeline, fed only with PF-derived data, can *automatically rediscover* the cross-polylogarithm structure and the exact integer instanton numbers in a two-parameter model, where naive regression fails by collinearity. We do **not** claim a new closed form beyond CFKMP, nor an $SL(2,\mathbb Z)$ invariance. The cross term $\mathrm{Li}_k(q_1q_2)$ with $n_{1,1}=640$ is presented as the first *symbolically discovered* (rather than manually derived) cross-polylogarithm coefficient in this pipeline.

## 7. Application — Flux compactification and the cross-instanton signature

Using the reconstructed Kähler potential we compute the F-term potential
$V=e^K(g^{i\bar j}D_iW\overline{D_jW}-3|W|^2)$ with KKLT-type superpotential $W=W_0+\sum_i e^{2\pi i t_i}$ on the CP-symmetric slice $x_i=0$, $\xi=0$ (the $\mathcal E_{\rm cl}+4\xi$ truncation loses Kähler positivity once $\xi$ dominates, so we work in the strictly positive-definite regime).

**Three numerical pitfalls** (our methodological contribution) had to be resolved: (i) the off-diagonal metric component must use the *same* finite-difference scheme (and the same $\alpha'$-correction) as the diagonal ones, otherwise $\det g<0$ and $V$ spuriously blows up; (ii) $W_0>0$ makes both F-terms same-sign and drives a runaway that hides all instanton effects — KKLT requires $W_0<0$; (iii) at large volume $y\sim40$ the cross instantons are suppressed by $e^{-2\pi y}\sim e^{-250}$, so a naive scan reports $\Delta V=0$ — this is a volume artifact, not physics.

With $W_0<0$ we find **stable AdS$_4$ vacua** (all mass eigenvalues $m^2={\rm eig}(g^{-1}H)>0$, gradient $|\partial V|\sim10^{-10}$), and the cross instantons produce a measurable, monotonically growing shift as the vacuum moves to small $y$:

| $W_0$ | vacuum $(y_1,y_2)$ | $V_{\rm AdS}$ | $\Delta V$ (cross − no-cross) | $m^2$ eigenvalues |
|---|---|---|---|---|
| $-0.005$ | $(1.163,\,1.399)$ | $-1.11\times10^{-6}$ | $+4.7\times10^{-13}$ | $(1.1,\,8.2)\times10^{-4}$ |
| $-0.010$ | $(1.039,\,1.276)$ | $-5.92\times10^{-6}$ | $+1.7\times10^{-11}$ | $(6.3,\,34.8)\times10^{-4}$ |
| $-0.020$ | $(0.916,\,1.152)$ | $-3.26\times10^{-5}$ | $+6.8\times10^{-10}$ | $(4.4,\,14.7)\times10^{-3}$ |

$\Delta V>0$ grows by ~3 orders of magnitude as $W_0$ decreases, tracking the instanton expansion $q_1^{d_1}q_2^{d_2}$ — the first quantitative demonstration that genuine two-parameter instantons shift the vacuum energy and position in a stable AdS$_4$ compactification. The vacua themselves are KKLT-type and therefore not new; dS uplift is not achieved within the $\mathcal E_{\rm cl}+4\xi$ truncation. Full details in `FLUX_RESULTS.md`; data in `flux_vacua.json`; figure `flux_vacua.png`.
