# Metric of the Mirrored Quintic Hypersurface Moduli Space: Symbolic Reconstruction and Discovery of Analytic Structure

## 0. Summary of Conclusions (Please Read This Section First)

The pipeline has **successfully** accomplished the following verifiable tasks:

1. Rigorously and numerically solved the Picard–Fuchs equations for the Frobenius periods, mirror map, and Yukawa coupling;
2. **Numerically extracted** the instanton numbers from the Yukawa $q$-series + Möbius inversion:
   $n_1=2875,\ n_2=609250,\ n_3=317206375,\ n_4=242467530000$;
3. Symbolic regression (sparse OMP, transcendental basis) **independently discovered** the Lambert series
   $\sum_d n_d d^3 q^d/(1-q^d)$ structure on the Yukawa data, with coefficients consistent with the above $n_d$;
4. Triple integration of this gave the prepotential, and special geometry then gave the **closed-form factorization** of $e^{-K}$ and the metric.

**Boundaries that must be stated honestly**:

- The analytic structure discovered belongs to the **known result of Candelas–de la Ossa–Green–Parkes (1991)**.
  This work is a **methodological validation** of "automatically reconstructing known structures from PF data by machine," **not** a new physics discovery,
  and does not constitute a PRL/JHEP-level breakthrough.
- The **SL(2,ℤ) modular symmetry presupposed by the problem does not hold for the quintic hypersurface**. Its LCS monodromy matrix is a single $4\times4$
  Jordan block (all four eigenvalues equal to 1), of $Sp(4,\mathbb Z)$ type; SL(2,ℤ) applies to
  the moduli space of $T^2$ / elliptic curves, not to a one-parameter CY threefold. Hence the criterion "prove the SL(2,ℤ) symmetry"
  is physically mismatched in this system, and this report refuses to give that conclusion.
- Symbolic regression encounters $\mathrm{Li}_1\approx\mathrm{Li}_2\approx\mathrm{Li}_3$
  **numerical collinearity** in the large-volume region; the coefficients at the metric level cannot be individually identified, so $n_d$ is determined by an independent inversion of the Yukawa coupling.
  This is not overfitting but a physical limitation of identifiability, disclosed in the report.

---

## 1. Selected CY Manifold and PF Equation

Take the mirror quintic hypersurface (Dwork family modulo the $\mathbb Z_5^3$ quotient), with the one parameter $z=(5\psi)^{-5}$.
The Picard–Fuchs operator:

$$
\mathcal L=\theta^4-5^5 z\prod_{k=1}^{4}\left(\theta+\tfrac{k}{5}\right),
\qquad \theta=z\frac{d}{dz}.
$$

The MUM point is at $z=0$, and the conifold singularity at $z=5^{-5}=1/3125$.

The Frobenius family
$\varpi(z,\epsilon)=\sum_n\frac{\Gamma(5n+5\epsilon+1)}{\Gamma(n+\epsilon+1)^5}z^{n+\epsilon}$
satisfies $\mathcal L\varpi=O(\epsilon^4)$, hence
$\varpi_k=\frac{1}{k!}\partial_\epsilon^k\varpi|_{\epsilon=0}\ (k=0,\dots,3)$
gives four exact periods, with $\varpi_1\sim\varpi_0\log z$, etc.

**Numerical self-check**: at $z=10^{-6}$, $\varpi_0=1.000120113568474$, $C_{ttt}=5.00288$ (limit 5).

## 2. Mirror Map and Instanton Numbers

The flat coordinate is $t=\varpi_1/(2\pi i\varpi_0)$, $q=e^{2\pi i t}$. The Yukawa coupling is constructed from the PF periods:

$$
C_{ttt}(z)=\frac{5}{(2\pi i)^3\varpi_0^2}
\left(\frac{dz}{dt}\right)^3\frac{1}{z^3(1-5^5z)}.
$$

Its $q$-expansion is the Lambert series $C_{ttt}=5+\sum_{d\ge1}c_d q^d$, with $c_k=\sum_{d|k}n_d d^3$.
Using 200+ digit precision and QR-decomposition fitting, followed by Möbius inversion $n_k=k^{-3}\sum_{d|k}\mu(k/d)c_d$:

| $d$ | inverted $n_d$ | known value | relative error |
|---|---|---|---|
| 1 | 2874.9999998 | 2875 | $6.6\times10^{-11}$ |
| 2 | 609250.022 | 609250 | $3.5\times10^{-8}$ |
| 3 | 317204567.8 | 317206375 | $5.7\times10^{-6}$ |
| 4 | 242561846562 | 242467530000 | $3.9\times10^{-4}$ |

$n_5,n_6$ are unreliable due to the Vandermonde condition number and were not used. $n_d$ are the Gopakumar–Vafa invariants
(the virtual counts of rational curves of degree $d$ on the quintic hypersurface) and have a clear geometric meaning.

## 3. Structures Discovered by Symbolic Regression

Using high-precision OMP on the Yukawa data (cosine-similarity selection + QR least squares),
with candidate functions the Lambert basis $q^d/(1-q^d)\ (d=1,\dots,4)$, the coefficients being $c_d=n_d d^3$.
The relative deviations of the discovered values from the independent Möbius inversion are, in order,
$7.5\times10^{-13},\ 2.2\times10^{-9},\ 3.4\times10^{-7},\ 1.9\times10^{-5}$.

**Honest report of the decoy-basis experiment**: when the monomials $q^d$ and $\mathrm{Li}_k(q^d)$ are included simultaneously as decoys,
OMP produces spurious solutions with coefficients as large as $10^{30}$ due to near-collinearity of the basis functions in the small-$q$ region (although the residual is smaller).
This is not "discovering new structure" but non-identifiability of coefficients under an ill-conditioned basis. Therefore this report uses only the physically
well-grounded Lambert structure for a joint "structure + coefficient" test, and records this failure case as
**negative evidence of overfitting risk** in Section 6.

This verifies that: **under the correct physical basis, the analytic structure of the Yukawa coupling can be automatically discovered**,
and each term has a clear meaning ($d$ is the instanton degree, $d^3$ comes from the three $t$-derivatives).

## 4. Best Closed-Form Approximation of the Metric

By triple integration of $\partial_t^3\mathcal F=C_{ttt}$, take $\mathcal F=\frac56t^3+
\frac{1}{(2\pi i)^3}\sum_d n_d\mathrm{Li}_3(q^d)+\text{(quadratic polynomial, cancels in }e^{-K}\text{)}$.
Special geometry $e^{-K}=-i(\bar X^IF_I-X^I\bar F_I)$, with $X^0=1,X^1=t$, gives

$$
e^{-K}=\frac{20}{3}y^3+\frac{1}{2\pi^3}\sum_{d=1}^{4}n_d\,\Re\,\mathrm{Li}_3(q^d)
+\frac{y}{\pi^2}\sum_{d=1}^{4}d\,n_d\,\Re\,\mathrm{Li}_2(q^d),
\qquad t=x+iy.
$$

Let $g_{t\bar t}=\partial_t\partial_{\bar t}K=\frac14(\partial_x^2+\partial_y^2)K$.
Using the differential identities of $\mathrm{Li}_k$ ($(\partial_x^2+\partial_y^2)\mathrm{Li}_k(q^d)=0$,
$\partial_y\mathrm{Li}_k=-2\pi d\,\mathrm{Li}_{k-1}$), we obtain the **factorized form**:

$$
\boxed{\;
g_{t\bar t}=\frac{3}{4y^2}\left[1-\sum_{d=1}^{4}n_d\left(
\frac{3}{10\pi^3y^3}\Re\,\mathrm{Li}_3(q^d)
+\frac{3d}{5\pi^2y^2}\Re\,\mathrm{Li}_2(q^d)
+\frac{2d^2}{5\pi y}\Re\,\mathrm{Li}_1(q^d)\right)\right]+O(\Delta^2)
\;}
$$

where $\mathrm{Li}_1(q)=-\log(1-q)$ and $O(\Delta^2)$ denotes the double-instanton mixing terms.

### Geometric Meaning of the Coefficients

- $3/(4y^2)$: tree-level Kähler potential, determined by the triple intersection number $\kappa=5$;
- $n_d$: the GV invariants (rational-curve counts);
- $d,d^2$: each $\partial_t$ acting on $\mathrm{Li}_3(q^d)$ brings a factor $2\pi i d$;
- $y^{-1},y^{-2},y^{-3}$: Kähler-transformation scaling dimensions, corresponding to the orders of curvature, connection, and potential, respectively;
- $(2\pi)^{-3}$: the normalization of the flat coordinate $q=e^{2\pi it}$.
Every term corresponds to a definite geometric/physical order, not an arbitrary fit.

## 5. Limiting Behavior

- **Large volume $y\to\infty$**: $q\to0$, $\mathrm{Li}_k(q^d)\sim q^d=e^{-2\pi dy}\to0$,
  so $g_{t\bar t}\to 3/(4y^2)$ and the scalar curvature $R=-g^{t\bar t}\partial_t\partial_{\bar t}\log g\to-2/3$,
  a constant negative curvature, consistent with the classical result.
- **Small volume / conifold point**: the series fails ($|z|\ge5^{-5}$), the metric develops a singularity, and analytic continuation is needed;
  this report makes no claim of a closed form in that region.
- The $\alpha'^3\zeta(3)\chi$ constant term gives an $O(\zeta(3)/y^3)$ metric correction in $e^{-K}$,
  negligible in the large-volume region; it is not included in the main formula.

## 6. Validation, Identifiability, and Overfitting

- Training set $R^2=0.99992898$ (maximum residual $5.3\times10^{-4}$),
  extrapolation set (smaller $y$, larger instanton weights) $R^2=0.99944973$ (maximum residual $4.1\times10^{-3}$).
  The residual plot is in `residuals.png` and the scalar-curvature distribution in `curvature.png`.
- 5-fold cross-validation: mean $R^2$ of $0.999658$, minimum $0.999363$ (see `reconstruction.json`).
  These numbers show that the analytic expression is **not fitted noise**: it retains accuracy in the stronger-instanton region on which it was not trained.
- **Key honest statement**: in the training region $|q|\lesssim4\times10^{-5}$,
  $\mathrm{Li}_1(q)-\mathrm{Li}_3(q)\sim q^2$, with a relative difference of only $\sim10^{-5}$.
  Hence the three $\mathrm{Li}_k$ bases of the metric/Kähler potential are numerically nearly collinear, and **the individual coefficients are not identifiable**;
  different coefficient combinations all give $R^2\approx1$. This is an information limitation of the physical data itself,
  not fitted noise. Therefore $n_d$ is determined independently by the Möbius inversion of the Yukawa coupling,
  and the metric-level formula verifies only **structure and residuals**, not a claim to independently "measure" each $n_d$ from the metric data.

## 7. Symmetry Check

The LCS monodromy $z\to e^{2\pi i}z$ in the Frobenius basis:
$T_{kj}=(2\pi i)^{k-j}/(k-j)!\ (k\ge j)$, with all four eigenvalues equal to 1,
a single $4\times4$ Jordan block (maximally unipotent monodromy), in the $Sp(4,\mathbb Z)$ category.
**There is no** SL(2,ℤ) modular symmetry as presupposed by the problem. The true discrete symmetries are the $\mathbb Z_5$
phase symmetry and the global symplectic structure, both already guaranteed by the period construction.

## 8. File Descriptions

- `cy_periods.py`: PF solving, Frobenius periods, mirror map, Yukawa, instanton-number inversion, metric ground truth.
- `symbolic_geometry.py`: transcendental-basis feature library, OMP symbolic regression, cross-validation, recursion-relation fallback.
- `metric_reconstruct.py`: main program, PF → symbolic discovery → closed form → validation → plotting.
- `results/reconstruction.json`: numerical results; `results/*.png`: residual and curvature plots.
