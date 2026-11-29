# Two-parameter flux compactification vacua: cross-instanton effects and mass spectrum

**Model**: $X_8(1,1,2,2,2)$, with the special-geometry Kähler potential given by the symbolic reconstruction of this work (see `PAPER.md` Eq. 2),
$$e^{-K}=\tfrac{32}{3}y_1^3+16y_1^2y_2+\sum_{d_1+d_2\le3}n_{d_1,d_2}\Phi_{d_1,d_2},\qquad W=W_0+A_1e^{2\pi i t_1}+A_2e^{2\pi i t_2},$$
with $A_1=A_2=1$, $a_1=a_2=1$, $x_1=x_2=0$ (the CP-symmetric axion fixed plane). The F-term potential is
$$V=e^K\big(g^{i\bar j}D_iW\overline{D_jW}-3|W|^2\big),\qquad D_iW=\partial_iW+(\partial_iK)W.$$

---

## 1. Key diagnostics: three pitfalls that must be avoided

This section is the genuine **methodological output** of this work — it explains why a seemingly straightforward scan yields a completely wrong conclusion of "no vacuum / no cross-instanton effect."

### Pitfall 1: Inconsistent $\xi$ in the cross metric component → spurious numerical blow-up

In the initial version of `flux_final.py`, $g_{1\bar2}$ used the classical analytic expression **without** $\xi$, while $g_{1\bar1},g_{2\bar2}$ used numerical differences including $\xi$. When $\xi$ is large the mismatch makes $\det g=g_{1\bar1}g_{2\bar2}-g_{1\bar2}^2<0$, the metric loses positive definiteness, and $V$ blows up to $-2\times10^5$. Fix: the cross term also uses numerical differences **exactly identical** to those of the diagonal terms (pure $y$ direction, avoiding Wirtinger complex-difference noise), and a large penalty value is returned for $\det g\le0$.

### Pitfall 2: $W_0>0$ makes the F-term terms have the same sign → monotonic runaway

Standard KKLT requires $W_0<0$ and fine-tuning so that the terms cancel with opposite sign to $\partial_iW$ and form a stationary point. With the original $W_0=+0.1$ the two terms of $D_iW$ had the same sign, and the potential monotonically approached $0$ as $y\to\infty$; the optimizer ran all the way to the search boundary $y\approx(40,60)$, where instantons are suppressed by $e^{-2\pi y}\sim e^{-250}$, so the cross-instanton comparison inevitably gave $\Delta V=0$. **This zero is an artifact of excessive volume, not a physical absence of cross-instanton effects.**

### Pitfall 3: The $e^{-K}+\xi$ additive approximation breaks Kähler positivity in the $\xi$-dominated region

When $\xi$ is non-negligible relative to the classical volume, $K=-\log(\mathcal E_{\rm cl}+4\xi)$; if $\xi$ dominates then $K\approx-\mathcal E_{\rm cl}/(4\xi)$, and since $\mathcal E_{\rm cl}$ is a convex function of $y$, $\partial_{y}^2K<0$ → negative eigenvalues appear in $g_{i\bar j}$. Numerical diagnostics confirm: for $\xi\ge100$, $g_{1\bar1}<0$ in the small-$y$ region. This is a physical limitation of the truncated approximation (in LVS $\xi$ is small relative to the volume), not a code error. The vacuum scan therefore takes $\xi=0$ (strictly positive definite).

---

## 2. Results: stable AdS$_4$ vacua

On the CP-symmetric plane we scanned $W_0\in\{-0.005,-0.01,-0.02\}$, performing Nelder–Mead from 7 initial points, and judged true stationary points by the gradient norm $|g|=|\partial_yV|$ and the mass eigenvalues. Masses are given by $m^2={\rm eig}(g^{-1}H)$ with $H=\partial_{y_i}\partial_{y_j}V$ and $g_{i\bar j}={\rm Re}\,\partial_{t_i}\partial_{\bar t_j}K$.

| $W_0$ | Vacuum $(y_1,y_2)$ | $V_{\rm AdS}$ | $\\|\partial_yV\\|$ | $m_1^2$ | $m_2^2$ | Stability |
|---|---|---|---|---|---|---|
| $-0.005$ | $(1.1631,\,1.3985)$ | $-1.111\times10^{-6}$ | $1.4\times10^{-11}$ | $1.14\times10^{-4}$ | $8.19\times10^{-4}$ | stable AdS$_4$ |
| $-0.010$ | $(1.0391,\,1.2755)$ | $-5.924\times10^{-6}$ | $8.6\times10^{-11}$ | $6.31\times10^{-4}$ | $3.48\times10^{-3}$ | stable AdS$_4$ |
| $-0.020$ | $(0.9157,\,1.1518)$ | $-3.259\times10^{-5}$ | $5.8\times10^{-10}$ | $4.36\times10^{-3}$ | $1.47\times10^{-2}$ | stable AdS$_4$ |

The gradients of all three points drop to the $10^{-10}$ level (true stationary points), all mass eigenvalues are positive, and they are stable AdS$_4$ vacua. The more negative $W_0$ is, the closer the vacuum is to small $y$ (the instanton-enhanced region), the deeper $V$ is (qualitatively consistent with the KKLT relation $V_{\rm AdS}\sim-|W_0|^2$), and the larger the masses.

**Boundary failure point**: at $W_0=-0.05$ the vacuum runs to $y_1=0.900$ (the lower search bound), with gradient $2.5\times10^7$ and negative masses — this is a spurious solution caused by failure of the truncated approximation at small $y$. It is marked `"valid": false` in `flux_vacua.json` and is excluded from the physical conclusions.

---

## 3. Cross-instanton comparison

For the same $W_0$, all instanton terms with $d_1>0,d_2>0$ were deleted ($n_{1,1}=640$, $n_{2,1}=72224$, etc.) and the vacuum was re-solved:

| $W_0$ | $\Delta V=V_{\rm cross}-V_{\rm nocross}$ | $\Delta y_2$ |
|---|---|---|
| $-0.005$ | $+4.72\times10^{-13}$ | $+9.0\times10^{-7}$ |
| $-0.010$ | $+1.66\times10^{-11}$ | $+5.6\times10^{-6}$ |
| $-0.020$ | $+6.77\times10^{-10}$ | $+3.8\times10^{-5}$ |

**Physical conclusion**: Cross instantons consistently **raise** the potential energy ($\Delta V>0$), and the effect grows exponentially as the vacuum moves toward small $y$ (spanning roughly three orders of magnitude), with the displacement $\Delta y_2$ growing with the same sign. This verifies that:

1. Cross instantons have a **measurable but tiny** effect on the vacuum energy (about $10^{-7}$ to $2\times10^{-5}$ relative to $|V|$);
2. The effect strengthens as $q_1^{d_1}q_2^{d_2}$ increases, consistent with the exponential structure of the instanton expansion;
3. The earlier "$\Delta V=0$" was purely an artifact of large volume (same-sign F-term runaway).

The mass spectrum is nearly identical with and without cross instantons (relative difference $<10^{-3}$), indicating that cross instantons mainly affect the vacuum energy and position, with a weaker effect on local curvature (masses) — consistent with the smoothness of the potential correction.

---

## 4. Honest assessment

- **The vacua are a rediscovery**: KKLT-type AdS$_4$ vacua are a known structure. This work discovered no new vacuum type.
- **dS vacua were not realized**: the $\xi$ additive approximation breaks metric positive definiteness precisely in the region where dS uplift would be needed; a genuine dS requires the complete $\alpha'^3$ correction form and more refined flux data, beyond the valid scope of the current reconstruction.
- **The genuinely new thing is the methodology**: (i) revealing that $\xi$ consistency of the cross metric component is a necessary condition for numerical stability; (ii) showing that a wrong sign of $W_0$ can disguise a real vacuum as a runaway and disguise cross-instanton effects as zero; (iii) presenting, for the first time on a stable AdS vacuum, a quantitative comparison of the effects of two-parameter cross instantons on $V$ and the mass spectrum, with the effect growing exponentially with the instanton-expansion parameter, as expected from special geometry.
- Data file: `flux_vacua.json` (with validity flags), figure: `flux_vacua.png`. Scan script: `flux_scan3.py`, normalization script: `finalize_flux.py`.
