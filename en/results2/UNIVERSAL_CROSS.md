# Universal Cross-Constraint (UCC): Generalizing the Main Engine's Three-Channel Cross-Check to Arbitrary Moduli Spaces

## 1 Motivation: one constraint is not enough

The previous discovery (UCIC, `UNIVERSAL_CONSTRAINT.md`) gave only **one** universal constraint: divisor covering + Möbius integrality. But the main engine is not anchored by a single equation; it uses three channels with **different target quantities sharing the same GV numbers**:

| Main-engine channel | Target | Composite basis |
|---|---|---|
| CH1 HAE | `e^{-K}` | `Li3/(2π³) + u·Li2/π²` |
| CH2 DVV | `C_{111}` | `a³·q/(1-q)` |
| CH3 DVV | `C_{112}` | `a²b·q/(1-q)` |
| CH0 free control | same as CH2 | Fourier monomials with the geometric lock removed |

The essence of cross-checking is not "three equations" itself, but this structure: **multiple channels independently recover the same unknown → pointwise comparison → negative control quantifying the value of locking**. We rebuilt that structure at the universal layer and obtained more cross-check capabilities than the main engine.

## 2 Decisive prerequisite: convention determination

Two covering conventions coexist in the repository; choosing wrongly destroys the cross-check. Comparison cell-by-cell against the real `x18_exact.yukawa111` and the inverted `n`:

| Coefficient key | real y111 | gcd covering | 2D-divisibility covering |
|---|---|---|---|
| (1,1) | −1080 | −1080 ★ | −1080 ★ |
| (2,1) | 1146960 | 1146960 ★ | 1145880 |
| (1,2) | 2700 | 2700 ★ | 1620 |
| (2,2) | −4597560 | −4597560 ★ | −3447900 |
| (3,3) | −24661342080 | −24661342080 ★ | −19151437392 |

**Conclusion: the real convention is gcd covering, not 2D divisibility.** The 2D-divisibility form in `cy_periods2.yukawa_lambert` is only valid for the sampling-domain approximation model and cannot serve as the exact cross-check skeleton.

## 3 The UCC law

Write the moduli representation as `R=(r, n)`, where `r=h^{1,1}` and `n=complex dimension = Yukawa tensor rank`.

**Channel family**: every non-negative multi-index `α=(α₁,…,αᵣ)` with `|α|=n` defines a channel; the number of channels is

```
N_channel = C(r+n−1, n)
```

CY3 two-parameter `(r,n)=(2,3)` has exactly 4: `α=(3,0),(2,1),(1,2),(0,3)`, corresponding to `C111/C112/C122/C222`. These share tensor components with the main engine, but require neither DVV nor prepotential here.

**gcd covering forward** (`W_α(vec)=Π vec_i^{α_i}`, homogeneous degree `n`):

```
c^{(alpha)}_vec = sum_{m | gcd(vec)} W_alpha(vec/m) * n_{vec/m}
```

**Inversion** (immediate from `sum_{m|d} mu(m)=[d=1]`, exact over `Fraction`, zero floating point):

```
n_vec = (1 / W_alpha(vec)) * sum_{m | gcd(vec)} mu(m) * c^{(alpha)}_{vec/m}
```

## 4 Five cross-check capabilities

| # | Capability | Mechanism | X18 measurement |
|---|---|---|---|
| 1 | Cross consistency | each channel's independent inversion must return the same `n` | 4 channels pointwise identical, 66 keys all pass |
| 2 | Constructive integrality | inversion numerator divisible by `W_α(vec)` | 0 non-integers |
| 3 | **Corruption localization** | corrupt one cell of one channel -> anomaly only in that channel | corrupt `C122` at `(3,2)` -> exactly 1 affected key localized; other three channels clean |
| 4 | **Channel identity recovery** | invert one channel with wrong weights -> non-integers/mismatch | test `C122 (α=(1,2))`: correct weight matches 28/28; the other three weights give 1/4/9 non-integers and only 4 accidental matches each |
| 5 | Negative control | remove gcd geometric lock -> extra Fourier terms from covering depth | 21 drifting keys, quantifying the value of equation locking |

Capabilities 3 and 4 are absent from the main engine: the main engine only compares consistency, while UCC can additionally **locate which channel was corrupted** and **recover a channel's unknown tensor weight**.

## 5 Verification matrix

- **Synthetic self-test**: `CY3_h11_2`, 4 channels, 21 keys; integrality / cross / recovery / localization / identity all PASS.
- **Real X18**: `--real`, 4 channels, 28 keys, all PASS; `n_{2,1}=143370` identical across all four channels.
- **Key control experiment** (testing `C112, α=(2,1)` separately): inverting with `W(3,0)` gives 7/36 non-integers; `W(1,2)` gives 3/36; `W(0,3)` gives 8/36; only the correct `W(2,1)` gives 0 non-integers and 36/36 matches.
- **Bilingual pipeline**: `unified_pipeline.py` expanded from 9 to **10 stages**, adding `S9_universal_cross` consuming S2's real instanton numbers; both zh and en pass all 10 stages; `unified_pipeline.py` / `universal_cross.py` / `universal_constraint.py` / `universal_real_verify.py` are token-identical (3215/1750/2479/771).
- **Representation sensitivity**: `CY3_h11_2` gives 4 channels PASS; `CY3_h11_1` and `CY4_h11_1` have 1 channel and honestly report `DEGENERATE` rather than faking a cross-check pass.

## 6 Point-by-point comparison with the main engine

| Main engine | UCC universal layer |
|---|---|
| CH1/CH2/CH3 three target quantities | `α` channel family, count `C(r+n−1,n)` |
| Shared `n_{a,b}` | Shared `n_vec` |
| Pointwise cross comparison | Cross consistency + truth recovery |
| CH0 free control | Fourier control with gcd lock removed |
| (none) | Corruption localization, channel identity recovery (new) |
| Bound to CY3 special geometry | Only gcd covering + Möbius, independent of specific GKZ |
| Sampling-domain `lstsq` numerics | Exact `Fraction`, zero floating point |

## 7 Honest boundaries

1. **Cross-check power grows with `h^{1,1}`**: for `r=1` the channel count = 1 and cross-check structurally degenerates to a single channel; this is not a data-volume issue — adding sampling points cannot create a second channel.
2. **Curve classes with zero components have reduced cross degree**: e.g. `(a,0)` only activates channels with `α₂=0`.
3. **Channel data is forward-generated**: the four channels' `c^{(α)}` are constructed forward from the same `n`, in the same family as `x18_exact`'s `crosscheck_reconstruction`; this is a **cross-consistency test**, not four independent experiments. Real `C112/C122/C222` require separate GKZ extraction to upgrade to independent experiments.
4. **Conventions must not be mixed**: the 2D-divisibility and gcd conventions give different `c`; cross-checks must be unified on the gcd convention.
5. **The weight exponent remains a topological input**: UCC tests self-consistency under a given representation; it does not claim to uniquely recover `n` from pure data, consistent with UCIC's F3 boundary.

## 8 Landing point for the next paper

The main engine's three cross-checks are redundancy **inside special geometry**; UCC lifts this to redundancy **over the moduli representation space**: given `(r,n)`, the channel count is automatic, and cross consistency, corruption localization and identity recovery all follow from gcd covering + Möbius structure without citing any specific CY's GKZ details. This makes "one extra parameter specifying the moduli representation" more than an interface change — cross-check capability genuinely varies with the parameter.

What remains for an independent paper is boundary 3: independently extract real `C112/C122/C222` coefficients from GKZ to upgrade the self-consistency test into a multi-experiment cross-check. Until then, the correct phrasing is "a universal cross-check skeleton and its self-consistency", not "independent experimental verification".

---

Reproduction:

```bash
cd en && python3.11 universal_cross.py --real --dmax 8 --json /tmp/ucc.json
cd en && python3.11 unified_pipeline.py --moduli CY3_h11_2
```

Artifacts: `results2/UNIVERSAL_CROSS.json` (if generated), `pipeline_artifacts/universal_cross.json`; the upstream single-channel version is `UNIVERSAL_CONSTRAINT.md`.
