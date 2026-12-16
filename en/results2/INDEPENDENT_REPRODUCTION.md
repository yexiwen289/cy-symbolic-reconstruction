# Independent reproducibility & speed benchmark: can the traditional method reach our position?

**Bottom line: yes.** A chain completely independent of our method core, with zero instanton input
and pure Fraction arithmetic, hits all 92 "new numbers" at dmax=15. The user's concern is confirmed.

The genus-0 instanton numbers of X18(1,1,1,6,9). CFKMP 1994 Table 7.1 stops at j+k<=7;
our earlier claimed new result was the 92 integers for j+k=8..15 (authoritative table
`x18_new_instantons.json`). To judge exclusivity and speed, three mutually independent chains
compute from zero instanton input at the same dmax, align item-by-item against the authority table,
and time the two stages (y111 generation vs inversion) separately.

Three chains (each cold-started in an independent subprocess to avoid global precision contamination):

| Chain | Inversion mechanism | Datatype | Uses our method core |
|---|---|---|---|
| Traditional `gkz_two_param` | charges -> GKZ Frobenius -> CFKMP Yukawa -> bivariate Moebius | pure Fraction | No |
| Coefficient solve `sr_coefficient_solver` | GKZ y111 -> anchored linear system `lu_solve` | mpmath 80 dps | Yes |
| X18 exact `x18_exact` | y111 -> bivariate Moebius | pure Fraction | No |

## Measured results (wall-clock, dmax=15, N=18, single cold start)

| Chain | y111 gen | inversion | end-to-end | matches table | all integer |
|---|---:|---:|---:|:---:|:---:|
| Traditional (pure Fraction, zero instanton input) | 30.8 s | **0.001 s** | **30.8 s** | 92/92 | yes |
| Coefficient solve (our method core) | 35.1 s | 2.08 s | **37.2 s** | 92/92 | yes |
| X18 exact (pure Fraction) | 28.9 s | **0.001 s** | **28.9 s** | 92/92 | yes |

(Two rounds; values stable within +/-7%; each round cold-starts a fresh subprocess.)

## Honest conclusions

**1) Result layer: the new numbers are not exclusive. The concern holds.**
The most traditional pure-Fraction chain — from charges, zero instanton input,
GKZ -> CFKMP -> bivariate Moebius — **independently hits all 92/92 "new numbers"**.
This shows the literature stopping at j+k<=7 was a 1994 compute/space limit, not a method limit;
with exact arithmetic and a modern CPU, 30 seconds reaches j+k=15. Anyone who correctly
implements CFKMP Yukawa + Moebius inversion gets the same numbers. So the claim "we discovered
new physics / new numbers" does **not** hold empirically.

**2) Speed layer: our method core is the slowest; we did not win on engineering either.**
- In inversion alone, our coefficient-domain `lu_solve` (2.08 s, mpmath 80 dps floating point)
  is **~2000x slower** than pure-Fraction Moebius inversion (0.001 s). Moebius inversion is an
  O(d^2) exact rational operation — fast and exact. Rewriting inversion as "anchored-basis linear
  identification" then `lu_solve` requires building and decomposing a 120x120 high-precision matrix:
  a net negative optimization that also adds a floating-precision dependency (80 dps required).
- The real end-to-end bottleneck is y111 generation (~29-35 s); all three chains stall here —
  this is the cost of the GKZ Frobenius series chain, unrelated to our method, and we cannot speed it up here.
- End-to-end ranking: X18 exact 28.9 s ~ traditional 30.8 s < our coefficient solve 37.2 s.

**3) What value remains?** Honestly: **engineering and framework**, not new physics or a faster algorithm:
- `sr_coefficient_solver.py`'s own docstring already admits "mathematically equivalent to Moebius
  inversion, not a new physical formula"; packaging inversion as linear identification is a speed regression.
- What stands up is the **input-extensibility framework** (11 input types, 10 solvable, global topology
  skipped per 4C), the **general two-parameter engine** (arbitrary legal charges, illegal rejected),
  the **zero-float Fraction exact path**, and the bilingual/reproducible/zero-orphan-DAG engineering assets.
  These are a reconstruction framework that "accepts different information sources and verifies exactly",
  not "computes faster" or "computes numbers nobody else can".

## Recommendations

- If the paper claims "new physics" or "faster method", this benchmark **falsifies both**; narrow accordingly.
- Defensible claim: a portable, input-adaptive, exactly verifiable reconstruction framework; the new
  numbers should be phrased as "recomputed and confirmed/extended to j+k<=15 with this framework",
  not "first discovered".
- The only effective engineering speedup is accelerating **y111 generation** (GKZ series factorial/binomial
  precomputation, CRT parallelism, truncation-order optimization), not linear-algebra packaging in inversion.

## Reproduction

```bash
cd en && python3.11 independent_reproduction.py
# Same in zh/; evidence goes to each results2/INDEPENDENT_REPRODUCTION.json
```
