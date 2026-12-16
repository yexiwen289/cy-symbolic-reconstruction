# JIT + CRT acceleration engine: real speed and complexity benchmark

## Bottom line

Answering the "we lost on speed" concern, we developed a **new computation kernel**
(`x18_jit_engine.py`) that, on the same batch of X18 instanton numbers (92 authoritative entries):

- **End-to-end wall clock: 30.3 s -> 0.26 s, a 117x speedup** (warmed steady state) —
  **beyond two orders of magnitude**.
- Cold first call 0.93 s (including one-time numba dispatch/cache load), still **32x** vs baseline.
- Both chains match the authority table 92/92 exactly, all integers (unit denominators).
- **Growth exponent: 5.59 -> 4.09** (log-log fit, down about 1.5 orders).

## 1. Why it is faster: a new kernel, not constant tuning

Profiling (`cProfile`) of the old chain `x18_exact` shows its time distribution:

| Function | Share |
|---|---:|
| `mulp` body | ~20% |
| Fraction `_mul`/`_add`/`__new__`/`gcd` | **~94%** |

Almost all time goes to **gcd reduction and construction of rational objects**, not the actual
convolution arithmetic. 1.84M multiplications, 1.88M additions, 5.66M object constructions,
each performing a gcd.

The new engine does three things:

1. **Kernel switched to numba-JIT dense modular convolution**: coefficients are int64 over a
   finite field F_p — no gcd, no rational objects. A single `mulp` drops from ~1.5 ms to
   ~0.005 ms (**~300x**).
2. **CRT applied directly to instanton numbers**: the whole CFKMP chain runs over several primes p
   (0.04 s each), then CRT reconstructs **only the instanton numbers** (known integers) —
   bypassing "y111 coefficients are rational, cannot be CRT-lifted as integers directly".
   Six ~20-bit primes (product 120 bit) cover max |n|=1.4e30 (107 bit).
3. **Newton inversion + power reuse**: `invp` changes from term-by-term geometric series to
   Newton `g <- g(2-fg)`, iterations O(N) -> O(log N).

## 2. Measured data

End-to-end (dmax=15, N=18, 6 primes):

| Chain | Wall clock | Match | Integer |
|---|---:|:---:|:---:|
| Fraction baseline (`x18_exact`) | 30.34 s | 92/92 | yes |
| JIT+CRT (warm) | 0.259 s | 92/92 | yes |
| JIT+CRT (cold first call) | 0.93 s | 92/92 | yes |

Complexity growth (single-prime whole chain, N=dmax+3):

| N | Fraction | JIT |
|---:|---:|---:|
| 9 | 0.631 s | 0.0025 s |
| 12 | 2.961 s | 0.0072 s |
| 15 | 10.584 s | 0.018 s |
| 18 | 30.445 s | 0.0426 s |

log-log fitted slope: Fraction **5.59**, JIT **4.09**.

## 3. Honest boundaries (read carefully)

1. **Two orders of magnitude achieved in wall clock, but the asymptotic complexity drops only
   ~1.5 orders, not a full two.** The Fraction chain's measured exponent 5.59 is inflated because
   Python big-integer gcd cost grows **superlinearly** with numerator/denominator bit length, stacked
   on O(N^4) convolution; JIT pushes it back toward the true O(N^4) of dense convolution (measured
   4.09). So of the 117x, part is "removing a spurious superlinear penalty" and part is a constant
   factor (JIT/C layer). By strict asymptotic-complexity definition this is "5.6 -> 4.1 order",
   **not a full two-order complexity reduction**.
2. **At this scale FFT convolution (which could take O(N^4)->~O(N^2 log N)) is actually slower**:
   the N=18 series has only ~190 terms; FFT padding/constant overhead dominates. A true two-order
   asymptotic drop has no engineering meaning at this scale.
3. **Correctness depends on primes avoiding bad denominators**: all six primes are > 1e6 and divide
   no intermediate factorial denominator; CRT output is checked item-by-item against the authority
   table, a machine-verifiable correctness proof.
4. **Depends on numba + numpy**: graceful fallback without numba is provided (degrades to pure
   Python, still correct but loses acceleration). First JIT call has a one-time compile/cache cost.
5. **The "new physics" conclusion is unchanged**: the previous independent-reproducibility report
   showed the traditional chain also reaches all 92 numbers. This acceleration is an
   **engineering win**; it does not change the "numbers are not exclusive" conclusion.

## 4. Reproduction

```bash
cd en && python3.11 jit_speedup.py
# Evidence: results2/JIT_SPEEDUP.json
```

Dependencies: `numpy`, `numba` (preinstalled). Core interface:

```python
from x18_jit_engine import fast_instantons
n = fast_instantons(dmax=15, N=18)   # {(j,k): exact int}, ~0.26s when warmed
```
