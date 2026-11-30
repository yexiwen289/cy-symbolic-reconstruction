# Relation search for the X18 instanton numbers: an honest negative report

## Question

Do the new instanton numbers satisfy an independent equation that would allow bypassing the PF/GKZ pipeline?

## Conclusion

No. The negative conclusion is unchanged after extending the data from 38 to **92 new numbers** ($8\le j+k\le15$).

| Candidate | Result |
|---|---|
| Constant-coefficient linear recurrence | 10/10 sequences fail out of sample |
| P-recursive / D-finite fingerprint ($r\le3,d\le3$) | 0/9 pass out of sample |
| Asymptotic exponential law | In-sample rms 0.578; out-of-sample multiplicative error ~8.7×, max ~3000× |
| Symmetry $n_{j,k}=n_{k,j}$ | 5 equal pairs, 64 unequal pairs |

The only strictly valid “equation” is the definition:

$$C_{ttt}=\frac{4}{27}+\sum_{j,k}\frac{j^3 q_1^j q_2^k}{1-q_1^j q_2^k}$$

with $n_{j,k}$ its Möbius-inversion coefficients. This is a definition, not a discovery.

## New evidence (2026-11-30)

- Majorant upper bounds reach $j+k\le25$, but they are ~50 orders looser than Padé estimates; they are bounds, not equations.
- Exact-Fraction Padé extrapolation converges for fixed-j sequences and diverges for fixed-k sequences with $k\ge2$. This is further evidence against a simple universal recurrence.

Delivering a rigorous “no” is part of the result.
