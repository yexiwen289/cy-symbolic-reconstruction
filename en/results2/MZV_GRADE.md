# MZV Grading and Level Collapse Verification

## Summary

- Lemma 3 (polygamma identity): hold, 15 checks
- Theorem 6 (zeta(k) coefficient = (-1)^k (k-1)! p_k): hold, 60 checks
- Theorem 7 (level collapse): hold, 7 values of n

## Theorem 7 Power-Moment Details

| n | p_1..p_{n-1} | p_n | (-1)^n n! | holds |
|---|---|---|---|---|
| 2 | 0 | 2 | 2 | yes |
| 3 | 0, 0 | -6 | -6 | yes |
| 4 | 0, 0, 0 | 24 | 24 | yes |
| 5 | 0, 0, 0, 0 | -120 | -120 | yes |
| 6 | 0, 0, 0, 0, 0 | 720 | 720 | yes |
| 7 | 0, 0, 0, 0, 0, 0 | -5040 | -5040 | yes |
| 8 | 0, 0, 0, 0, 0, 0, 0 | 40320 | 40320 | yes |
