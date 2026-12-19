# Hidden isomorphism / duality fingerprint scan - audit log

Protocol S1-S8; Fraction / integers throughout, zero float in the main verdict.
Finite scan (d<=6, k<=12), **must not be stated as a universal theorem**.

| Step | Command | Input hash | Output file | Output hash | Verdict | Detail |
|---|---|---|---|---|---|---|
| S1-S2 | `python3.11 hidden_iso.py` | 3488080124a443b3 | S1_S2_period_coeffs.json | e55aa668c461fd26 | PASS | 209 single charges: Fraction coefficients + canonical charge |
| S2 | `python3.11 hidden_iso.py` | 3488080124a443b3 | S2_identifiability.json | 857fa7cfc8759b89 | PASS | identifiability True |
| S3-S5 | `python3.11 hidden_iso.py` | 3488080124a443b3 | S3_S4_S5_records.json | 273f1ce8b70ae461 | PASS | 219 records, KMAX=12 |
| S6-S7 | `python3.11 hidden_iso.py` | 3488080124a443b3 | S6_pairwise.json | 22ebfaf53140b515 | PASS | spectrum matches 744 (TRIVIAL 744, nontrivial 0); filter levels 3; kernels 3 |
| S6c | `python3.11 hidden_iso.py --collapse` | 3488080124a443b3 | collapse_families.json | f92d7707bf269894 | PASS | 3 non-binomial collapse families |
| NEG | `python3.11 hidden_iso.py --negative` | 3488080124a443b3 | negative_control.json | d9347f50ac1fbeba | PASS | 0 false positives |
| S8 | `python3.11 hidden_iso.py` | 3488080124a443b3 | candidate_pairs.json | 3c44521d36fcf632 | PASS | 0 candidates (TRIVIAL removed) |
| RED | `python3.11 hidden_iso.py --red` | 3488080124a443b3 | instanton_red.json | 5ab10e401a039622 | RED | 7 families with non-integer instantons |
| AST | `python3.11 hidden_iso.py --ast` | 3488080124a443b3 | ast_isomorph.json | f3dce4644cbaa999 | PASS | ZH/EN AST isomorphism True |

## RED items (reported as-is, not explained)

Legal double families with non-integer instanton numbers are listed in `instanton_red.json`; physical interpretation is left to the PI.

## Reproduction

```bash
cd en && python3.11 hidden_iso.py            # main scan S1-S8
cd en && python3.11 hidden_iso.py --red      # instanton RED check (JKMAX=12)
cd en && python3.11 hidden_iso.py --negative # negative control
```
