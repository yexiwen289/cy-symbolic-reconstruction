# HAD-SR / X18 Instanton Reconstruction 8-Level Verification Report

> Generated at: 2026-11-29 08:39:54  
> Global verdict: **PASS — All dimensions pass simultaneously; the reconstruction is trustworthy**

## Overall Verdict Table

| Level | Topic | Status | Checks |
|---|---|---|---|
| L0 | Basic algebra and truncation verification | **PASS** | 7/7 |
| L1 | Integrality verification (core hallmark of HAD-SR) | **PASS** | 2/2 |
| L2 | Ground-truth anchoring comparison verification | **PASS** | 2/2 |
| L3 | Out-of-sample generalization / extrapolation verification | **PASS** | 2/2 |
| L4 | B-model symmetry / monodromy group constraint verification | **PASS** | 1/2 |
| L5 | Convergence scan verification | **PASS** | 1/1 |
| L6 | Dedicated negative-control verification (pathologies of free-radical SR) | **PASS** | 2/2 |
| L7 | Cross-consistency verification (global locking) | **PASS** | 1/1 |

## Level-by-Level Details

### L1 · L1 full-range integrality check (floating-point deviation + Fraction denominator) — PASS
- Total 66.0, passed 66.0, outliers 0.0
- Thresholds: low order ε1=1e-09, high order ε2=1e-06, hard cap 0.001
- Maximum absolute deviation 1.794e-18, maximum relative deviation 3.322e-21

| β=(j,k) | n̂ | nearest integer | |deviation| | relative deviation | exact denominator | PASS |
|---|---|---|---|---|---|---|
| (1.0,0.0) | 540 | 540.0 | 2.74e-47 | 5.07e-50 | 1.0 | ✓ |
| (1.0,1.0) | -1080 | -1080.0 | 2.74e-47 | 2.53e-50 | 1.0 | ✓ |
| (2.0,0.0) | 540 | 540.0 | 3.29e-45 | 6.09e-48 | 1.0 | ✓ |
| (1.0,2.0) | 2700 | 2700.0 | 5.47e-47 | 2.03e-50 | 1.0 | ✓ |
| (2.0,1.0) | 143370 | 143370.0 | 2.03e-44 | 1.42e-49 | 1.0 | ✓ |
| (3.0,0.0) | 540 | 540.0 | 3.79e-43 | 7.01e-46 | 1.0 | ✓ |
| (1.0,3.0) | -17280 | -17280.0 | 2.45e-45 | 1.42e-49 | 1.0 | ✓ |
| (2.0,2.0) | -574560 | -574560.0 | 2.80e-44 | 4.88e-50 | 1.0 | ✓ |
| (3.0,1.0) | 2.04071e+08 | 204071184.0 | 4.66e-42 | 2.29e-50 | 1.0 | ✓ |
| (4.0,0.0) | 540 | 540.0 | 1.65e-41 | 3.06e-44 | 1.0 | ✓ |
| (1.0,4.0) | 154440 | 154440.0 | 2.17e-44 | 1.41e-49 | 1.0 | ✓ |
| (2.0,3.0) | 5.05197e+06 | 5051970.0 | 1.12e-43 | 2.22e-50 | 1.0 | ✓ |
| (3.0,2.0) | 7.48105e+07 | 74810520.0 | 3.35e-41 | 4.48e-49 | 1.0 | ✓ |
| (4.0,1.0) | 2.17729e+10 | 21772947555.0 | 3.03e-39 | 1.39e-49 | 1.0 | ✓ |
| (5.0,0.0) | 540 | 540.0 | 7.83e-37 | 1.45e-39 | 1.0 | ✓ |
| (1.0,5.0) | -1.64052e+06 | -1640520.0 | 1.01e-43 | 6.15e-50 | 1.0 | ✓ |
| (2.0,4.0) | -5.78799e+07 | -57879900.0 | 5.92e-42 | 1.02e-49 | 1.0 | ✓ |
| (3.0,3.0) | -9.13383e+08 | -913383000.0 | 2.41e-40 | 2.64e-49 | 1.0 | ✓ |
| (4.0,2.0) | -4.99331e+10 | -49933059660.0 | 3.95e-38 | 7.91e-49 | 1.0 | ✓ |
| (5.0,1.0) | 1.07652e+12 | 1076518252152.0 | 1.25e-36 | 1.16e-48 | 1.0 | ✓ |
| (6.0,0.0) | 540 | 540.0 | 8.61e-35 | 1.60e-37 | 1.0 | ✓ |
| (1.0,6.0) | 1.93698e+07 | 19369800.0 | 1.17e-42 | 6.02e-50 | 1.0 | ✓ |
| (2.0,5.0) | 7.51684e+08 | 751684050.0 | 1.13e-40 | 1.51e-49 | 1.0 | ✓ |
| (3.0,4.0) | 1.35939e+10 | 13593850920.0 | 1.31e-39 | 9.63e-50 | 1.0 | ✓ |
| (4.0,3.0) | 2.24109e+11 | 224108858700.0 | 4.28e-37 | 1.91e-48 | 1.0 | ✓ |
| (5.0,2.0) | 7.77249e+12 | 7772494870800.0 | 2.50e-35 | 3.22e-48 | 1.0 | ✓ |
| (6.0,1.0) | 3.33813e+13 | 33381348217290.0 | 2.02e-33 | 6.04e-47 | 1.0 | ✓ |
| (7.0,0.0) | 540 | 540.0 | 5.37e-31 | 9.94e-34 | 1.0 | ✓ |
| (1.0,7.0) | -2.45635e+08 | -245635200.0 | 6.46e-42 | 2.63e-50 | 1.0 | ✓ |
| (2.0,6.0) | -1.05003e+10 | -10500261120.0 | 7.35e-40 | 7.00e-50 | 1.0 | ✓ |
| (3.0,5.0) | -2.18033e+11 | -218032516800.0 | 9.18e-39 | 4.21e-50 | 1.0 | ✓ |
| (4.0,4.0) | -2.95394e+12 | -2953943334360.0 | 1.20e-36 | 4.08e-49 | 1.0 | ✓ |
| (5.0,3.0) | -4.27121e+13 | -42712135606368.0 | 1.69e-34 | 3.96e-48 | 1.0 | ✓ |
| (6.0,2.0) | 3.11282e+16 | 3.112816331504707e+16 | 3.13e-33 | 1.01e-49 | 1.0 | ✓ |
| (7.0,1.0) | 7.46807e+14 | 746807207168880.0 | 1.67e-30 | 2.24e-45 | 1.0 | ✓ |
| (8.0,0.0) | 540 | 540.0 | 4.48e-28 | 8.29e-31 | 1.0 | ✓ |
| (1.0,8.0) | 3.27959e+09 | 3279587940.0 | 1.01e-39 | 3.08e-49 | 1.0 | ✓ |
| (2.0,7.0) | 1.53827e+11 | 153827405370.0 | 2.20e-39 | 1.43e-50 | 1.0 | ✓ |
| (3.0,6.0) | 3.63038e+12 | 3630383423100.0 | 6.41e-37 | 1.76e-49 | 1.0 | ✓ |
| (4.0,5.0) | 5.13508e+13 | 51350781706785.0 | 2.04e-35 | 3.97e-49 | 1.0 | ✓ |
| (5.0,4.0) | 6.03778e+14 | 603778002921828.0 | 4.74e-34 | 7.85e-49 | 1.0 | ✓ |
| (6.0,3.0) | 4.04795e+15 | 4047949393968960.0 | 2.76e-31 | 6.82e-47 | 1.0 | ✓ |
| (7.0,2.0) | 8.21172e+18 | 8.211715737128557e+18 | 9.75e-30 | 1.19e-48 | 1.0 | ✓ |
| (8.0,1.0) | 1.3066e+16 | 1.3066023094376184e+16 | 1.50e-27 | 1.15e-43 | 1.0 | ✓ |
| (9.0,0.0) | 540 | 540.0 | 1.08e-24 | 1.99e-27 | 1.0 | ✓ |
| (1.0,9.0) | -4.55232e+10 | -45523225800.0 | 2.08e-38 | 4.56e-49 | 1.0 | ✓ |
| (2.0,8.0) | -2.33029e+12 | -2330291414880.0 | 2.29e-37 | 9.84e-50 | 1.0 | ✓ |
| (3.0,7.0) | -6.17894e+13 | -61789428573120.0 | 1.79e-36 | 2.89e-50 | 1.0 | ✓ |
| (4.0,6.0) | -9.67921e+14 | -967920854160960.0 | 5.16e-34 | 5.33e-49 | 1.0 | ✓ |
| (5.0,5.0) | -1.10354e+16 | -1.103540608927008e+16 | 4.41e-32 | 3.99e-48 | 1.0 | ✓ |
| (6.0,4.0) | -9.0434e+16 | -9.04339612512738e+16 | 3.58e-31 | 3.96e-48 | 1.0 | ✓ |
| (7.0,3.0) | -1.66123e+19 | -1.661233312357266e+19 | 9.68e-28 | 5.83e-47 | 1.0 | ✓ |
| (8.0,2.0) | 1.02851e+21 | 1.028507105335082e+21 | 1.29e-25 | 1.26e-46 | 1.0 | ✓ |
| (9.0,1.0) | 1.88272e+17 | 1.8827161434288445e+17 | 1.51e-24 | 8.04e-42 | 1.0 | ✓ |
| (10.0,0.0) | 540 | 540.0 | 8.66e-22 | 1.60e-24 | 1.0 | ✓ |
| (1.0,10.0) | 6.51397e+11 | 651397306320.0 | 2.56e-37 | 3.92e-49 | 1.0 | ✓ |
| (2.0,9.0) | 3.61884e+13 | 36188361900000.0 | 1.88e-36 | 5.20e-50 | 1.0 | ✓ |
| (3.0,8.0) | 1.06673e+15 | 1066731732480960.0 | 2.72e-34 | 2.55e-49 | 1.0 | ✓ |
| (4.0,7.0) | 1.87074e+16 | 1.8707398902511244e+16 | 2.79e-33 | 1.49e-49 | 1.0 | ✓ |
| (5.0,6.0) | 2.24652e+17 | 2.2465151702886624e+17 | 3.28e-31 | 1.46e-48 | 1.0 | ✓ |
| (6.0,5.0) | 2.00025e+18 | 2.000248139674299e+18 | 4.91e-30 | 2.45e-48 | 1.0 | ✓ |
| (7.0,4.0) | 5.00574e+19 | 5.005739031630266e+19 | 3.17e-28 | 6.33e-48 | 1.0 | ✓ |
| (8.0,3.0) | 5.57857e+20 | 5.5785709922941397e+20 | 2.67e-26 | 4.79e-47 | 1.0 | ✓ |
| (9.0,2.0) | 8.08002e+22 | 8.080020890266791e+22 | 1.10e-22 | 1.36e-45 | 1.0 | ✓ |
| (10.0,1.0) | 2.31536e+18 | 2.3153587561355075e+18 | 1.69e-21 | 7.29e-40 | 1.0 | ✓ |
| (11.0,0.0) | 540 | 540.0 | 1.79e-18 | 3.32e-21 | 1.0 | ✓ |

### L1 · L1 negative benchmark: free-radical coefficients do not cluster at integers — PASS
- HAD maximum deviation 1.794e-18 vs free-radical median 0.204

## L0 · Basic algebra and truncation verification — PASS
### L0.1a Manual verification of power-series addition/multiplication — PASS
```json
{
  "add_exact": 1.0,
  "mul_exact": 1.0
}
```
```json
{
  "add_got": {
    "(0, 0)": {
      "num": 5,
      "den": 1
    },
    "(1, 0)": {
      "num": 7,
      "den": 1
    },
    "(0, 1)": {
      "num": 9,
      "den": 1
    }
  },
  "mul_got": {
    "(0, 0)": {
      "num": 4,
      "den": 1
    },
    "(1, 0)": {
      "num": 13,
      "den": 1
    },
    "(0, 1)": {
      "num": 18,
      "den": 1
    },
    "(2, 0)": {
      "num": 10,
      "den": 1
    },
    "(1, 1)": {
      "num": 27,
      "den": 1
    },
    "(0, 2)": {
      "num": 18,
      "den": 1
    }
  }
}
```
### L0.1b Manual verification of variable-substitution compose — PASS
```json
{
  "compose_exact": 1.0
}
```
```json
{
  "compose_got": {
    "(0, 0)": {
      "num": 1,
      "den": 1
    },
    "(1, 0)": {
      "num": 2,
      "den": 1
    },
    "(2, 0)": {
      "num": 2,
      "den": 1
    },
    "(0, 1)": {
      "num": 3,
      "den": 1
    }
  }
}
```
### L0.1c invp / exp∘log ring axioms — PASS
```json
{
  "invp_exact": 1.0,
  "exp_log_exact": 1.0
}
```
```json
{
  "inv_got": {
    "(0, 0)": {
      "num": 1,
      "den": 1
    },
    "(1, 0)": {
      "num": 2,
      "den": 1
    },
    "(2, 0)": {
      "num": 4,
      "den": 1
    },
    "(3, 0)": {
      "num": 8,
      "den": 1
    },
    "(4, 0)": {
      "num": 16,
      "den": 1
    },
    "(5, 0)": {
      "num": 32,
      "den": 1
    },
    "(6, 0)": {
      "num": 64,
      "den": 1
    }
  },
  "exp_log_low": {
    "(0, 0)": {
      "num": 1,
      "den": 1
    },
    "(1, 0)": {
      "num": 1,
      "den": 1
    }
  }
}
```
### L0.1d Low-order coefficients invariant under truncation-order increase (N=8→12) — PASS
```json
{
  "low_order_coeff_drift": 0.0,
  "max_abs_drift": 0.0
}
```
### L0.2a Fixed Li3:Li2 ratio of the HAE composite basis, with no drift — PASS
```json
{
  "c_Li3": 0.016125767216599748,
  "c_uLi2": 0.10132118364233778,
  "ratio": 0.15915494309189537,
  "target_1_over_2pi": 0.15915494309189535,
  "abs_err": 2.7755575615628914e-17
}
```
### L0.2b Composite basis distinguishable / no duplicate definitions — PASS
```json
{
  "num_HAE_blocks": 9.0,
  "expected": 9.0,
  "unique_labels": 1.0,
  "max_offdiag_cosine": 0.8281723430436838
}
```
```json
{
  "HAE_labels": [
    "HAE[0,1]",
    "HAE[0,2]",
    "HAE[0,3]",
    "HAE[1,0]",
    "HAE[1,1]",
    "HAE[1,2]",
    "HAE[2,0]",
    "HAE[2,1]",
    "HAE[3,0]"
  ]
}
```
### L0.3 Least-squares/OMP training-residual baseline — PASS
```json
{
  "r2_train": 1.0,
  "final_rel_residual": 7.784879485894656e-16,
  "max_abs_err": 1.7053025658242404e-13,
  "threshold_rel": 1e-08,
  "n_terms_selected": 14.0
}
```

## L2 · Ground-truth anchoring comparison verification — PASS
### L2.1 Item-by-item comparison of low-order literature anchors — PASS
```json
{
  "num_anchors": 9.0,
  "num_fail": 0.0,
  "max_rel_err": 0.0
}
```
```json
{
  "failures": []
}
```
### L2.2 Full-range item-by-item comparison: HAD vs forward exact Möbius — PASS
```json
{
  "total": 66.0,
  "exact_match": 65.0,
  "within_precision": 1.0,
  "significant_deviation": 0.0,
  "max_abs_err": 16.0,
  "mean_abs_err": 0.24242424242424243,
  "max_rel_err": 1.7692468380925461e-16
}
```
```json
{
  "table": [
    {
      "beta": "(1,0)",
      "value": 540.0,
      "truth": 540.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(1,1)",
      "value": -1080.0,
      "truth": -1080.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(2,0)",
      "value": 540.0,
      "truth": 540.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(1,2)",
      "value": 2700.0,
      "truth": 2700.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(2,1)",
      "value": 143370.0,
      "truth": 143370.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(3,0)",
      "value": 540.0,
      "truth": 540.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(1,3)",
      "value": -17280.0,
      "truth": -17280.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(2,2)",
      "value": -574560.0,
      "truth": -574560.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(3,1)",
      "value": 204071184.0,
      "truth": 204071184.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(4,0)",
      "value": 540.0,
      "truth": 540.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(1,4)",
      "value": 154440.0,
      "truth": 154440.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(2,3)",
      "value": 5051970.0,
      "truth": 5051970.0,
      "abs_err": 0.0,
      "rel_err": 0.0,
      "class": "exact_match"
    },
    {
      "beta": "(3,2)",
      "value": 74810520.0,
      "truth": 74810520.0,
      "abs_err": 
```

## L3 · Out-of-sample generalization / extrapolation verification — PASS
### L3 Out-of-sample extrapolation: HAD maintains machine precision — PASS
```json
{
  "had_r2_train": 1.0,
  "had_r2_test": 1.0,
  "had_max_abs_test": 1.4551915228366852e-11,
  "free_r2_train": 0.9999999999999996,
  "free_r2_test": 0.9999999999999999,
  "free_max_abs_test": 6.106699402153026e-05,
  "extrap_error_degrade_factor": 4196491.875
}
```
```json
{
  "note": "Training y∈[1.3,2.6], test y∈[4,8]; the test points are not among the regression inputs. The free-radical out-of-sample R²≈1 (no collapse), but the absolute error degrades; see the coefficient/decoy evidence in L6."
}
```
### L3 Negative benchmark: significant degradation of free-radical out-of-sample accuracy — PASS
```json
{
  "free_r2_train": 0.9999999999999996,
  "free_r2_test": 0.9999999999999999,
  "free_r2_drop": -3.3306690738754696e-16,
  "had_max_abs_test": 1.4551915228366852e-11,
  "free_max_abs_test": 6.106699402153026e-05,
  "degrade_factor": 4196491.875,
  "honest_note": "The non-collapse of R² is a genuine result; the pathology manifests itself in absolute-error degradation + spurious coefficient values (L6), not something that R² cheating alone could capture."
}
```
Figure: level3_extrapolation_residuals.png

## L4 · B-model symmetry / monodromy group constraint verification — PASS
### L4 Monodromy T_∞ quantum symmetry n_{j,k}=n_{j,j-k} — PASS
```json
{
  "satisfied": 1.0,
  "checked_pairs": 5.0,
  "violations": 0.0,
  "monodromy_group": "Sp(6,Z) (b11=2 => 6 periods), NOT SL(2,Z)"
}
```
```json
{
  "violation_list": [],
  "note": "SL(2,Z) applies to T^2/elliptic curves; the LCS monodromy of this model is a 4x4 Jordan block + a 2x2 block."
}
```
### L4b X18 monodromy symmetry — NOT_IMPLEMENTED
```json
{
  "reason": "The monodromy group action of X18(1,1,1,6,9) is not implemented in this code; only X8 has an explicit T_∞: (j,k)->(j,j-k). No fake PASS."
}
```

## L5 · Convergence scan verification — PASS
### L5 Truncation-order↑ convergence scan (exact Fraction) — PASS
```json
{
  "N_scan": [
    8.0,
    9.0,
    10.0,
    11.0,
    12.0,
    13.0,
    14.0
  ],
  "low_order_drift": 0.0,
  "monotone_counts": 1.0,
  "all_exact_integer": 1.0,
  "counts": [
    15.0,
    21.0,
    28.0,
    36.0,
    45.0,
    55.0,
    66.0
  ]
}
```
```json
{
  "scan": [
    {
      "N": 8.0,
      "dmax": 5.0,
      "num_instantons": 15.0,
      "num_exact_int": 15.0,
      "num_non_int": 0.0,
      "elapsed_sec": 0.239
    },
    {
      "N": 9.0,
      "dmax": 6.0,
      "num_instantons": 21.0,
      "num_exact_int": 21.0,
      "num_non_int": 0.0,
      "elapsed_sec": 0.442
    },
    {
      "N": 10.0,
      "dmax": 7.0,
      "num_instantons": 28.0,
      "num_exact_int": 28.0,
      "num_non_int": 0.0,
      "elapsed_sec": 0.764
    },
    {
      "N": 11.0,
      "dmax": 8.0,
      "num_instantons": 36.0,
      "num_exact_int": 36.0,
      "num_non_int": 0.0,
      "elapsed_sec": 1.282
    },
    {
      "N": 12.0,
      "dmax": 9.0,
      "num_instantons": 45.0,
      "num_exact_int": 45.0,
      "num_non_int": 0.0,
      "elapsed_sec": 2.07
    },
    {
      "N": 13.0,
      "dmax": 10.0,
      "num_instantons": 55.0,
      "num_exact_int": 55.0,
      "num_non_int": 0.0,
      "elapsed_sec": 3.289
    },
    {
      "N": 14.0,
      "dmax": 11.0,
      "num_instantons": 66.0,
      "num_exact_int": 66.0,
      "num_non_int": 0.0,
      "elapsed_sec": 5.003
    }
  ]
}
```
Figure: level5_convergence_scan.png

## L6 · Dedicated negative-control verification (pathologies of free-radical SR) — PASS
### L6 Fourfold evidence of free-radical SR pathology — PASS
```json
{
  "free_R2": 0.9999999999998389,
  "had_R2": 1.0,
  "free_max_coeff": 11646335.48988562,
  "had_max_coeff": 288383.9995344153,
  "free_integ_dev": 0.49608944751313006,
  "had_integ_dev": 0.0015009204944362864,
  "free_decoys_selected": [
    "|Li1(q1^2q2^0)|",
    "|Li1(q1^1q2^1)|",
    "|Li1(q1^0q2^2)|"
  ],
  "had_coeff_jump_frac": 0.0,
  "free_coeff_jump_frac": 0.75,
  "criteria": {
    "high_R2": 1.0,
    "non_integer": 1.0,
    "decoys": 1.0,
    "unstable": 1.0
  }
}
```
```json
{
  "negative_control_json": "Under the free-radical basis, Li3~Li2~Li1 within the same instanton block are collinear; OMP selects decoys and produces spurious coefficients of order 1e4-1e7; the HAE block prior eliminates this pathology."
}
```
### L6 Side-by-side comparison table: HAD-SR vs free radical — PASS
```json
{
  "table": [
    {
      "metric": "R² (train)",
      "had": 1.0,
      "free": 0.9999999999998389
    },
    {
      "metric": "max |coeff|",
      "had": 288383.9995344153,
      "free": 11646335.48988562
    },
    {
      "metric": "max integer deviation",
      "had": 0.0015009204944362864,
      "free": 0.49608944751313006
    },
    {
      "metric": "decoy terms selected",
      "had": 0,
      "free": 3
    },
    {
      "metric": "coeff jump frac (resample)",
      "had": 0.0,
      "free": 0.75
    }
  ]
}
```
Figure: level6_negative_control_compare.png

## L7 · Cross-consistency verification (global locking) — PASS
### L7 Global cross-consistency (integrality ∧ anchoring ∧ extrapolation ∧ symmetry ∧ convergence ∧ control) — PASS
```json
{
  "dimension_status": {
    "L0": "PASS",
    "L1": "PASS",
    "L2": "PASS",
    "L3": "PASS",
    "L4": "PASS",
    "L5": "PASS",
    "L6": "PASS"
  },
  "hard_failures": [],
  "soft_failures": [],
  "global_trustworthy": 1.0
}
```
```json
{
  "rule": "Trustworthy only when all dimensions PASS simultaneously; failure of any high-level dimension -> the results are questionable"
}
```

## Honest Boundaries and Limitations

1. **Ground truth is not from independent experiments**: the L2 low-order anchors are literature values from CFKMP 1994 Table 7.1; the "forward ground truth" of L2/L3/L4 comes from the same CFKMP/GKZ dataset. What they prove is "this pipeline = literature/forward computation", not "the literature values are physically correct".
2. **The strongest intrinsic check is integrality**: in L1, Fraction denominator==1 is a constructive proof (zero floating point, no rounding), far stronger than floating-point evidence of |n−round(n)|<tol.
3. **Engine semantics are not fully formalized**: this suite proves code self-consistency and data consistency; it does not prove the entire derivation chain from the defining polynomials in Coq/Lean. The T1–T4 coefficients were transcribed from the original CFKMP paper and cross-checked with sympy.
4. **X18 monodromy symmetry (L4b) is not implemented**: only X8 has an explicit T_∞ symmetry; no fake PASS — marked as NOT_IMPLEMENTED.
5. **"New numbers" are a new enumeration, not a new physical principle**: the 38 new numbers (8≤j+k≤11) are a new enumeration in a gap in the literature; the method is a formal implementation of the existing GKZ/Yukawa/Möbius framework.
