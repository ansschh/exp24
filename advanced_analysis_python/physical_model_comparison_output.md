# R4 Thermistor — Physical Model Comparison (Python Output)

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_physical_models.py`
**Input file:** `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat`
**Output directory:** `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python`

---

## Models Tested

| ID  | Form                                                                | Physical motivation |
|-----|---------------------------------------------------------------------|---------------------|
| M0  | ln R = A + B/T                                                      | Pure activation (baseline) |
| M1  | ln R = A + B/T + C·ln T                                             | Temperature-dependent prefactor (T^C from n_i ∝ T^(3/2), mobility scaling) |
| M2  | ln R = A + B/T + D/T²                                               | Constant temperature offset ΔT (sample vs measured) |
| M3  | ln R = A + B/T + H·(dT/dt)/T²                                       | Thermal lag of thermistor vs bath (first-order, τ) |
| M4  | ln R = A + B/T + C·ln T + D/T² + H·(dT/dt)/T²                       | Combined prefactor + offset + lag |
| M5  | ln R = A + B/T + C·ln T + G·T + H·(dT/dt)/T²                        | Prefactor + linear-in-T gap curvature + lag |

---

## Model Comparison (sorted by BIC, lower = better)

| model | n_params | resid_std | AIC | BIC | acf_lag1 | E_g (eV) | ΔT_const (K) | τ (s) |
|-------|---------:|----------:|----:|----:|---------:|---------:|-------------:|------:|
| **M4** combined prefactor + offset + lag         | 5 | **0.003403** | **−3291.24** | **−3272.89** | **0.6321** | 1.2972 |  47.90 |  −9.16 |
| M5  prefactor + gap-curv + lag                   | 5 | 0.003565 | −3264.32 | −3245.97 | 0.6807 | 0.0515 |   —   | −202.10 |
| M2  temp offset (B/T + D/T²)                     | 3 | 0.004493 | −3132.07 | −3121.06 | 0.8257 | 0.8769 |  35.63 |   —   |
| M1  prefactor (B/T + C·lnT)                      | 3 | 0.006821 | −2889.92 | −2878.91 | 0.9266 | 0.4571 |   —   |   —   |
| M0  baseline (A + B/T)                           | 2 | 0.037696 | −1899.37 | −1892.03 | 0.9973 | 0.6655 |   —   |   —   |
| M3  thermal lag only (B/T + H·(dT/dt)/T²)        | 3 | 0.037734 | −1897.79 | −1886.78 | 0.9966 | 0.6626 |   —   | 19.02 |

---

## Headline Findings

- **M4 wins on every score** (lowest BIC, AIC, residual std, and lowest ACF(1)).
- **Residual std drops from 0.0377 (M0) → 0.0034 (M4)** — about an order of magnitude reduction.
- **ACF(1) drops from 0.997 → 0.632** — residuals are still correlated but much closer to independent.
- **Confirms the prediction from the residual plot:** adding either the lnT prefactor or the 1/T² offset removes most of the broad curvature; adding the dT/dt lag term alone (M3) does almost nothing.
- **Thermal lag alone is a weak explanation.** M3 vs M0 barely improves anything (resid_std 0.0377 → 0.0377, BIC actually slightly worse). This tells us the dominant residual structure is **missing material/model physics, not apparatus delay.**
- M5 (linear-in-T gap-curvature term) fits nearly as well as M4 but the implied E_g ≈ 0.05 eV is unphysical — the linear-T term is absorbing fit power without a clean physical meaning.

---

## Best Model (M4) — Fitted Parameters

`ln R = A + (B/T) + C·ln T + (D/T²) + H·(dT/dt)/T²`

| parameter      | value             | standard error |
|----------------|------------------:|---------------:|
| A              |       −33.562323  |       2.000378 |
| B (B_over_T)   |      7526.469240  |     167.086177 |
| C (C_lnT)      |         4.042295  |       0.277251 |
| D (D_over_T2)  |   −360553.135088  |   12328.845622 |
| H (dTdt/T²)    |    −68965.474324  |   10820.074272 |

### Physical interpretations from M4

| quantity | value | comment |
|----------|------:|---------|
| E_g = 2·k_B·B            | **1.297 eV** | Much higher than M0's 0.665 eV — but this includes correction terms, so the "naive" Arrhenius slope was systematically underestimating B |
| ΔT_const = −D/B          | **+47.90 K** | Implied sample-vs-measured offset — physically too large; this term is absorbing residual curvature beyond a pure offset |
| τ = H/B                  | **−9.16 s** | Negative lag is unphysical (a real first-order lag must be positive); sign is suspect given dT/dt convention, magnitude is small |

**Caveat:** All three interpretations should be treated as effective fitting constants, not as clean physical measurements. M4 is the best descriptive fit but its individual parameters are correlated and partly absorbing curvature that the simple Arrhenius + correction model can't fully capture.

---

## Generated Files

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

- `adv_r4_physical_model_comparison.csv` — full comparison table (all coefficients + SEs)
- `adv_r4_best_model_parameters.csv` — M4 parameter table
- `adv_r4_residual_comparison_base_vs_best.pdf` — base vs M4 residuals vs T
- `adv_r4_fit_comparison_base_vs_best.pdf` — base vs M4 fits in ln(R) vs 1/T
- `adv_r4_acf_comparison_base_vs_best.pdf` — base vs M4 residual autocorrelation

---

## Interpretation / Next Steps

1. **The base Arrhenius model is missing real physics**, not just measurement noise — the 10× residual reduction from M0 → M4 makes that unambiguous.
2. **Apparatus thermal lag is *not* the main culprit** (M3 ≈ M0). The dominant correction is the *temperature-dependent prefactor* and/or *effective temperature offset*.
3. The naive Arrhenius E_g (0.665 eV) is biased low by the missing prefactor; corrected models push B (and hence E_g) substantially upward. This means the **baseline E_g should be reported with a systematic-uncertainty caveat**, not just statistical error bars.
4. The remaining ACF(1) ≈ 0.63 in M4 says some structure is *still* unmodeled — likely candidates for the next iteration:
   - A small temperature-dependent ΔT(T) instead of a constant
   - Steinhart-Hart form (A + B·ln R + C·(ln R)³) for comparison
   - Mobility-vs-T parameterization that differs from a simple power law
