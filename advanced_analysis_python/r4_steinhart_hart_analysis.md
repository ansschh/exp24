# R4 — Steinhart-Hart Benchmark vs Physical Prefactor Model

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_r4_steinhart_hart.py`
**Input:** `exp24_main_warmup.dat` (290 rows, 234–384 K)

This closes **priority item 3** — Steinhart-Hart fit for R4 as a calibration benchmark against the physically motivated `A + B/T + C·ln T` model.

---

## Models Compared (all evaluated in ln R residual space, on the same warm-up data)

| ID | Form | n_params | Physical content |
|----|------|---------:|------------------|
| M0 | ln R = A + B/T | 2 | Pure Arrhenius (textbook baseline) |
| M1 | ln R = A + B/T + C·ln T | 3 | Physical: T-dependent prefactor → gives E_g |
| SH | 1/T = A_sh + B_sh·ln R + C_sh·(ln R)³ | 3 | Empirical thermistor calibration (no band gap) |

Note: SH is fit in (1/T, ln R) space and the predicted ln R is recovered by inverting the cubic. Residuals reported in both spaces.

---

## Headline Results

### ln R residual space (sorted by BIC)

| model | n | resid_std (ln R) | BIC | ACF(1) | E_g (eV) |
|-------|--:|----------------:|----:|-------:|---------:|
| **SH (inverted)** | 3 | **0.004275** | **−3161** | 0.806 | — (no physical E_g) |
| M1 prefactor      | 3 | 0.006821      | −2879 | 0.927 | 0.4571 |
| M0 Arrhenius      | 2 | 0.037696      | −1892 | 0.997 | 0.6655 |

### Steinhart-Hart coefficients

| coefficient | value |
|-------------|------:|
| A_sh | 8.453 × 10⁻⁴ |
| B_sh | 2.247 × 10⁻⁴ |
| C_sh | 9.852 × 10⁻⁸ |

### SH temperature-space accuracy

| quantity | value |
|----------|------:|
| residual std in T | **0.083 K** |
| max abs residual in T | **0.40 K** |
| ACF(1) of T residuals | 0.841 |

---

## Verdict: All Three Outcomes Predicted by the Script Apply, Partially

The interpretation guide gave three possibilities. The actual result sits between two of them:

| outcome | observed? |
|---------|-----------|
| "SH has much smaller residuals than M1" — SH absorbs more curvature | **Yes** — SH resid_std 0.0043 vs M1 0.0068, a **1.6× improvement at the same parameter count** |
| "SH removes ACF but M1 does not" — SH absorbs higher-order curvature C·ln T can't | **Partly** — SH's ACF(1) drops from 0.93 (M1) to 0.81, a real reduction but not a removal |
| "SH and M1 similar" — physical model already captures most of the structure | **No** — SH is meaningfully better, but neither model is anywhere near white noise |

So: **the empirical cubic-in-ln-R term captures real higher-order curvature that the physical `C·ln T` prefactor does not**, with the *same* number of free parameters. But even SH leaves substantial autocorrelated residuals (ACF ≈ 0.8) — there is still systematic structure that neither family is reaching.

---

## What This Tells Us About R4

1. **SH wins as a calibration tool** — if the goal is just to map R → T accurately, SH is 1.6× tighter than the physical prefactor model.
2. **SH does *not* win as physics** — it has three empirical coefficients (A_sh, B_sh, C_sh) with no band-gap interpretation. The "prize" of the physical model (E_g extracted from B) is not available with SH.
3. **SH's temperature accuracy is ~0.08 K (rms), ~0.4 K (worst case)** over a 150 K span. For practical thermometry that's excellent; for high-precision physical-parameter extraction it's still ~3× the apparent noise floor (residuals are not random).
4. **The shared remaining ACF (~0.8 for SH, ~0.9 for M1)** confirms what the earlier diagnostics already showed: there is *real systematic structure* in the R4 data beyond what either a textbook calibration or a textbook physical model captures. The earlier apparatus tests (constant ΔT, first-order lag, scan delay, self-heating, common-bath signal with R1) all failed to identify it. So it is most likely a refinement of R4's own material physics — but not one that has a closed-form 3-parameter description, since SH explicitly fails to flatten it.

---

## Where This Puts the Plan

| Item | Status after this run |
|------|-----------------------|
| 1. Warm vs cool overlay        | Blocked — no cool-down data |
| 2. Residual autocorrelation    | Done for R4 and R1 |
| **3. Steinhart-Hart for R4**   | **Done (this run)** |
| 4. Mobility correction R1      | Done (η ≈ 0.43, matches Ge) |
| 5. Thermal lag corrections     | Done — apparatus models ruled out |
| 6. Model selection statistics  | All R4 + R1 fits now use BIC/AIC/ACF/resid_std consistently |
| 7. Numerical simulations       | Not started |
| 8. Final uncertainty model     | Not started |

Items 1, 2, 3, 4, 5 done. Item 6 is implicit in the current tables. **Items 7 and 8 are the remaining work.**

Recommended next step: **item 8 (bootstrap uncertainty with autocorrelation handling)** for the headline parameters (R4 E_g, R1 E_g, R1 η, R1 d). Item 7 (simulations) is most useful as a sanity check on item 8 — generate synthetic data with known parameters and verify the fit recovers them with the bootstrap-implied uncertainties.

---

## New Files (this run)

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

| # | File | Type | Contents |
|---|------|------|----------|
| 1 | `adv_r4_steinhart_hart_model_comparison.csv` | CSV | M0 vs M1 vs SH comparison in ln R space |
| 2 | `adv_r4_steinhart_hart_coefficients.csv`     | CSV | A_sh, B_sh, C_sh |
| 3 | `adv_r4_steinhart_hart_summary.csv`          | CSV | All key numbers in one table |
| 4 | `r4_steinhart_hart_output.md`                | MD  | Auto-written by the script (tables only) |
| 5 | `adv_r4_steinhart_hart_fit.pdf`              | PDF | 1/T vs ln R with SH fit + residual subplot |
| 6 | `adv_r4_steinhart_hart_temperature_residual.pdf` | PDF | T_meas − T_SH vs T (the 0.083 K std, 0.40 K max plot) |
| 7 | `adv_r4_steinhart_hart_lnR_residual_comparison.pdf` | PDF | M0 vs M1 vs SH residuals on one axis |
| 8 | `adv_r4_steinhart_hart_acf_comparison.pdf`   | PDF | ACF for M0, M1, SH residuals |
| 9 | `adv_r4_steinhart_hart_histogram_comparison.pdf` | PDF | Residual histograms for all three |
| 10 | `r4_steinhart_hart_analysis.md`             | MD  | This interpretive writeup |

Plus the script: `curvefit_saved_pdfs/exp24/run_r4_steinhart_hart.py`.
