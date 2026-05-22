# R4 Thermistor Advanced Analysis — Python Output

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_analysis.py`
**Output directory:** `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python`

---

## Console Output

```
Candidate data files:
score= 10, rows= 290, file=C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat
score=  7, rows= 290, file=C:\Users\ansht\Downloads\exp24\FINAL REAL DATA FILE STARTING WITH 39.1.DAT
score=-10, rows= 290, file=C:\Users\ansht\Downloads\exp24\exp24_overnight_check.dat
score=-10, rows= 145, file=C:\Users\ansht\Downloads\exp24\ANSH COOL DOWN FILE (1) (1).DAT
score=-10, rows= 145, file=C:\Users\ansht\Downloads\exp24\ANSH COOL DOWN FILE (1).DAT
score=-10, rows= 145, file=C:\Users\ansht\Downloads\exp24\exp24_cooldown_check.dat

Using warm up file:
C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat

Data check:
rows = 290
T range = (234.037, 383.763)
R4 range = (2086.668, 1279941.0)
first row = [0.000000e+00 2.340370e+02 7.709771e+02 2.797387e+03 4.235577e+00
 1.279941e+06 2.681900e+01]
last row = [6884.709     383.763     261.3267   2805.225       7.504179 2086.668
   26.79956 ]

CurveFit R4 fit:
a = -2.35406
b = 3861.14
Eg = 0.6654546030247735 eV
residual mean = 1.0541522095601545e-05
residual std = 0.03763049632027735

Python check fit:
a = -2.3540605523248224
b = 3861.1433629484795
Eg = 0.6654551826177294 eV
residual std = 0.03763049628632054

saved: C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_transformed_fit_and_residuals_python.pdf
saved: C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_residual_vs_temperature_python.pdf
saved: C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_residual_vs_time_python.pdf
saved: C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_residual_histogram_python.pdf
saved: C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_residual_autocorrelation_python.pdf

Autocorrelation:
lag 1  = 0.9841875429572111
lag 5  = 0.9135484674756608
lag 10 = 0.8070958939471577

saved: C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_residual_power_spectrum_python.pdf
saved: C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_rolling_stddev_python.pdf

Summary saved:
C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\adv_r4_residual_diagnostics_summary_python.csv
```

---

## Candidate Data Files

| score | rows | file |
|------:|-----:|------|
| 10  | 290 | `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat` |
|  7  | 290 | `C:\Users\ansht\Downloads\exp24\FINAL REAL DATA FILE STARTING WITH 39.1.DAT` |
| -10 | 290 | `C:\Users\ansht\Downloads\exp24\exp24_overnight_check.dat` |
| -10 | 145 | `C:\Users\ansht\Downloads\exp24\ANSH COOL DOWN FILE (1) (1).DAT` |
| -10 | 145 | `C:\Users\ansht\Downloads\exp24\ANSH COOL DOWN FILE (1).DAT` |
| -10 | 145 | `C:\Users\ansht\Downloads\exp24\exp24_cooldown_check.dat` |

**Selected file:** `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat`

---

## Data Check

| Quantity | Value |
|----------|-------|
| Rows                | 290 |
| Temperature range   | 234.037 K – 383.763 K |
| R4 range            | 2086.668 Ω – 1,279,941 Ω |
| First row           | `[0.000, 234.037, 770.9771, 2797.387, 4.2356, 1279941.0, 26.819]` |
| Last row            | `[6884.709, 383.763, 261.3267, 2805.225, 7.5042, 2086.668, 26.800]` |

---

## R4 Linearized Fit: ln(R4) = a + b·(1/T)

### CurveFit reference fit (baseline)

| Parameter      | Value |
|----------------|-------|
| a              | −2.35406 |
| b              | 3861.14 |
| E_g            | **0.6654546 eV** |
| residual mean  | 1.0542 × 10⁻⁵ |
| residual std   | 0.03763050 |

### Python re-fit (independent check)

| Parameter      | Value |
|----------------|-------|
| a              | −2.3540605523248224 |
| b              | 3861.1433629484795 |
| E_g            | **0.6654552 eV** |
| residual std   | 0.03763050 |

The Python re-fit agrees with the CurveFit baseline to the 5th decimal place in `a` and within ~0.003 in `b`, confirming the CurveFit values.

---

## Residual Autocorrelation (along sorted-by-T order)

| lag | ACF value |
|----:|-----------|
|  1  | 0.9841875 |
|  5  | 0.9135485 |
| 10  | 0.8070959 |

High autocorrelation at small lags indicates the residuals are strongly correlated across neighboring temperature samples — i.e. the deviations from the linear ln(R) vs 1/T model are systematic, not white noise.

---

## Summary CSV

Saved to `adv_r4_residual_diagnostics_summary_python.csv`:

| quantity | value |
|----------|-------|
| a_curvefit                  | −2.354060 |
| b_curvefit                  | 3861.140000 |
| Eg_curvefit_eV              | 0.665455 |
| residual_mean               | 0.000011 |
| residual_std                | 0.037630 |
| a_python_check              | −2.354061 |
| b_python_check              | 3861.143363 |
| Eg_python_check_eV          | 0.665455 |
| residual_std_python_check   | 0.037630 |
| acf_lag_1                   | 0.984188 |
| acf_lag_5                   | 0.913548 |
| acf_lag_10                  | 0.807096 |
| time_step_median_s          | 22.840000 |

---

## Generated Figures (PDF)

All saved to `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

1. `adv_r4_transformed_fit_and_residuals_python.pdf` — ln(R4) vs 1/T with CurveFit line + residual subplot
2. `adv_r4_residual_vs_temperature_python.pdf` — residual scatter vs T
3. `adv_r4_residual_vs_time_python.pdf` — residual scatter vs time
4. `adv_r4_residual_histogram_python.pdf` — residual distribution (25 bins)
5. `adv_r4_residual_autocorrelation_python.pdf` — ACF vs lag (max_lag = 80)
6. `adv_r4_residual_power_spectrum_python.pdf` — |FFT|² of residuals (dt ≈ 22.84 s)
7. `adv_r4_rolling_stddev_python.pdf` — rolling residual std vs T (window = 15)

---

## Key Takeaways

- **Band gap:** E_g ≈ 0.6655 eV from b = 3861.14 K using E_g = 2·k_B·b.
- **Fit quality:** residual mean is essentially zero (1e-5); residual std ≈ 0.0376 in ln(R4).
- **Python vs CurveFit:** parameters match to 5+ significant figures — the CurveFit baseline is reproducible.
- **Residual structure:** ACF(1) ≈ 0.98 → residuals are strongly autocorrelated, suggesting the simple ln(R) = a + b/T model is missing systematic curvature (expected for a real thermistor at the edges of the temperature range).
- **Sampling:** median Δt ≈ 22.84 s between samples.
