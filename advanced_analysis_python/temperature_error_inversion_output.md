# Temperature Error Inversion — R1 vs R4 Diagnostics

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_temp_error_inversion.py`
**Input file:** `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat`

---

## Method

For each thermistor, invert the residual into an implied sample-temperature error:

`ΔT_implied(T) = r(T) / [d ln R_model / dT]`

Then ask four falsifiable questions:

1. **Common temperature error?** Are R1 and R4 implied ΔT curves correlated?
2. **Channel scan delay?** Is ΔT / (dT/dt) approximately constant?
3. **Self-heating?** Is ΔT linear in R (constant current → P ∝ R)?
4. **Material vs apparatus?** If neither apparatus model fits, the residual is in the thermistor physics.

---

## Reference Fits

| Thermistor | Model | Key parameters | resid_std |
|------------|-------|---------------|----------:|
| R4 | `A + B/T + C·ln T`  | A = 24.773, B = 2652.06, C = −4.042 | 0.00682 |
| R1 | `A·T^m / sqrt(d² + 4·f_i²)` (free m, Ge f_300) | E_g = 0.7229 eV, d = 5.01e−9, m = 1.662 | 0.00106 |

---

## Question 1 — Common Temperature Error (Apparatus Coherence)

| metric | value |
|--------|------:|
| Common valid points (after derivative + magnitude masking) | **217** of 290 |
| Correlation of raw residuals R1 vs R4 | **0.023** |
| Correlation of implied ΔT, R1 vs R4 | **0.203** |

**Interpretation:** Both correlations are weak. If the residuals shared a common apparatus temperature error, the ΔT correlation should be close to ±1. The actual value of ~0.20 is **weakly positive but well short of "the same signal."** A shared ΔT(T) explains at most ~4% of the variance.

→ **The residuals are not dominated by a common temperature offset.** The structure is mostly thermistor-specific.

---

## Question 2 — Channel Scan Delay

Under a scan-delay model, ΔT = τ_scan · (dT/dt), so `ΔT / dT/dt = τ_scan` should be roughly constant.

| | median (s) | IQR (s) |
|-|------------|---------|
| R1 | **−0.139** | [−1.95, +1.96] |
| R4 | **+0.321** | [−5.15, +5.19] |

**Interpretation:**
- Medians are **near zero and have opposite signs**. A real scan delay would give the same sign for both channels (they are recorded in a known time order) and a consistent magnitude.
- IQRs are 4 s and 10 s wide while the median time-step is only **22.8 s**. The "implied scan delay" varies more than ±1 sample interval — that's not a stable delay, that's noise being divided through.

→ **No coherent scan-delay signature.** This rules out simultaneity errors as the dominant residual driver.

---

## Question 3 — Self-Heating (ΔT = a + b·R)

Constant-current self-heating predicts ΔT ∝ R. Linear fit:

| thermistor | intercept (K) | slope (K/Ω) | R² |
|------------|--------------:|------------:|---:|
| R1 | −0.00124 | 2.03 × 10⁻⁶ | **0.00006** |
| R4 | −0.01256 | 8.42 × 10⁻⁸ | **0.021** |

**Interpretation:** Both R² values are essentially zero (R1 fit explains 0.006% of variance; R4 explains 2%). The implied ΔT does not track R in any meaningful way.

→ **Self-heating is not the residual driver.** Even for R1, where R varies by ~4× across the warm-up, no linear ΔT(R) signature appears.

---

## Question 4 — Material vs Apparatus

All three apparatus hypotheses fail:
- Common bath ΔT(T): corr 0.20 (too weak)
- Scan delay: opposite signs, huge spread (no signature)
- Self-heating: R² ≈ 0 (no signature)

→ **The remaining residual structure is thermistor-specific, not apparatus-wide.** Each thermistor's residual pattern is its own.

---

## What This Means for the R4 and R1 Stories

### For R4
The C·ln T prefactor model already removed 99% of the M0 baseline residual. What remains (resid_std ≈ 0.0068, ACF ≈ 0.93) is **not** a bath-temperature error and **not** self-heating. It's a refinement of R4's own material physics — possibly a small non-T^(C·ln T) curvature in the prefactor, or the cross-over into a different conduction regime at the ends of the range.

### For R1
Same conclusion in different language. The doped free-m model's residual structure (resid_std ≈ 0.00106, ACF ≈ 0.91) is **not** an apparatus signal shared with R4. It is something specific to the R1 sample — most likely an incomplete mobility law (the T^1.66 power is a crude one-parameter fit to a real mobility curve that has multiple scattering mechanisms with non-power-law T dependencies), or a small non-uniformity / contact effect specific to this rod.

### What the data has now told us
We can write a clean physics conclusion at this point:

> The R1 and R4 thermistor data are well-described by their respective semiconductor models down to a residual level of about 10⁻³ to 10⁻² in ln R. The remaining residual structure is **not** explained by a constant temperature offset, a first-order thermal lag, a channel scan delay, or a self-heating term. The remaining structure is therefore a refinement of the material model itself — most likely a mobility law that is not perfectly a single power of T — rather than a measurement systematic.

---

## Generated Files (new from this run, timestamp 13:54)

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

| # | File | Type | Contents |
|---|------|------|----------|
| 1 | `adv_r1_r4_temperature_error_summary.csv` | CSV | All key numbers from the diagnostic |
| 2 | `adv_r1_r4_residual_coherence.pdf`        | PDF | R1 and R4 z-scored residuals on one axis |
| 3 | `adv_r1_r4_implied_deltaT.pdf`            | PDF | Implied ΔT vs T for both thermistors + rolling medians |
| 4 | `adv_r1_r4_implied_scan_delay.pdf`        | PDF | ΔT / (dT/dt) vs T — would be flat under scan-delay model |
| 5 | `adv_r1_r4_self_heating_test.pdf`         | PDF | Implied ΔT vs R — would be linear under self-heating |
| 6 | `adv_r1_r4_model_derivatives.pdf`         | PDF | dy/dT for both models (sensitivity sanity check; R1 derivative crosses zero near the peak) |

Plus the script: `curvefit_saved_pdfs/exp24/run_temp_error_inversion.py`.
