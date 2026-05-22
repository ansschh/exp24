# R1 — Next-Step Physical Models (Mobility Crossover and T-Dependent Gap)

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_r1_next_models.py`
**Input file:** `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat` (290 rows, 234–384 K)

---

## Models Tested

All use the same doped carrier-density denominator `sqrt(d² + 4·f_i(T)²)` with f_300 = 5.4 × 10⁻¹⁰ (Ge). The difference is in the mobility / band-gap pieces:

| ID | Mobility | Band gap | n_params |
|----|----------|----------|---------:|
| M0 | T^m (free m)                       | constant E_g           | 4 |
| M1 | T^m (free m)                       | E_g(T) = E_g300 + g·(T−300) | 5 |
| M2 | T^1.5 + λ·T^(−1.5) (fixed exponents) | constant E_g         | 4 |
| M3 | T^1.5 + λ·T^(−1.5) (fixed exponents) | linear E_g(T)        | 5 |
| M4 | T^p + λ·T^(−q) (free p, q)         | constant E_g           | 6 |

---

## Model Comparison (sorted by BIC)

| model | n | resid_std | BIC | ACF(1) | E_g | E_g300 | g (eV/K) | d | m | λ | bounds hit |
|-------|--:|----------:|----:|-------:|----:|-------:|---------:|--:|--:|--:|------------|
| **M0** free m, const gap                  | 4 | **0.001057** | **−3955.65** | 0.914 | **0.7229** | — | — | 5.01e−9 | **1.662** | — | none |
| M1 free m, linear gap                     | 5 | 0.001059 | −3949.98 | 0.914 | — | 0.6296 | −3.11e−4 | 5.01e−9 | 1.662 | — | none |
| M4 two-scatter free exponents, const gap  | 6 | 0.001061 | −3944.31 | 0.914 | 0.7229 | — | — | 5.01e−9 | — | 1193.75 | none |
| M2 two-scatter fixed exp., const gap      | 4 | 0.009668 | −2671.95 | 0.999 | 0.7321 | — | — | 5.46e−9 | — | 1.62e−3 | none |
| M3 two-scatter fixed exp., linear gap     | 5 | 0.009685 | −2666.28 | 0.999 | — | 0.4644 | −8.92e−4 | 5.46e−9 | — | 0.087 | none |

---

## Headline Result — A Decisive Negative

**None of the proposed physical extensions improves the fit beyond M0.**

- M1 (linear E_g(T)) gives **identical residual std** (0.001059 vs 0.001057) and identical ACF — it just spends an extra parameter without removing structure. BIC penalizes it.
- M4 (free-exponent two-scatter) is **also identical to M0** in fit quality. The fit converges back to an effective single-power-law behavior because one term dominates over the data range.
- M2 / M3 (fixed-exponent two-scatter, T^1.5 + λ·T^(−1.5)) are **9× worse** than M0. The forced impurity-scattering term cannot reproduce the data; the fitter pushes λ very small to escape it (λ = 1.6e−3) and the remaining model is effectively T^1.5 — which we already know fits poorly compared to T^1.66.
- No model hits a bound. The fits are genuine local minima, not bound-driven.

**The remaining ACF(1) ≈ 0.914 structure is therefore *not* removable by either of the two physically motivated mechanisms tested.**

---

## What This Negative Result Means

We hypothesized two candidate mechanisms for the leftover ~0.001 ln-R residual pattern:

1. **Mobility crossover** (impurity scattering at low T, phonon scattering at high T): `μ⁻¹ = T^p + λ·T^(−q)` — *rejected*. Free exponents recover effectively a single power; fixed exponents fit much worse.
2. **Linear E_g(T)**: `E_g = E_g300 + g·(T−300)` — *rejected*. The fitted g = −3.1e−4 eV/K is the right sign and order of magnitude for a real gap shrinkage, but the fit quality doesn't improve. The optimizer reaches the same RSS as M0 with the gap term contributing nothing extra.

So either:
- (a) The residual pattern is dominated by a *different* physical effect we haven't proposed (e.g., contact resistance, self-heating, Hall-mobility anisotropy, or carrier freeze-out at low T into a donor level instead of the conduction band), **or**
- (b) The residual pattern is partly genuinely systematic measurement structure (slow apparatus drift, sample reading lag) that happens to be smooth enough to look like a model deficiency.

Note the parallel with R4: both thermistors hit a wall around residual_std ≈ 10⁻³ in ln R, with ACF(1) ≈ 0.9. That is suspicious — it suggests a *common* leftover signal across thermistors. If so, it is more likely apparatus-level (the bath probe vs sample sensor) than material-level, even though the bounded-apparatus test for R4 had already ruled out simple ΔT and τ.

---

## What I Would Try Next (Not in This Cell)

1. **Test the same residual structure on R2, R3, R5.** If all five thermistors show the same residual shape vs T, that pins it on the bath/apparatus, not on the thermistor material. If only R1 and R4 show it, it's material.
2. **Look at residual *coherence* between R1 and R4.** If R1 and R4 residuals are correlated point-by-point at the same T, that is direct apparatus evidence.
3. **Try a small temperature-dependent ΔT(T) = α + β/T** instead of a constant — this is the simplest "non-flat" apparatus offset.
4. **Steinhart-Hart for R4** as a pure-functional comparator: if SH fits to noise floor with no physical interpretation, it tells us we are at the regression-power limit, not the physics limit.

---

## Best Model — Unchanged from Previous Run

`R(T) = A · T^m / sqrt(d² + 4·f_i(T)²)` with f_300 = 5.4 × 10⁻¹⁰ (Ge)

| parameter | value |
|-----------|------:|
| log A | −21.5314 (A ≈ 4.46 × 10⁻¹⁰) |
| log d | −19.1115 (d ≈ 5.01 × 10⁻⁹) |
| **E_g** | **0.7229 eV** |
| **m** | **1.6618** |
| resid_std | 0.001057 |
| ACF(1) | 0.914 |

---

## New Files Created by This Run

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\` (timestamps 13:40):

| # | File | Type | Contents |
|---|------|------|----------|
| 1 | `adv_r1_next_model_comparison.csv` | CSV | Full 5-model comparison with coefficients, BIC, ACF, bounds-hit flags |
| 2 | `adv_r1_next_model_summary.csv`    | CSV | Compact best-model summary |
| 3 | `adv_r1_next_model_residual_comparison.pdf` | PDF | All 5 models' residuals vs T on one axis |
| 4 | `adv_r1_next_best_residuals.pdf`   | PDF | Residuals of best model (M0) vs T |
| 5 | `adv_r1_next_best_R_vs_T.pdf`      | PDF | Raw R1(T) overlaid with best-model curve |
| 6 | `adv_r1_next_acf_comparison.pdf`   | PDF | Autocorrelation of M0 vs best (identical here — both M0) |
| 7 | `r1_next_models_output.md`         | MD  | This writeup |

Plus the script: `curvefit_saved_pdfs/exp24/run_r1_next_models.py`.
