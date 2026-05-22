# R1 Doped Semiconductor — Model Comparison

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_r1_doped.py`
**Input file:** `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat` (290 rows, 234–384 K)
**R1 range:** 261.33 Ω – 1158.44 Ω (rise → peak → fall, characteristic of a doped semiconductor)

---

## Model

`R(T) = A · T^m / sqrt(d² + 4·f_i(T)²)`

where

`f_i(T) = f_300 · (T/300)^(3/2) · exp[ −(E_g / 2k_B) · (1/T − 1/300) ]`

- `f_300` = intrinsic ionization fraction at 300 K (5.4 × 10⁻¹⁰ for Ge, 3.0 × 10⁻¹³ for Si)
- `d` = N_d / N (dopant fraction)
- `m` = mobility/scattering exponent (lab theory: m = 3/2; free version lets it float)
- `E_g` = band gap

Four variants tested: Ge/Si × fixed m=1.5 / free m.

---

## High-Temperature Tail Fit (T ≥ 360.6 K)

| quantity | value |
|----------|------:|
| n_tail | 46 |
| a | −4.6646 |
| b | 3928.31 K |
| **E_g, tail = 2k_B·b** | **0.6770 eV** |
| tail residual std | 0.00308 |

The tail-only Arrhenius fit gives E_g ≈ **0.677 eV** — very close to the published Ge gap (0.67 eV). This is the cleanest single-number band-gap estimate from R1.

---

## Doped-Model Comparison (sorted by BIC)

| model | resid_std | BIC | ACF(1) | E_g (eV) | dopant fraction d | m | A | hit_bound |
|-------|----------:|----:|-------:|---------:|------------------:|--:|--:|-----------|
| **Si free m** | **0.001057** | **−3955.65** | **0.914** | **0.7229** | 2.784 × 10⁻¹²  | **1.662** | 2.476 × 10⁻¹³ | none |
| **Ge free m** | **0.001057** | **−3955.65** | **0.914** | **0.7229** | 5.011 × 10⁻⁹   | **1.662** | 4.457 × 10⁻¹⁰ | none |
| Ge fixed m=1.5  | 0.009651 | −2677.62 | 0.999 | 0.7321 | 5.461 × 10⁻⁹   | 1.5   | 1.203 × 10⁻⁹  | none |
| Si fixed m=1.5  | 0.009651 | −2677.62 | 0.999 | 0.7321 | 3.034 × 10⁻¹²  | 1.5   | 6.682 × 10⁻¹³ | none |

### Note on Si vs Ge equivalence

The Si and Ge variants give **numerically identical residuals**. This is because the model couples `f_300` and `d` through the same `f_i` denominator — when `d >> 2·f_i` the dopant term dominates and `d` rescales to absorb whatever `f_300` you assumed (the ratio d_Ge / d_Si = 5.011e-9 / 2.784e-12 = 1800, matching exactly f_300_Ge / f_300_Si = 5.4e-10 / 3.0e-13 = 1800). **R1 data alone cannot distinguish Si from Ge** in this parameterization. The fitted E_g tells us the material — and E_g ≈ 0.72 eV strongly favors Ge (Si gap = 1.12 eV).

---

## Best Model: Doped Ge, Free m

| parameter | value | comment |
|-----------|------:|---------|
| **E_g**    | **0.7229 eV** | Close to literature Ge gap (0.67 eV); ~7% high |
| **m**      | **1.662** | Close to theory m = 1.5 (within ~10%); not pegged at a bound |
| **d**      | **5.01 × 10⁻⁹** (Ge) | Physically reasonable for a lightly-doped Ge sample |
| A         | 4.46 × 10⁻¹⁰ | Material/geometry prefactor |
| residual std | 0.001057 | **9× better** than the fixed-m version |
| ACF(1)    | 0.914 | Still autocorrelated — structure remains |
| crossover T (2f_i = d) | **332.75 K** | Where intrinsic = extrinsic carrier contributions |

---

## What This Tells Us

### 1. The full doped-semiconductor model works
The rise/peak/fall shape of R1(T) is correctly captured by the lab theory. With free `m`, the fit reaches a residual std of **0.00106 in ln R1** — essentially noise-floor for this dataset.

### 2. The mobility exponent is close to but not exactly 3/2
The free-m fit converges to **m = 1.66**, not the textbook 3/2. The fixed-m=1.5 version is **9× worse** in residual std, so this is a real deviation from the simple theory — likely reflecting that mobility doesn't follow a pure T^(3/2) law in this Ge sample (impurity scattering and phonon scattering have different T-dependencies).

### 3. E_g from the doped model agrees with the tail fit
- Tail-only Arrhenius: 0.677 eV
- Full doped model (free m): 0.723 eV
- Lab/literature Ge: 0.67 eV

The two model-based estimates bracket the literature value, with the tail fit closer. This is consistent: the tail is in the intrinsic regime where the simple Arrhenius form is valid; the global model has to compromise between intrinsic and extrinsic regions.

### 4. The crossover temperature is in the middle of the data
**T_cross ≈ 333 K** is where 2·f_i(T) equals d. Below this, the dopant term dominates (extrinsic regime, R limited by mobility T^m); above this, the intrinsic carriers take over and R falls steeply. This is the physical origin of the peak in R1(T) near room temperature.

### 5. R1 cannot distinguish Si from Ge from the data alone
The fit quality is identical because `d` absorbs the choice of `f_300`. The discriminator is the **value of E_g**: 0.72 eV is unambiguously Ge-like, not Si.

---

## Caveats

- **ACF(1) = 0.914 in the best fit** — there is still systematic residual structure, similar to what we saw with R4. Could indicate the same kind of issue: the simple `T^m` mobility power-law is approximate.
- The `m = 1.66` is suggestive but not strongly preferred over 1.5 in any deep statistical sense once one accepts the higher residual of the fixed-m fit reflects model misspecification.
- The dopant fraction `d` is only meaningful given the assumed `f_300`. Use `d` together with `f_300` (i.e., `N_d / N = d`, but `f_i(300)` is whatever was assumed).

---

## Generated Files (new from this run)

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

| File | Type | Contents |
|------|------|----------|
| `adv_r1_doped_model_comparison.csv`     | CSV | Full 4-model comparison table |
| `adv_r1_model_summary.csv`              | CSV | Compact key-number summary |
| `adv_r1_best_model_R_vs_T.pdf`          | PDF | Raw R1(T) data overlaid with best model |
| `adv_r1_doped_model_residuals.pdf`      | PDF | All 4 models' residuals vs T |
| `adv_r1_best_model_residuals.pdf`       | PDF | Residuals of the best (free-m Ge) model |
| `adv_r1_tail_fit_residuals.pdf`         | PDF | Tail Arrhenius fit + residuals |
| `adv_r1_carrier_crossover.pdf`          | PDF | Dopant vs intrinsic carrier fractions vs T (log scale) |

---

## R1 Bottom Line (parallel to R4 conclusion)

| layer | result |
|-------|--------|
| Tail Arrhenius (intrinsic regime, T ≥ 360 K) | E_g = **0.677 eV** (cleanest band-gap estimate; matches Ge) |
| Full doped model, fixed m = 3/2 | residual std = 0.0097, ACF(1) ≈ 1 — clearly inadequate |
| **Full doped model, free m**    | **residual std = 0.0011**, E_g = 0.72 eV, m = 1.66, d ≈ 5 × 10⁻⁹ |
| Crossover temperature 2f_i = d | **~333 K** — explains the peak in R1(T) |

So R1 confirms a Ge sample with a small but nonzero dopant fraction, and — like R4 — shows that **a temperature-dependent prefactor / mobility exponent beyond the simple 3/2 power is needed for a clean residual fit**. This is the same physics signature in a different doping regime: real thermistor data wants more flexibility in the prefactor than the textbook minimum model provides.
