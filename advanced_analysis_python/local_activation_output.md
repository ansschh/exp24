# R4 Thermistor — Local Apparent Activation Energy

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_local_activation.py`
**Input file:** `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat` (290 rows, 234–384 K)

---

## Method

Compute the **local Arrhenius slope** in a sliding window over the (1/T, ln R4) data:

`B_app(T) = d ln R4 / d(1/T)` evaluated in 21-, 31-, and 41-point windows centered on each T.

If the true behavior is the prefactor model `ln R = A + B/T + C·ln T`, then differentiating against `x = 1/T` gives:

`d ln R / dx = B − C·T`

So `B_app` should be **linear in T**, with slope `−C` and intercept `B`. A linear `B_app(T)` is independent confirmation of the prefactor model from the data itself, not from another global regression.

---

## Global Reference Fits

| model | A | B (K) | C | E_g = 2k_B·B (eV) | residual std |
|-------|---|------:|---|------------------:|-------------:|
| M0 baseline (`A + B/T`)              | −2.3541 | 3861.14 |   —    | **0.6655** | 0.03770 |
| M1 prefactor (`A + B/T + C·ln T`)    | 24.7729 | 2652.06 | −4.0421 | **0.4571** | 0.00682 |

---

## Local Activation Analysis (window = 31)

| quantity | value |
|----------|------:|
| `B_app` min                       | 3518.70 K |
| `B_app` max                       | 4105.01 K |
| Apparent E_g min                  | **0.6064 eV** |
| Apparent E_g max                  | **0.7075 eV** |
| Linear fit: `B_app ≈ B0 + s·T`   | B0 = **2689.23**, s = **+3.883** K⁻¹ |
| C inferred from local slope       | **C = −3.883** |
| E_g from intercept (2k_B · B0)    | **0.4635 eV** |
| `B_app` residual std vs linear fit| 38.81 K (≈ 1.0% of B_app) |

---

## Cross-Check: Local vs Global

| quantity | from global M1 | from local slope | agreement |
|----------|---------------:|-----------------:|-----------|
| C        | **−4.042** | **−3.883** | within 4% |
| B (≈ E_g intercept) | 2652.06 K → 0.4571 eV | 2689.23 K → 0.4635 eV | within 1.4% |

**The two come from completely independent procedures** — global least-squares vs sliding-window local slopes — and they land in essentially the same place. This is the key result of the cell.

---

## What This Means

### 1. The data itself shows a temperature-dependent apparent activation energy
`E_g_app(T)` is *not* constant. It ranges from **0.606 eV at the cold end to 0.708 eV at the hot end**, a **17% variation** over the warm-up range. If the simple Arrhenius model were correct, this curve would be flat at the M0 value of 0.665 eV. It is not.

### 2. The variation is well-described as linear in T
`B_app(T)` fits a straight line with residual std of 38.81 K — only **1.0% of the mean B_app value**. This means a single-parameter linear `B_app(T)` captures essentially all the local-slope variation across the entire 150 K warm-up range.

### 3. Linear B_app(T) is exactly what the prefactor model predicts
A `C·ln T` prefactor is *the only* simple physical correction that produces this signature. The two independent estimates of C — global regression (−4.04) and local-slope intercept (−3.88) — agree to within 4%.

### 4. This is independent evidence — not curve-fitting circular reasoning
The local-slope analysis never uses the prefactor model. It just asks: "What is the apparent activation energy in a local window?" The answer happens to follow the exact functional form the prefactor model predicts, with the same numerical coefficients.

---

## Caveats

- The local slope analysis assumes the data are smooth enough that a 31-point window gives a sensible local Arrhenius fit. The B_app residual std of 38.81 K (about 1% of B_app) confirms this is reasonable, but **the cold and hot ends are sensitive to window size** — see the multi-window plot for evidence.
- E_g recovered from the intercept (0.4635 eV) should be regarded as the **true activation energy** under the prefactor model; the M0 value (0.6655 eV) is the **apparent average slope** with the prefactor contribution absorbed into it.
- The local analysis does *not* rule out additional small corrections beyond `C·ln T` — it confirms that this one correction explains essentially all the linear-in-T behavior of B_app.

---

## Generated Files (this run)

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

| File | Type | Contents |
|------|------|----------|
| `adv_r4_local_apparent_Eg_vs_T.pdf`        | PDF | E_g_app vs T for windows 21/31/41, with M0 and M1 global lines |
| `adv_r4_local_Bapp_vs_T.pdf`               | PDF | B_app with error bars + linear fit + global prefactor prediction |
| `adv_r4_prefactor_residual_comparison.pdf` | PDF | M0 vs M1 residuals vs T |
| `adv_r4_local_Bapp_linearity_residuals.pdf`| PDF | Residuals of the linear B_app(T) fit |
| `adv_r4_local_activation_window31.csv`     | CSV | Per-window slope data (T, 1/T, B_app, SE, E_g_app, SE) |
| `adv_r4_local_activation_summary.csv`      | CSV | Compact summary of all key numbers |
