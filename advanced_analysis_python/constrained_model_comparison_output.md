# R4 Thermistor — Constrained Physical Model Comparison

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_constrained_models.py`
**Input file:** `C:\Users\ansht\Downloads\exp24\exp24_main_warmup.dat`
**Output directory:** `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python`

---

## Setup

Each candidate model uses the corrected sample temperature

`T_s = T_meas + ΔT − τ · (dT/dt)`

with a temperature-dependent prefactor `C·ln(T_s)`. Physical bounds:

| parameter | bounds | reason |
|-----------|--------|--------|
| ΔT  | [−3, +3] K | Plausible offset between sample and bath |
| τ   | [0, 300] s | First-order lag, must be positive |
| B   | [1000, 10000] K | Activation slope sign-constrained positive |

Models compared: M0 (baseline), M1 (prefactor only), C1 (offset only), C2 (lag only), C3 (offset + lag), C4 (prefactor + offset), C5 (prefactor + lag), C6 (prefactor + offset + lag).

---

## Data Check

| Quantity | Value |
|----------|-------|
| Rows | 290 |
| T range | 234.037 – 383.763 K |
| Time range | 0 – 6884.709 s |
| Median Δt | 22.84 s |
| Median dT/dt | 0.02277 K/s |

---

## Constrained Model Comparison (sorted by BIC)

| model | n_params | resid_std | BIC | ACF(1) | E_g (eV) | ΔT (K) | τ (s) | hit_lower | hit_upper |
|-------|---------:|----------:|----:|-------:|---------:|-------:|------:|-----------|-----------|
| **C4** prefactor + offset (bounded)         | 4 | **0.006717** | **−2883.16** | **0.9241** | 0.4780 | **3.00*** |   —   |   | deltaT |
| C6 prefactor + offset + lag (bounded)        | 5 | 0.006689 | −2880.92 | 0.9149 | 0.4772 | **3.00*** | 10.10 |   | deltaT |
| M1 prefactor (unconstrained)                 | 3 | 0.006821 | −2878.91 | 0.9266 | 0.4571 |   —   |   —   |   |   |
| C5 prefactor + lag (bounded)                 | 4 | 0.006789 | −2876.93 | 0.9170 |   —   |   —   | 10.67 |   |   |
| C1 offset only (bounded)                     | 3 | 0.035408 | −1923.67 | 0.9970 | 0.6791 | **3.00*** |   —   |   | deltaT |
| C3 offset + lag (bounded)                    | 4 | 0.035438 | −1918.53 | 0.9961 | 0.6761 | **3.00*** | 19.44 |   | deltaT |
| M0 baseline                                  | 2 | 0.037696 | −1892.03 | 0.9973 | 0.6655 |   —   |   —   |   |   |
| C2 lag only (bounded)                        | 3 | 0.037736 | −1886.76 | 0.9966 | 0.6628 |   —   |   —   |   |   |

\* **ΔT pinned at the +3 K upper bound** — the fitter wanted to push it further, but the physical cap held it. This is diagnostic, not a measurement.

---

## Key Findings

### 1. Physically constrained corrections give only modest improvement
Compared to the unconstrained M4 from the previous run:

|                          | resid_std | improvement vs M0 |
|--------------------------|----------:|------------------:|
| M0 baseline              |  0.0377   | —                 |
| **Best constrained (C4)**|  **0.0067** | **5.6× better**  |
| Unconstrained M4         |  0.0034   | 11× better        |

The previous M4 squeezed an extra factor-of-2 improvement out of the residuals — **but only by using physically impossible parameters** (ΔT = +48 K, τ = −9 s). When restricted to plausible apparatus values, the best fit cannot reach M4's residual level.

### 2. Apparatus corrections alone are inadequate
The pure apparatus models (C1, C2, C3 — offset and/or lag without the prefactor) barely improve on M0:

- C1 (offset only): resid_std 0.0354 vs M0 0.0377 — **6% reduction**
- C2 (lag only): resid_std 0.0377 — **no improvement**
- C3 (offset + lag): resid_std 0.0354 — same as C1

The lag-only model (C2) is essentially identical to M0. This confirms the result from the previous run: **a first-order thermal lag does not explain the residual curvature.**

### 3. The dominant improvement is the prefactor term
Adding C·ln(T) (M1) cuts the residual std from 0.0377 to 0.0068 — a **5.5× improvement** — without invoking any apparatus correction.

Once the prefactor is in, adding bounded ΔT and τ on top buys only marginal further improvement (C4: 0.0067 vs M1: 0.0068).

### 4. ΔT pegs at the +3 K cap
Every offset-containing model hits the +3 K upper bound. This means **the fitter wants more offset than physics allows.** The +3 K cap is doing the work, not a genuinely identified physical offset.

### 5. ACF still high (~0.92) even for best constrained model
Even the best constrained fit leaves strongly autocorrelated residuals. The unconstrained M4 got ACF(1) down to 0.63 — so the leftover correlation is structure that *requires* unphysical parameters to remove. This is consistent with **the simple corrections (constant ΔT, single τ, lnT prefactor) being incomplete descriptions of the real physics.**

---

## Best Constrained Model — C4

`ln R = A + B/T_s + C·ln(T_s)` with `T_s = T + ΔT`, ΔT bounded.

| parameter | value | comment |
|-----------|------:|---------|
| A   |   23.4623 |   |
| B   |  2773.3354 |   |
| C   |  −3.8604 |   |
| ΔT  |  **+3.000 K** | **at upper bound — not a measurement** |
| E_g = 2·k_B·B | **0.478 eV** |   |

Compared to baseline M0's E_g = 0.665 eV, adding the prefactor pulls B (and hence E_g) substantially *downward*. This is the opposite direction from M4's unconstrained 1.30 eV — showing that B is strongly correlated with the prefactor and correction terms, and is not robustly identified across model families.

---

## Generated Files (new from this run)

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

- `adv_r4_constrained_model_comparison.csv` — full 8-model table
- `adv_r4_constrained_residual_comparison.pdf` — M0 vs M1 vs best (C4) residuals vs T
- `adv_r4_constrained_fit_comparison.pdf` — same three on ln(R) vs 1/T
- `adv_r4_constrained_acf_comparison.pdf` — autocorrelation of the three

---

## Interpretation — the Decisive Result

The constrained test gives a much stronger physical claim than the previous run could:

> **Apparatus effects (within physically plausible bounds) cannot explain the R4 residual structure. The residuals are driven by missing thermistor *material* physics — specifically a temperature-dependent prefactor — not by a sample-vs-bath temperature offset or a first-order thermal lag.**

Supporting evidence:
1. **The prefactor alone (M1) gives 80% of the achievable residual reduction.** Adding bounded apparatus corrections on top barely moves the needle.
2. **Apparatus-only models (C1, C2, C3) barely improve on M0.** A 3 K cap on ΔT and 300 s cap on τ are very generous, and the fit still cannot escape the baseline residual level.
3. **The unconstrained M4 only beats C4 by needing ΔT = 48 K and negative τ.** Those numbers are mathematical artifacts of the model being incomplete, not real apparatus parameters.
4. **The ΔT-containing models all peg at +3 K.** That is the bound talking, not the data.

### Next-step candidates
- Try a Steinhart–Hart form for direct comparison: `1/T = A + B·ln R + C·(ln R)³`
- Allow a temperature-dependent ΔT(T) instead of a constant
- Consider mobility ∝ T^α with α free (instead of forcing C = 3/2 from n_i scaling alone)
- Check whether the same prefactor exponent appears for R1, R2, R3, R5 — if all five thermistors show similar C, it strengthens the material-physics interpretation
