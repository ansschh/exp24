# Warm-Up vs Cool-Down Overlay (Priority Item 1) — Hysteresis Test

**Run date:** 2026-05-21
**Script:** `curvefit_saved_pdfs/exp24/run_warm_cool_overlay.py`

---

## Headline Result

**There is no usable cool-down sweep in the dataset.** Item 1 of the priority list cannot be completed with the data files currently on disk.

This is itself a research-relevant finding: the hysteresis test was *intended* but never *executed* during data collection. We should note this explicitly when writing up the experimental procedure.

---

## File Inventory

| file | rows | T_min | T_max | T_range | warm_score | cool_score | overnight_score |
|------|-----:|------:|------:|--------:|-----------:|-----------:|----------------:|
| `exp24_main_warmup.dat`                              | 290 | 234.037 | 383.763 | **149.7 K** | 12 | 0 | 0 |
| `FINAL REAL DATA FILE STARTING WITH 39.1.DAT`        | 290 | 234.037 | 383.763 | 149.7 K | 7  | 0 | 0 |
| `exp24_cooldown_check.dat`                           | 145 | 234.036 | 234.161 | **0.125 K** | 0  | 20 | 0 |
| `ANSH COOL DOWN FILE (1) (1).DAT`                    | 145 | 234.036 | 234.161 | **0.125 K** | 0  | 10 | 0 |
| `ANSH COOL DOWN FILE (1).DAT`                        | 145 | 234.036 | 234.161 | **0.125 K** | 0  | 10 | 0 |
| `exp24_overnight_check.dat`                          | 290 | 234.037 | 383.763 | 149.7 K | 0  | 0 | 18 |
| `ansh_data_file_starting_temp_27.1.DAT`              |  36 | 300.149 | 300.170 |  0.021 K | 0  | 0 | 0 |
| `exp24_initial_noise.dat`                            |  36 | 300.149 | 300.170 |  0.021 K | −20 | −20 | −20 |

---

## What Each "Cool" File Actually Contains

### The three "cool down" files
All three (`exp24_cooldown_check.dat`, `ANSH COOL DOWN FILE (1) (1).DAT`, `ANSH COOL DOWN FILE (1).DAT`) have:
- 145 rows
- T range **234.036 → 234.161 K** — a span of only **0.125 K**

That is not a cool-down sweep. That is a **noise/equilibrium check at the bath's coldest temperature**. The dewar sat at ~234 K and someone logged R for 145 samples to characterize noise at the start of the run.

Three near-identical copies of the same file exist (the (1)/(1)(1) suffixes are Windows copy-paste duplicates).

### The overnight check file
`exp24_overnight_check.dat`:
- 290 rows, T range 234.037 → 383.763 K (looks like a real sweep)
- **`maxdiff = 0.0` against `exp24_main_warmup.dat`** — it is an **exact byte-level duplicate** of the warm-up file, every column, every row.

So it isn't a cool-down sweep either; it's just a renamed copy of the warm-up data.

---

## Overlap Analysis

For every "cool" candidate, we attempted to interpolate onto the warm-vs-cool overlap region:

| cool_file | duplicate_of_warm | sample | status | n_grid | median_ΔT_equiv (K) |
|-----------|------------------:|:-------|:-------|-------:|--------------------:|
| `exp24_cooldown_check.dat`          | False | R1–R5 | overlap_too_narrow | 1 | — |
| `ANSH COOL DOWN FILE (1) (1).DAT`   | False | R1–R5 | overlap_too_narrow | 1 | — |
| `ANSH COOL DOWN FILE (1).DAT`       | False | R1–R5 | overlap_too_narrow | 1 | — |
| `exp24_overnight_check.dat`         | **True** | R1–R5 | ok (but trivially zero) | 300 | **0.0** |

Translation:
- The three "cool down" files share **a single overlap point** with the warm-up file (T ≈ 234.037 K). One point cannot give a derivative or a ΔT estimate.
- The overnight file overlaps perfectly because it *is* the warm-up file. Every metric is exactly 0.0 — that's not zero hysteresis, that's the same data subtracted from itself.

---

## Implications

### For priority item 1
**Cannot be completed.** A true hysteresis test requires a cool-down sweep that traverses the same temperature range as the warm-up. The data on disk does not contain one.

Two ways forward:
1. **Note it as a limitation** in the writeup: "A warm-up vs cool-down overlay was planned to test hysteresis and quasi-equilibrium, but no cool-down sweep covering the warm-up range was recorded; only short noise-check files at the bath's start temperature exist." Then proceed to other priority items.
2. **Take a cool-down sweep at the apparatus**, if it's still available. This would be the cleanest fix.

### For the residual structure question
Without a cool-down sweep, we **cannot directly test apparatus-driven hysteresis** as a source of the remaining residuals. But the temperature-error inversion already gave us indirect evidence: the implied ΔT for R1 and R4 are not strongly correlated (corr ≈ 0.20), and the implied scan delays have opposite signs. So apparatus thermal lag is unlikely to be the dominant residual source — a real warm vs cool comparison would have been the most direct verification, but it's not available.

### For the data-management note
Two redundancies should be cleaned up next time:
- Three byte-identical "cool down" files (Windows copy artifacts) — one is enough.
- The overnight check is the warm-up file copied. If it was intended to be a separate overnight log, that log is missing.

---

## Files Generated (still useful as a record)

In `C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python\`:

| # | File | Type | Notes |
|---|------|------|-------|
| 1 | `adv_hysteresis_warm_cool_summary.csv` | CSV | Per-file × per-sample status table (mostly "overlap_too_narrow") |
| 2 | `adv_hysteresis_overlay_exp24_cooldown_check.pdf` | PDF | Warm curves with a single cool-down point at T = 234 K |
| 3 | `adv_hysteresis_overlay_ANSH COOL DOWN FILE (1) (1).pdf` | PDF | Same — duplicate file |
| 4 | `adv_hysteresis_overlay_ANSH COOL DOWN FILE (1).pdf`     | PDF | Same — duplicate file |
| 5 | `adv_hysteresis_overlay_exp24_overnight_check.pdf`       | PDF | Warm vs "overnight" overlay — they sit exactly on top (duplicate file) |
| 6 | `adv_hysteresis_deltaR_exp24_cooldown_check.pdf`         | PDF | ΔR panels: "overlap too narrow" annotation in each subplot |
| 7 | `adv_hysteresis_deltaR_ANSH COOL DOWN FILE (1) (1).pdf`  | PDF | Same |
| 8 | `adv_hysteresis_deltaR_ANSH COOL DOWN FILE (1).pdf`      | PDF | Same |
| 9 | `adv_hysteresis_deltaR_exp24_overnight_check.pdf`        | PDF | ΔR ≡ 0 everywhere |

Plus the script: `curvefit_saved_pdfs/exp24/run_warm_cool_overlay.py`.

---

## What to Do Next on the Priority List

Item 1 is blocked by missing data. The next unblocked items are:

- **Item 3: Steinhart–Hart fit for R4** — pure benchmark, fully doable with existing warm-up data.
- **Item 6: Standardize model-selection statistics** — bundle the R1, R4 model tables into one consistent comparison.
- **Item 8: Final uncertainty model** — bootstrap, account for autocorrelation in the residuals.

I'd suggest Steinhart–Hart next, since it's a clean comparator for the C·ln T prefactor model and lets us finally close out R4's modeling section.
