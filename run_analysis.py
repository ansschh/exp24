from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

# =========================
# USER SETTINGS
# =========================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

# CurveFit R4 thermistor fit values from your saved CurveFit panel:
# ln(R4) = a + b(1/T)
a_curvefit = -2.35406
b_curvefit = 3861.14

kB_eV_per_K = 8.617333262e-5

# =========================
# ROBUST DATA READER
# =========================

def parse_numeric_rows(path: Path, min_cols: int = 7) -> np.ndarray:
    rows = []
    with path.open("r", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            # Remove common comment lines.
            if line.startswith("#"):
                continue

            # Extract numeric strings, including scientific notation.
            nums = re.findall(
                r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?",
                line
            )

            if len(nums) >= min_cols:
                try:
                    vals = [float(x) for x in nums[:min_cols]]
                    rows.append(vals)
                except ValueError:
                    pass

    if len(rows) == 0:
        raise ValueError(f"No numeric rows found in {path}")

    return np.array(rows, dtype=float)


def find_warmup_file(search_roots):
    candidates = []

    for root in search_roots:
        if not root.exists():
            continue

        for p in root.rglob("*"):
            if not p.is_file():
                continue

            if p.suffix.lower() not in [".dat", ".txt"]:
                continue

            name = p.name.lower()

            # Prefer main warm up style names.
            score = 0
            if "main" in name:
                score += 5
            if "warm" in name:
                score += 5
            if "final" in name:
                score += 4
            if "39.1" in name:
                score += 3
            if "copy" in name:
                score -= 2
            if "noise" in name or "initial" in name:
                score -= 10
            if "cool" in name or "overn" in name:
                score -= 10

            try:
                arr = parse_numeric_rows(p, min_cols=7)
                if arr.shape[0] >= 50:
                    candidates.append((score, arr.shape[0], p))
            except Exception:
                pass

    if not candidates:
        raise FileNotFoundError("Could not find a valid warm up data file with seven numeric columns.")

    candidates = sorted(candidates, key=lambda x: (x[0], x[1]), reverse=True)

    print("Candidate data files:")
    for score, nrows, p in candidates[:10]:
        print(f"score={score:3d}, rows={nrows:4d}, file={p}")

    return candidates[0][2]


warm_file = find_warmup_file(search_roots)
print("\nUsing warm up file:")
print(warm_file)

raw = parse_numeric_rows(warm_file, min_cols=7)

# Columns:
# 0 time
# 1 T
# 2 R1
# 3 R2
# 4 R3
# 5 R4
# 6 R5

# Sort by temperature to match the baseline analysis.
raw = raw[np.argsort(raw[:, 1])]

time = raw[:, 0]
T = raw[:, 1]
R4 = raw[:, 5]

print("\nData check:")
print("rows =", len(raw))
print("T range =", (T.min(), T.max()))
print("R4 range =", (R4.min(), R4.max()))
print("first row =", raw[0])
print("last row =", raw[-1])

# =========================
# R4 TRANSFORM AND RESIDUALS
# =========================

x = 1.0 / T
y = np.log(R4)

y_fit_curvefit = a_curvefit + b_curvefit * x
res = y - y_fit_curvefit

# Also compute a Python refit only as a check, not as the official baseline.
b_python, a_python = np.polyfit(x, y, 1)
res_python = y - (a_python + b_python * x)

Eg_curvefit = 2 * kB_eV_per_K * b_curvefit
Eg_python = 2 * kB_eV_per_K * b_python

print("\nCurveFit R4 fit:")
print("a =", a_curvefit)
print("b =", b_curvefit)
print("Eg =", Eg_curvefit, "eV")
print("residual mean =", np.mean(res))
print("residual std =", np.std(res, ddof=1))

print("\nPython check fit:")
print("a =", a_python)
print("b =", b_python)
print("Eg =", Eg_python, "eV")
print("residual std =", np.std(res_python, ddof=1))

# =========================
# HELPER PLOTTING FUNCTIONS
# =========================

def save_plot(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)


def basic_scatter(xv, yv, xlabel, ylabel, title, filename):
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    ax.plot(xv, yv, marker="o", linestyle="None", markersize=3)
    ax.axhline(0, linestyle=":", linewidth=1)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    save_plot(fig, filename)
    plt.close(fig)


# =========================
# FIGURE 1: TRANSFORMED FIT
# =========================

fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(7.0, 7.0), sharex=True,
    gridspec_kw={"height_ratios": [3, 1]}
)

ax1.plot(x, y, marker="o", linestyle="None", markersize=3, label="data")
x_line = np.linspace(x.min(), x.max(), 400)
ax1.plot(x_line, a_curvefit + b_curvefit * x_line, linewidth=1.5, label="CurveFit fit")
ax1.set_ylabel("ln(R4)")
ax1.set_title("R4 thermistor: linearized fit")
ax1.grid(True, alpha=0.3)
ax1.legend()

ax2.plot(x, res, marker="o", linestyle="None", markersize=3)
ax2.axhline(0, linestyle=":", linewidth=1)
ax2.set_xlabel("1/T (1/K)")
ax2.set_ylabel("residual")
ax2.grid(True, alpha=0.3)

save_plot(fig, "adv_r4_transformed_fit_and_residuals_python.pdf")
plt.close(fig)

# =========================
# FIGURE 2: RESIDUAL VS T
# =========================

basic_scatter(
    T, res,
    "Temperature (K)",
    "residual in ln(R4)",
    "R4 residual vs temperature",
    "adv_r4_residual_vs_temperature_python.pdf"
)

# =========================
# FIGURE 3: RESIDUAL VS TIME
# =========================

basic_scatter(
    time, res,
    "Time (s)",
    "residual in ln(R4)",
    "R4 residual vs time",
    "adv_r4_residual_vs_time_python.pdf"
)

# =========================
# FIGURE 4: HISTOGRAM
# =========================

fig, ax = plt.subplots(figsize=(7.0, 4.5))
ax.hist(res, bins=25)
ax.set_xlabel("residual in ln(R4)")
ax.set_ylabel("count")
ax.set_title("R4 residual histogram")
ax.grid(True, alpha=0.3)
save_plot(fig, "adv_r4_residual_histogram_python.pdf")
plt.close(fig)

# =========================
# AUTOCORRELATION
# =========================

def autocorrelation(series, max_lag):
    s = np.asarray(series, dtype=float)
    s = s - np.mean(s)
    denom = np.dot(s, s)
    vals = []
    for lag in range(1, max_lag + 1):
        vals.append(np.dot(s[:-lag], s[lag:]) / denom)
    return np.array(vals)

max_lag = min(80, len(res) // 2)
acf = autocorrelation(res, max_lag=max_lag)

fig, ax = plt.subplots(figsize=(7.0, 4.5))
ax.plot(np.arange(1, max_lag + 1), acf, marker="o", linestyle="-", markersize=3)
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("lag")
ax.set_ylabel("autocorrelation")
ax.set_title("R4 residual autocorrelation")
ax.grid(True, alpha=0.3)
save_plot(fig, "adv_r4_residual_autocorrelation_python.pdf")
plt.close(fig)

print("\nAutocorrelation:")
print("lag 1 =", acf[0])
if len(acf) >= 5:
    print("lag 5 =", acf[4])
if len(acf) >= 10:
    print("lag 10 =", acf[9])

# =========================
# POWER SPECTRUM
# =========================

# Use median time spacing as approximate sampling interval.
dt = np.median(np.diff(time))
res_centered = res - np.mean(res)

freq = np.fft.rfftfreq(len(res_centered), d=dt)
power = np.abs(np.fft.rfft(res_centered))**2

fig, ax = plt.subplots(figsize=(7.0, 4.5))
ax.plot(freq[1:], power[1:], marker="o", linestyle="-", markersize=3)
ax.set_xlabel("frequency (1/s)")
ax.set_ylabel("power")
ax.set_title("R4 residual power spectrum")
ax.grid(True, alpha=0.3)
save_plot(fig, "adv_r4_residual_power_spectrum_python.pdf")
plt.close(fig)

# =========================
# ROLLING STANDARD DEVIATION
# =========================

window = 15
rolling_std = pd.Series(res).rolling(window=window, center=True).std()
valid = ~rolling_std.isna().to_numpy()

fig, ax = plt.subplots(figsize=(7.0, 4.5))
ax.plot(T[valid], rolling_std.to_numpy()[valid], marker="o", linestyle="-", markersize=3)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel(f"rolling std, window={window}")
ax.set_title("R4 rolling residual standard deviation")
ax.grid(True, alpha=0.3)
save_plot(fig, "adv_r4_rolling_stddev_python.pdf")
plt.close(fig)

# =========================
# EXPORT NUMERICAL SUMMARY
# =========================

summary = pd.DataFrame({
    "quantity": [
        "a_curvefit",
        "b_curvefit",
        "Eg_curvefit_eV",
        "residual_mean",
        "residual_std",
        "a_python_check",
        "b_python_check",
        "Eg_python_check_eV",
        "residual_std_python_check",
        "acf_lag_1",
        "acf_lag_5",
        "acf_lag_10",
        "time_step_median_s"
    ],
    "value": [
        a_curvefit,
        b_curvefit,
        Eg_curvefit,
        np.mean(res),
        np.std(res, ddof=1),
        a_python,
        b_python,
        Eg_python,
        np.std(res_python, ddof=1),
        acf[0],
        acf[4] if len(acf) >= 5 else np.nan,
        acf[9] if len(acf) >= 10 else np.nan,
        dt
    ]
})

summary_path = out_dir / "adv_r4_residual_diagnostics_summary_python.csv"
summary.to_csv(summary_path, index=False)

print("\nSummary saved:")
print(summary_path)
print(summary)
