from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re
from scipy.optimize import least_squares

# =========================================
# Temperature error inversion for R1 and R4
# =========================================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

kB = 8.617333262e-5
f300_Ge = 5.4e-10

# =========================================
# Data loading
# =========================================

def parse_numeric_rows(path: Path, min_cols: int = 7) -> np.ndarray:
    rows = []
    with path.open("r", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            nums = re.findall(
                r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?",
                line
            )

            if len(nums) >= min_cols:
                rows.append([float(x) for x in nums[:min_cols]])

    if not rows:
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
            score = 0
            if "main" in name:
                score += 5
            if "warm" in name:
                score += 5
            if "final" in name:
                score += 4
            if "noise" in name or "initial" in name:
                score -= 10
            if "cool" in name or "overn" in name:
                score -= 10

            try:
                arr = parse_numeric_rows(p)
                if arr.shape[0] >= 50:
                    candidates.append((score, arr.shape[0], p))
            except Exception:
                pass

    if not candidates:
        raise FileNotFoundError("No valid warm up file found.")

    candidates = sorted(candidates, key=lambda z: (z[0], z[1]), reverse=True)

    print("Using file:")
    print(candidates[0][2])

    return candidates[0][2]


warm_file = find_warmup_file(search_roots)
raw = parse_numeric_rows(warm_file)
raw = raw[np.argsort(raw[:, 1])]

time = raw[:, 0]
T = raw[:, 1]
R1 = raw[:, 2]
R4 = raw[:, 5]

logR1 = np.log(R1)
logR4 = np.log(R4)

dTdt = np.gradient(T, time)

print("rows =", len(T))
print("T range =", T.min(), T.max())
print("median dTdt =", np.median(dTdt))

# =========================================
# Fit R4 prefactor model
# ln R4 = A + B/T + C ln T
# =========================================

X4 = np.column_stack([np.ones_like(T), 1/T, np.log(T)])
beta4, *_ = np.linalg.lstsq(X4, logR4, rcond=None)

A4, B4, C4 = beta4
yhat4 = X4 @ beta4
res4 = logR4 - yhat4

dydT4 = -B4/T**2 + C4/T

print("\nR4 prefactor model")
print("A4 =", A4)
print("B4 =", B4)
print("C4 =", C4)
print("R4 resid std =", np.std(res4, ddof=3))

# =========================================
# Fit R1 doped free m model
# R = A T^m / sqrt(d^2 + 4 fi^2)
# =========================================

def fi_fraction(T, Eg, f300=f300_Ge):
    return f300 * (T/300.0)**1.5 * np.exp(
        -Eg/(2*kB) * (1/T - 1/300.0)
    )

def logR1_model(params):
    logA, logd, Eg, m = params
    d = np.exp(logd)
    fi = fi_fraction(T, Eg)
    carrier = np.sqrt(d**2 + 4*fi**2)
    return logA + m*np.log(T) - np.log(carrier)

def r1_residual_func(params):
    return logR1 - logR1_model(params)

p0 = np.array([np.log(4.46e-10), np.log(5.0e-9), 0.723, 1.66])
lo = np.array([np.log(1e-20), np.log(1e-13), 0.2, -5.0])
hi = np.array([np.log(1e10), np.log(1e-4), 1.5, 8.0])

fit1 = least_squares(
    r1_residual_func,
    p0,
    bounds=(lo, hi),
    max_nfev=50000,
    xtol=1e-12,
    ftol=1e-12,
    gtol=1e-12
)

params1 = fit1.x
logA1, logd1, Eg1, m1 = params1

yhat1 = logR1_model(params1)
res1 = logR1 - yhat1

# Numerical derivative because model is nonlinear.
dydT1 = np.gradient(yhat1, T)

print("\nR1 doped free m model")
print("logA =", logA1)
print("d =", np.exp(logd1))
print("Eg =", Eg1)
print("m =", m1)
print("R1 resid std =", np.std(res1, ddof=4))

# =========================================
# Implied temperature error
# =========================================

deltaT4 = res4 / dydT4
deltaT1 = res1 / dydT1

# R1 derivative is near zero at the peak, so temperature inversion is unstable there.
# Mask points where derivative is too small or implied temperature is absurd.
mask4 = np.isfinite(deltaT4) & (np.abs(deltaT4) < 20)

threshold1 = np.nanpercentile(np.abs(dydT1), 25)
mask1 = (
    np.isfinite(deltaT1)
    & (np.abs(deltaT1) < 20)
    & (np.abs(dydT1) > threshold1)
)

common_mask = mask1 & mask4

def rolling_median(arr, window=11):
    return pd.Series(arr).rolling(window=window, center=True, min_periods=3).median().to_numpy()

deltaT1_smooth = rolling_median(deltaT1)
deltaT4_smooth = rolling_median(deltaT4)

res1_smooth = rolling_median(res1)
res4_smooth = rolling_median(res4)

# Correlations on stable common region.
corr_res = np.corrcoef(res1[common_mask], res4[common_mask])[0, 1]
corr_deltaT = np.corrcoef(deltaT1[common_mask], deltaT4[common_mask])[0, 1]

print("\nCommon temperature error test")
print("R1 derivative threshold =", threshold1)
print("common valid points =", common_mask.sum())
print("corr residuals R1 vs R4 =", corr_res)
print("corr implied deltaT R1 vs R4 =", corr_deltaT)

# =========================================
# Scan delay and self heating diagnostics
# =========================================

delay1 = deltaT1 / dTdt
delay4 = deltaT4 / dTdt

valid_delay1 = mask1 & np.isfinite(delay1) & (np.abs(delay1) < 1000)
valid_delay4 = mask4 & np.isfinite(delay4) & (np.abs(delay4) < 1000)

def linfit_r2(x, y):
    good = np.isfinite(x) & np.isfinite(y)
    X = np.column_stack([np.ones(good.sum()), x[good]])
    beta, *_ = np.linalg.lstsq(X, y[good], rcond=None)
    yhat = X @ beta
    ss_res = np.sum((y[good] - yhat)**2)
    ss_tot = np.sum((y[good] - np.mean(y[good]))**2)
    r2 = 1 - ss_res/ss_tot
    return beta, r2

# Self heating under constant current suggests deltaT proportional to R.
beta_self1, r2_self1 = linfit_r2(R1[mask1], deltaT1[mask1])
beta_self4, r2_self4 = linfit_r2(R4[mask4], deltaT4[mask4])

print("\nScan delay diagnostics")
print("median implied delay R1 =", np.nanmedian(delay1[valid_delay1]), "s")
print("median implied delay R4 =", np.nanmedian(delay4[valid_delay4]), "s")
print("IQR implied delay R1 =", np.nanpercentile(delay1[valid_delay1], [25, 75]))
print("IQR implied delay R4 =", np.nanpercentile(delay4[valid_delay4], [25, 75]))

print("\nSelf heating diagnostic, deltaT = a + b R")
print("R1 fit a,b =", beta_self1, "R^2 =", r2_self1)
print("R4 fit a,b =", beta_self4, "R^2 =", r2_self4)

# =========================================
# Plots
# =========================================

def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)

# Residuals together.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, res1/np.std(res1, ddof=4), marker="o", linestyle="None", markersize=3, label="R1 residual z score")
ax.plot(T, res4/np.std(res4, ddof=3), marker="o", linestyle="None", markersize=3, label="R4 residual z score")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("normalized residual")
ax.set_title("R1 and R4 residual coherence")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_r4_residual_coherence.pdf")
plt.close(fig)

# Implied delta T.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T[mask1], deltaT1[mask1], marker="o", linestyle="None", markersize=3, alpha=0.35, label="R1 implied delta T")
ax.plot(T[mask4], deltaT4[mask4], marker="o", linestyle="None", markersize=3, alpha=0.35, label="R4 implied delta T")
ax.plot(T, deltaT1_smooth, linewidth=2, label="R1 rolling median")
ax.plot(T, deltaT4_smooth, linewidth=2, label="R4 rolling median")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("implied delta T (K)")
ax.set_title("Residuals converted to implied temperature error")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_r4_implied_deltaT.pdf")
plt.close(fig)

# Implied scan delay.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T[valid_delay1], delay1[valid_delay1], marker="o", linestyle="None", markersize=3, alpha=0.45, label="R1")
ax.plot(T[valid_delay4], delay4[valid_delay4], marker="o", linestyle="None", markersize=3, alpha=0.45, label="R4")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("implied scan delay (s)")
ax.set_title("Temperature residual interpreted as channel timing delay")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_r4_implied_scan_delay.pdf")
plt.close(fig)

# Self heating.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(R1[mask1], deltaT1[mask1], marker="o", linestyle="None", markersize=3, alpha=0.6, label=f"R1, R2={r2_self1:.2f}")
ax.plot(R4[mask4], deltaT4[mask4], marker="o", linestyle="None", markersize=3, alpha=0.6, label=f"R4, R2={r2_self4:.2f}")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("resistance (ohm)")
ax.set_ylabel("implied delta T (K)")
ax.set_title("Self heating test: implied delta T vs resistance")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_r4_self_heating_test.pdf")
plt.close(fig)

# Derivative stability.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, dydT1, label="d ln R1 model / dT")
ax.plot(T, dydT4, label="d ln R4 model / dT")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("derivative per K")
ax.set_title("Model temperature sensitivity")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_r4_model_derivatives.pdf")
plt.close(fig)

# =========================================
# Export summary
# =========================================

summary = pd.DataFrame({
    "quantity": [
        "R4_A",
        "R4_B",
        "R4_C",
        "R4_resid_std",
        "R1_Eg_eV",
        "R1_d",
        "R1_m",
        "R1_resid_std",
        "R1_derivative_threshold",
        "common_valid_points",
        "corr_residuals_R1_R4",
        "corr_implied_deltaT_R1_R4",
        "median_delay_R1_s",
        "median_delay_R4_s",
        "self_heat_R1_intercept_K",
        "self_heat_R1_slope_K_per_ohm",
        "self_heat_R1_R2",
        "self_heat_R4_intercept_K",
        "self_heat_R4_slope_K_per_ohm",
        "self_heat_R4_R2",
    ],
    "value": [
        A4,
        B4,
        C4,
        np.std(res4, ddof=3),
        Eg1,
        np.exp(logd1),
        m1,
        np.std(res1, ddof=4),
        threshold1,
        int(common_mask.sum()),
        corr_res,
        corr_deltaT,
        np.nanmedian(delay1[valid_delay1]),
        np.nanmedian(delay4[valid_delay4]),
        beta_self1[0],
        beta_self1[1],
        r2_self1,
        beta_self4[0],
        beta_self4[1],
        r2_self4,
    ]
})

summary_path = out_dir / "adv_r1_r4_temperature_error_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nSummary")
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 20)
print(summary.to_string(index=False))
print("\nSaved:", summary_path)
