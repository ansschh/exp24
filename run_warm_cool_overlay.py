from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

# =========================================
# Warm up versus cool down analysis
# =========================================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

# =========================================
# Robust reader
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


def score_file(path: Path):
    name = path.name.lower()
    score_warm = 0
    score_cool = 0
    score_overnight = 0

    if "main" in name:
        score_warm += 6
    if "warm" in name:
        score_warm += 6
    if "final" in name:
        score_warm += 4
    if "39.1" in name:
        score_warm += 3

    if "cool" in name:
        score_cool += 10
    if "cooldown" in name:
        score_cool += 10

    if "overn" in name:
        score_overnight += 10
    if "night" in name:
        score_overnight += 8

    if "noise" in name or "initial" in name:
        score_warm -= 20
        score_cool -= 20
        score_overnight -= 20

    return score_warm, score_cool, score_overnight


def find_candidate_files():
    candidates = []

    for root in search_roots:
        if not root.exists():
            continue

        for p in root.rglob("*"):
            if not p.is_file():
                continue

            if p.suffix.lower() not in [".dat", ".txt"]:
                continue

            try:
                arr = parse_numeric_rows(p)
            except Exception:
                continue

            if arr.shape[0] < 20:
                continue

            sw, sc, so = score_file(p)

            candidates.append({
                "path": p,
                "rows": arr.shape[0],
                "T_min": arr[:, 1].min(),
                "T_max": arr[:, 1].max(),
                "warm_score": sw,
                "cool_score": sc,
                "overnight_score": so,
            })

    if not candidates:
        raise FileNotFoundError("No usable data files found.")

    return pd.DataFrame(candidates)


files = find_candidate_files()

print("Candidate files:")
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 20)
print(files.sort_values(["warm_score", "cool_score", "rows"], ascending=False).to_string(index=False))

warm_row = files.sort_values(["warm_score", "rows"], ascending=False).iloc[0]
warm_path = Path(warm_row["path"])

cool_pool = files[
    (files["cool_score"] > 0) | (files["overnight_score"] > 0)
].copy()

if cool_pool.empty:
    raise FileNotFoundError("No cool down or overnight candidate found.")

cool_pool = cool_pool.sort_values(["cool_score", "overnight_score", "rows"], ascending=False)

print("\nSelected warm file:")
print(warm_path)

print("\nCool candidates:")
print(cool_pool.to_string(index=False))

# Use all cool candidates so we can detect duplicates and choose the useful one.
warm = parse_numeric_rows(warm_path)
warm = warm[np.argsort(warm[:, 1])]

# Column map.
cols = {
    "R1": 2,
    "R2": 3,
    "R3": 4,
    "R4": 5,
    "R5": 6,
}

labels = {
    "R1": "semiconductor rod",
    "R2": "commercial resistor",
    "R3": "copper",
    "R4": "thermistor",
    "R5": "manganin",
}

# =========================================
# Helper functions
# =========================================

def average_duplicates_by_T(arr, ycol, decimals=3):
    df = pd.DataFrame({
        "T": arr[:, 1],
        "y": arr[:, ycol],
        "time": arr[:, 0],
    })

    df["T_round"] = df["T"].round(decimals)

    g = df.groupby("T_round", as_index=False).agg(
        T=("T", "mean"),
        y=("y", "mean"),
        time=("time", "mean"),
        n=("y", "size"),
    )

    g = g.sort_values("T")

    return g["T"].to_numpy(), g["y"].to_numpy(), g["time"].to_numpy(), g["n"].to_numpy()


def interp_on_overlap(Ta, ya, Tb, yb, step=0.5):
    lo = max(np.min(Ta), np.min(Tb))
    hi = min(np.max(Ta), np.max(Tb))

    if hi <= lo:
        return None

    grid = np.arange(lo, hi + step / 2, step)

    ya_i = np.interp(grid, Ta, ya)
    yb_i = np.interp(grid, Tb, yb)

    return grid, ya_i, yb_i


def local_derivative(T, y):
    return np.gradient(y, T)


def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)


def compare_arrays_for_duplicate(a, b):
    if a.shape != b.shape:
        return False, np.nan
    diff = np.nanmax(np.abs(a - b))
    return diff < 1e-12, diff


# =========================================
# Analyze each cool candidate
# =========================================

all_rows = []

for _, row in cool_pool.iterrows():
    cool_path = Path(row["path"])
    cool = parse_numeric_rows(cool_path)
    cool_sorted_T = cool[np.argsort(cool[:, 1])]

    duplicate, maxdiff = compare_arrays_for_duplicate(warm, cool)

    print("\nAnalyzing cool candidate:")
    print(cool_path)
    print("rows =", cool.shape[0])
    print("T range =", cool[:, 1].min(), cool[:, 1].max())
    print("exact duplicate of warm =", duplicate, "maxdiff =", maxdiff)

    fig, axes = plt.subplots(5, 1, figsize=(8, 14), sharex=True)

    for ax, sample in zip(axes, ["R1", "R2", "R3", "R4", "R5"]):
        ycol = cols[sample]

        Tw, Yw, _, _ = average_duplicates_by_T(warm, ycol)
        Tc, Yc, _, _ = average_duplicates_by_T(cool, ycol)

        ax.plot(Tw, Yw, marker="o", linestyle="None", markersize=2.5, label="warm")
        ax.plot(Tc, Yc, marker="o", linestyle="None", markersize=2.5, label="cool")
        ax.set_ylabel(sample)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)

    axes[-1].set_xlabel("Temperature (K)")
    fig.suptitle(f"Warm versus cool overlay: {cool_path.name}")
    savefig(fig, f"adv_hysteresis_overlay_{cool_path.stem}.pdf")
    plt.close(fig)

    # Hysteresis metrics per sample.
    fig, axes = plt.subplots(5, 1, figsize=(8, 14), sharex=True)

    for ax, sample in zip(axes, ["R1", "R2", "R3", "R4", "R5"]):
        ycol = cols[sample]

        Tw, Yw, _, _ = average_duplicates_by_T(warm, ycol)
        Tc, Yc, _, _ = average_duplicates_by_T(cool, ycol)

        result = interp_on_overlap(Tw, Yw, Tc, Yc, step=0.5)

        if result is None or len(result[0]) < 3:
            all_rows.append({
                "cool_file": cool_path.name,
                "duplicate_of_warm": duplicate,
                "sample": sample,
                "status": "no_overlap" if result is None else "overlap_too_narrow",
                "T_overlap_min": float(result[0].min()) if result is not None else np.nan,
                "T_overlap_max": float(result[0].max()) if result is not None else np.nan,
                "n_grid": int(len(result[0])) if result is not None else 0,
            })
            ax.text(0.5, 0.5, "overlap too narrow", transform=ax.transAxes,
                    ha="center", va="center")
            ax.set_ylabel(sample)
            ax.grid(True, alpha=0.3)
            continue

        grid, Yw_i, Yc_i = result

        delta = Yc_i - Yw_i
        frac = delta / np.maximum(np.abs(Yw_i), 1e-30)

        # Equivalent temperature error from warm derivative.
        dYdT = local_derivative(grid, Yw_i)
        ok = np.isfinite(dYdT) & (np.abs(dYdT) > np.nanpercentile(np.abs(dYdT), 20))

        deltaT_equiv = np.full_like(delta, np.nan)
        deltaT_equiv[ok] = delta[ok] / dYdT[ok]

        ax.plot(grid, delta, marker="o", linestyle="None", markersize=2.5)
        ax.axhline(0, linestyle=":", linewidth=1)
        ax.set_ylabel(sample)
        ax.grid(True, alpha=0.3)

        all_rows.append({
            "cool_file": cool_path.name,
            "duplicate_of_warm": duplicate,
            "sample": sample,
            "status": "ok",
            "T_overlap_min": float(grid.min()),
            "T_overlap_max": float(grid.max()),
            "n_grid": int(len(grid)),
            "median_delta_R": float(np.nanmedian(delta)),
            "mad_delta_R": float(np.nanmedian(np.abs(delta - np.nanmedian(delta)))),
            "max_abs_delta_R": float(np.nanmax(np.abs(delta))),
            "median_frac_delta": float(np.nanmedian(frac)),
            "max_abs_frac_delta": float(np.nanmax(np.abs(frac))),
            "median_abs_deltaT_equiv_K": float(np.nanmedian(np.abs(deltaT_equiv))),
            "p90_abs_deltaT_equiv_K": float(np.nanpercentile(np.abs(deltaT_equiv), 90)),
        })

    axes[-1].set_xlabel("Temperature (K)")
    fig.suptitle(f"Cool minus warm resistance difference: {cool_path.name}")
    savefig(fig, f"adv_hysteresis_deltaR_{cool_path.stem}.pdf")
    plt.close(fig)

summary = pd.DataFrame(all_rows)
summary_path = out_dir / "adv_hysteresis_warm_cool_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nHysteresis summary:")
print(summary.to_string(index=False))
print("\nSaved:")
print(summary_path)

# =========================================
# Best usable cool file selection
# =========================================

usable = summary[
    (summary["status"] == "ok")
    & (~summary["duplicate_of_warm"].astype(bool))
].copy()

if usable.empty:
    print("\nNo nonduplicate cool file with overlap was found.")
else:
    grouped = usable.groupby("cool_file").agg(
        samples=("sample", "count"),
        median_abs_deltaT_equiv_K=("median_abs_deltaT_equiv_K", "median"),
        p90_abs_deltaT_equiv_K=("p90_abs_deltaT_equiv_K", "median"),
        max_abs_frac_delta=("max_abs_frac_delta", "median"),
    ).reset_index()

    print("\nBest usable cool file candidates:")
    print(grouped.sort_values("samples", ascending=False).to_string(index=False))
