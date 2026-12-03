# tool/plotting/plot_heatmap_above200.py

import os, glob
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import seaborn as sns

# -------- Paths --------
HMMR_ROOT = "/path/to/spider_opsin/12_profileHMM"

SCANS_ROOT = os.path.join(HMMR_ROOT, "scans")
FIG_DIR    = os.path.join(HMMR_ROOT, "figs", "seaborn_heatmap")
os.makedirs(FIG_DIR, exist_ok=True)

CLADE_ORDER = ["LWS_RH1", "LWS_RH2", "LWS_RH2B", "MWS", "SWS_RH3", "RH7", "Arthropsin", "Peropsin", "Pteropsin"]

# -------- Theme (Nature-like, crisp) --------
sns.set_theme(style="whitegrid", context="talk",
              rc={
                  "font.family":"sans-serif",
                  "font.sans-serif":["Arial","DejaVu Sans","Liberation Sans"],
                  "figure.dpi":150,
                  "savefig.dpi":300,
                  "savefig.bbox":"tight",
                  "savefig.pad_inches":0.1,
                  "pdf.fonttype":42,  # embed TrueType
                  "ps.fonttype":42,
              })

# -------- Load & normalize --------
def load_all():
    rows_a, rows_b = [], []
    for run_dir in sorted(glob.glob(os.path.join(SCANS_ROOT, "*"))):
        if not os.path.isdir(run_dir) or os.path.basename(run_dir).startswith("_"):
            continue
        run_id = os.path.basename(run_dir).split(".")[0]
        pa = os.path.join(run_dir, "all_hits.tsv")
        pb = os.path.join(run_dir, "assigned.tsv")
        if os.path.exists(pa):
            df = pd.read_csv(pa, sep="\t")
            df["run_id"] = run_id
            rows_a.append(df)
        if os.path.exists(pb):
            df = pd.read_csv(pb, sep="\t")
            df["run_id"] = run_id
            rows_b.append(df)
    A = pd.concat(rows_a, ignore_index=True) if rows_a else pd.DataFrame()
    B = pd.concat(rows_b, ignore_index=True) if rows_b else pd.DataFrame()
    return A, B

def norm_clade(s: str) -> str:
    s = str(s)
    for suf in (".c98",".c95",".hmm"):
        if s.endswith(suf):
            s = s[:-len(suf)]
    return s.replace(":", "_").replace("-", "_")

A, B = load_all()
if A.empty or B.empty:
    raise SystemExit("No results found to plot.")

A["clade"]           = A["clade"].map(norm_clade)
B["assigned_clade"]  = B["assigned_clade"].map(norm_clade)

# numeric safety
for df, cols in [(A,["domain_bitscore","hmm_coverage"]),
                 (B,["best_domain_bitscore","best_hmm_coverage"])]:
    for c in cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

# enforce consistent order
A["clade"] = pd.Categorical(A["clade"], categories=CLADE_ORDER, ordered=True)
B["assigned_clade"] = pd.Categorical(B["assigned_clade"], categories=CLADE_ORDER, ordered=True)

# -------- helpers --------
def whisker_high(vals: np.ndarray) -> float:
    """Top whisker per Matplotlib/Seaborn rule (Q3 + 1.5 IQR, capped by max data <= fence)."""
    vals = np.asarray(vals)
    vals = vals[~np.isnan(vals)]
    if vals.size == 0:
        return np.nan
    q1, q3 = np.percentile(vals, [25, 75])
    iqr = q3 - q1
    fence = q3 + 1.5 * iqr
    return np.max(vals[vals <= fence]) if np.any(vals <= fence) else np.max(vals)

def add_n_labels_seaborn(ax, x_labels, data_by_label, ypad_frac=0.03, fontsize=9):
    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin
    ax.set_ylim(ymin, ymax + 0.10*yr)  # headroom
    for i, lab in enumerate(x_labels, start=1):
        vals = data_by_label.get(lab, np.array([]))
        if vals.size == 0:
            continue
        y_hi = whisker_high(vals)
        ax.text(i-1, y_hi + ypad_frac*yr, f"n={len(vals)}",
                ha="center", va="bottom", fontsize=fontsize, transform=ax.get_xaxis_transform())
        # Note: transform trick keeps x in categorical coords; y is set by data limits



# ---------- Heatmap: run × clade counts, 0-inclusive log-like scale ----------
BITSCORE_THRESHOLD = 200.0

# 1. Filter by bitscore ≥ 200
B_high = B[B["best_domain_bitscore"] >= BITSCORE_THRESHOLD].copy()

# 2. Group counts for filtered data
counts = (B_high.groupby(["run_id", "assigned_clade"]).size()
           .unstack(fill_value=0)
           .reindex(columns=CLADE_ORDER).fillna(0).astype(int))

if not counts.empty:
    vmax = counts.values.max()
    vmin = 0

    # 3. Linear ticks: 0 to vmax
    tick_max = min(15, vmax)
    ticks = list(range(0, tick_max + 1))

    plt.figure(figsize=(max(8, 1.2*counts.shape[1]), max(6, 0.5*counts.shape[0])))
    ax = sns.heatmap(
        counts, cmap="viridis", vmin=vmin, vmax=vmax,
        linewidths=0.2, linecolor="white",
        cbar_kws={"label": "Count", "ticks": ticks}
    )
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title(f"Top Hits (bitscore ≥ {BITSCORE_THRESHOLD}) — Counts by run × clade")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, f"run_clade_counts_heatmap_bitscore{int(BITSCORE_THRESHOLD)}.png"))
    plt.savefig(os.path.join(FIG_DIR, f"run_clade_counts_heatmap_bitscore{int(BITSCORE_THRESHOLD)}.pdf"))
    plt.close()
