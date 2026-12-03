#/spider_opsin/tool/plotting/plot_hmmr_opsin_violin_sns.py
import os, glob
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import seaborn as sns



# ---------- Paths ----------
HMMR_ROOT = "/path/to/spider_opsin/12_profileHMM"
#HMMR_ROOT = "/path/to/spider_opsin/12_profileHMM/Analysis_1"
SCANS_ROOT = os.path.join(HMMR_ROOT, "scans")
FIG_DIR    = os.path.join(HMMR_ROOT, "figs", "sns_violin_figs")
os.makedirs(FIG_DIR, exist_ok=True)

# Fixed clade order for all plots
CLADE_ORDER = ["LWS_RH1", "LWS_RH2", "LWS_RH2B", "MWS", "SWS_RH3", "RH7", "Arthropsin", "Peropsin", "Pteropsin"]

# ---------- “Minimal” style ----------
sns.set_theme(style="whitegrid", context="talk",
              rc={
                "font.family": "sans-serif",
                "font.sans-serif": ["Arial","DejaVu Sans","Liberation Sans"],
                "figure.dpi": 150,
                "savefig.dpi": 300,
                "savefig.bbox": "tight",
                "savefig.pad_inches": 0.1,
                "pdf.fonttype": 42, "ps.fonttype": 42
              })

# ---------- Load results ----------
def load_all():
    rows_a, rows_b = [], []
    for run_dir in sorted(glob.glob(os.path.join(SCANS_ROOT, "*"))):
        base = os.path.basename(run_dir)
        if not os.path.isdir(run_dir) or base.startswith("_"):
            continue
        run_id = base.split(".")[0]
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

A["clade"] = A["clade"].map(norm_clade)
B["assigned_clade"] = B["assigned_clade"].map(norm_clade)

# numeric safety
for df, cols in [(A,["domain_bitscore","hmm_coverage"]),
                 (B,["best_domain_bitscore","best_hmm_coverage"])]:
    for c in cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

# enforce consistent order
A["clade"] = pd.Categorical(A["clade"], categories=CLADE_ORDER, ordered=True)
B["assigned_clade"] = pd.Categorical(B["assigned_clade"], categories=CLADE_ORDER, ordered=True)

# ---------- helpers ----------
def whisker_like_height(vals: np.ndarray) -> float:
    """Use 95th percentile as a robust 'top' for label placement (avoids outliers)."""
    vals = np.asarray(vals)
    vals = vals[~np.isnan(vals)]
    if vals.size == 0:
        return np.nan
    return float(np.percentile(vals, 95))

def add_n_labels_violin(ax, order, series_by_label, ypad_frac=0.03, fontsize=9):
    """Place n= labels above each violin near the 95th percentile of data."""
    ymin, ymax = ax.get_ylim()
    yr = ymax - ymin
    # Add headroom
    ax.set_ylim(ymin, ymax + 0.12*yr)
    for i, lab in enumerate(order):
        vals = series_by_label.get(lab)
        if vals is None or len(vals) == 0:
            continue
        y = whisker_like_height(vals)
        ax.text(i, y + ypad_frac*yr, f"n={len(vals)}",
                ha="center", va="bottom", fontsize=fontsize)

# ---------- Scatter: coverage vs bit score (top hits) ----------
if {"best_hmm_coverage","best_domain_bitscore","assigned_clade"}.issubset(B.columns):
    plt.figure(figsize=(9,6))
    sns.scatterplot(
        data=B, x="best_hmm_coverage", y="best_domain_bitscore",
        hue="assigned_clade", hue_order=CLADE_ORDER,
        alpha=0.5, s=14, linewidth=0
    )
    plt.axhline(200, ls="--", lw=1, color="r")
    plt.xlabel("HMM coverage")
    plt.ylabel("Domain bit score")
    plt.title("Top Hits — Coverage vs bit score")
    plt.legend(markerscale=2, fontsize=9, frameon=False)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "coverage_vs_bitscore_by_clade.png"))
    plt.savefig(os.path.join(FIG_DIR, "coverage_vs_bitscore_by_clade.pdf"))
    plt.close()

# ---------- Violin: coverage by clade (top hits) ----------
cov_df = B.dropna(subset=["assigned_clade","best_hmm_coverage"])
if not cov_df.empty:
    plt.figure(figsize=(max(8, 1.2*cov_df["assigned_clade"].nunique()), 5))
    ax = sns.violinplot(
        data=cov_df, x="assigned_clade", y="best_hmm_coverage",
        order=CLADE_ORDER, inner="quartile", cut=0, scale="width",
        linewidth=1.0, palette="colorblind"
    )
    sns.despine(ax=ax)
    plt.xticks(rotation=45, ha="right")
    plt.xlabel("")
    plt.ylabel("HMM coverage")
    plt.title(" Top Hits — Coverage by clade")
    grouped = {k: v["best_hmm_coverage"].values for k,v in cov_df.groupby("assigned_clade")}
    present_order = [c for c in CLADE_ORDER if c in grouped]
    add_n_labels_violin(ax, present_order, grouped)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "coverage_violin_by_clade.png"))
    plt.savefig(os.path.join(FIG_DIR, "coverage_violin_by_clade.pdf"))
    plt.close()

# ---------- Violin: bit score by clade (top hits) ----------
bs_df = B.dropna(subset=["assigned_clade","best_domain_bitscore"])
if not bs_df.empty:
    plt.figure(figsize=(max(8, 1.2*bs_df["assigned_clade"].nunique()), 5))
    ax = sns.violinplot(
        data=bs_df, x="assigned_clade", y="best_domain_bitscore",
        order=CLADE_ORDER, inner="quartile", cut=0, scale="width",
        linewidth=1.0, palette="colorblind"
    )
    sns.despine(ax=ax)
    plt.xticks(rotation=45, ha="right")
    plt.xlabel("")
    plt.ylabel("Domain bit score")
    plt.title("Top Hit — Bit score by clade ")
    grouped = {k: v["best_domain_bitscore"].values for k,v in bs_df.groupby("assigned_clade")}
    present_order = [c for c in CLADE_ORDER if c in grouped]
    add_n_labels_violin(ax, present_order, grouped)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "bitscore_violin_by_clade.png"))
    plt.savefig(os.path.join(FIG_DIR, "bitscore_violin_by_clade.pdf"))
    plt.close()

# ---------- Heatmap: run × clade counts, 0-inclusive log-like scale ----------
counts = (B.groupby(["run_id","assigned_clade"]).size()
            .unstack(fill_value=0)
            .reindex(columns=CLADE_ORDER).fillna(0).astype(int))

if not counts.empty:
    vmax = counts.values.max()
    # SymLogNorm includes zero, behaves ~log above 1
    norm = SymLogNorm(linthresh=1, linscale=1, vmin=0, vmax=max(1, vmax), base=10)
    # choose ticks at 0,1,10,100,1000 (only those <= vmax)
    tick_candidates = [0, 1, 10, 100, 1000, 10000]
    ticks = [t for t in tick_candidates if t <= max(1, vmax)]
    plt.figure(figsize=(max(8, 1.2*counts.shape[1]), max(6, 0.5*counts.shape[0])))
    ax = sns.heatmap(
        counts, cmap="viridis", norm=norm, linewidths=0.2, linecolor="white",
        cbar_kws={"label": "Count (symlog scale)", "ticks": ticks}
    )
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title("Top Hits — Counts by run × clade")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "run_clade_counts_heatmap.png"))
    plt.savefig(os.path.join(FIG_DIR, "run_clade_counts_heatmap.pdf"))
    plt.close()

# ---------- Save merged tables (handy later) ----------
A.to_csv(os.path.join(SCANS_ROOT, "_merged_all_hits.tsv"), sep="\t", index=False)
B.to_csv(os.path.join(SCANS_ROOT, "_merged_assigned.tsv"), sep="\t", index=False)

print(f"[✓] Plots written to: {FIG_DIR}")
