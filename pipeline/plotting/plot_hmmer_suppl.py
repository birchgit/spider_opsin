import os, glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# -------- Paths --------
HMMR_ROOT  = "/path/to/spider_opsin/12_profileHMM"
SCANS_ROOT = os.path.join(HMMR_ROOT, "scans")

# Dedicated output folder for SUPPL fig
FIG_DIR = os.path.join(HMMR_ROOT, "figs", "locked_figs")
os.makedirs(FIG_DIR, exist_ok=True)

CLADE_ORDER = ["LWS_RH1", "LWS_RH2", "LWS_RH2B", "MWS", "SWS_RH3",
               "RH7", "Arthropsin", "Peropsin", "Pteropsin"]

## -------- Style (minimal, consistent) --------
sns.set_theme(
    style="ticks",   # keep ticks, not whitegrid
    context="paper",
    rc={
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.1,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

TITLE_FS      = 14
AXISLABEL_FS  = 13
TICK_FS       = 10
PANELLABEL_FS = 16


def norm_clade(s: str) -> str:
    s = str(s)
    for suf in (".c98", ".c95", ".hmm"):
        if s.endswith(suf):
            s = s[:-len(suf)]
    return s.replace(":", "_").replace("-", "_")

def load_all_hits():
    rows = []
    for run_dir in sorted(glob.glob(os.path.join(SCANS_ROOT, "*"))):
        if not os.path.isdir(run_dir) or os.path.basename(run_dir).startswith("_"):
            continue
        run_id = os.path.basename(run_dir).split(".")[0]
        pa = os.path.join(run_dir, "all_hits.tsv")
        if os.path.exists(pa):
            df = pd.read_csv(pa, sep="\t")
            df["run_id"] = run_id
            rows.append(df)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()

def main():
    A = load_all_hits()
    if A.empty:
        raise SystemExit("No all_hits.tsv found under scans/*/")

    # Normalize + numeric safety
    A["clade"] = A["clade"].map(norm_clade)
    A["clade"] = pd.Categorical(A["clade"], categories=CLADE_ORDER, ordered=True)

    for c in ["domain_bitscore", "hmm_coverage"]:
        if c not in A.columns:
            raise SystemExit(f"Missing column in all_hits.tsv: {c}")
        A[c] = pd.to_numeric(A[c], errors="coerce")

    plot_df = A.dropna(subset=["clade", "domain_bitscore", "hmm_coverage"]).copy()

    # ----- Build SUPPL FIG (A+B) -----
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(14, 6),
        gridspec_kw={"width_ratios": [1.6, 1.0]}
    )
    axes = [ax1, ax2]

    # Panel A: all hits scatter
    sns.scatterplot(
        data=plot_df,
        x="hmm_coverage",
        y="domain_bitscore",
        hue="clade",
        hue_order=CLADE_ORDER,
        alpha=0.35,
        s=10,
        linewidth=0,
        ax=ax1
    )
    ax1.set_title("All hits: coverage vs bit score", fontsize=TITLE_FS)
    ax1.set_xlabel("pHMM coverage", fontsize=AXISLABEL_FS)
    ax1.set_ylabel("Domain bit score", fontsize=AXISLABEL_FS)
    ax1.tick_params(axis="both", labelsize=TICK_FS)
    ax1.legend(title="", markerscale=1.5, fontsize=10, frameon=False, loc="upper left")

    # Panel B: clade distribution (all hits)
    counts = (plot_df["clade"]
              .value_counts()
              .reindex(CLADE_ORDER)
              .fillna(0)
              .astype(int))

    bar_df = counts.reset_index()
    bar_df.columns = ["clade", "count"]

    sns.barplot(
        data=bar_df,
        x="clade",
        y="count",
        order=CLADE_ORDER,
        ax=ax2
    )
    ax2.set_title("All-hits: Clade distribution", fontsize=TITLE_FS)
    ax2.set_ylabel("Count", fontsize=AXISLABEL_FS)
    ax2.tick_params(axis="both", labelsize=TICK_FS)
    ax2.tick_params(axis="x", rotation=45)

    # label counts on bars (quick readability)
    y_max = bar_df["count"].max() if len(bar_df) else 0
    ax2.set_ylim(0, y_max * 1.15 + 1)
    for i, row in enumerate(bar_df.itertuples(index=False)):
        ax2.text(i, row.count + max(1, 0.02 * y_max), str(row.count),
                 ha="center", va="bottom", fontsize=10)

    panel_labels = ["A", "B"]

    for ax, lab in zip(axes, panel_labels):
        ax.text(
            -0.08, 1.04, lab,
            transform=ax.transAxes,
            ha="right", va="bottom",
            fontsize=PANELLABEL_FS,
            fontweight="bold"
        )

    fig.tight_layout()

    out_png = os.path.join(FIG_DIR, "SUPPL_figX_allHits_scatter_and_clade_distribution.png")
    #out_pdf = os.path.join(FIG_DIR, "SUPPL_allHits_scatter_and_clade_distribution.pdf")
    fig.savefig(out_png)
    #fig.savefig(out_pdf)
    plt.close(fig)

    print(f"[✓] Wrote:\n  {out_png}\n  ") #{out_pdf}

if __name__ == "__main__":
    main()
