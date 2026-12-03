import os, glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# -------- Paths (keep your existing structure) --------
HMMR_ROOT  = "/path/to/spider_opsin/12_profileHMM"
SCANS_ROOT = os.path.join(HMMR_ROOT, "hMMER_scans")

# NEW, dedicated output dir for the locked figure
FIG_DIR = os.path.join(HMMR_ROOT, "figs", "Fig_hmmer")
os.makedirs(FIG_DIR, exist_ok=True)

# Fixed clade order (same as your scripts)
CLADE_ORDER = ["LWS_RH1", "LWS_RH2", "LWS_RH2B", "MWS", "SWS_RH3",
               "RH7", "Arthropsin", "Peropsin", "Pteropsin"]

BITSCORE_CUTOFF = 200

# -------- Style (minimal, consistent) --------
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

# -------- Load & normalize (copied from your existing approach) --------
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
    for suf in (".c98", ".c95", ".hmm"):
        if s.endswith(suf):
            s = s[:-len(suf)]
    return s.replace(":", "_").replace("-", "_")

def main():
    A, B = load_all()
    if A.empty or B.empty:
        raise SystemExit("No results found: expected scans/*/assigned.tsv and all_hits.tsv")

    # Normalize clade names and enforce order
    B["assigned_clade"] = B["assigned_clade"].map(norm_clade)
    B["assigned_clade"] = pd.Categorical(B["assigned_clade"], categories=CLADE_ORDER, ordered=True)

    # Numeric safety
    for c in ["best_domain_bitscore", "best_hmm_coverage"]:
        if c not in B.columns:
            raise SystemExit(f"Missing column in assigned.tsv: {c}")
        B[c] = pd.to_numeric(B[c], errors="coerce")

    # Drop NA rows for plotting
    plot_df = B.dropna(subset=["assigned_clade", "best_domain_bitscore", "best_hmm_coverage"]).copy()

    # -------- Panel B data: counts of top-hit clades among hits >= 200 --------
    hits200 = plot_df.loc[plot_df["best_domain_bitscore"] >= BITSCORE_CUTOFF]
    counts = (hits200["assigned_clade"]
              .value_counts(dropna=False)
              .reindex(CLADE_ORDER)
              .fillna(0)
              .astype(int))

    # -------- Figure: Panel A + Panel B --------
    fig, (axA, axB) = plt.subplots(
        1, 2,
        figsize=(14, 6),
        gridspec_kw={"width_ratios": [1.6, 1.0], },

    )
    axes = [axA, axB]



    # ===== Panel A: scatter coverage vs bitscore (top hits) =====
    sns.scatterplot(
        data=plot_df,
        x="best_hmm_coverage",
        y="best_domain_bitscore",
        hue="assigned_clade",
        hue_order=CLADE_ORDER,
        alpha=0.45,
        s=16,
        linewidth=0,
        ax=axA
    )

    # Bitscore cutoff line: bitscore is on Y in your plot -> horizontal line
    axA.axhline(BITSCORE_CUTOFF, ls="--", lw=1.5, color="0.25")
    axA.text(
        0.02, BITSCORE_CUTOFF + 10,
        f"bitscore = {BITSCORE_CUTOFF}",
        ha="left", va="bottom",
        fontsize=11, color="0.25"
    )

    axA.set_title("Top hits: coverage vs bitscore", fontsize=TITLE_FS)
    axA.set_xlabel("pHMM coverage", fontsize=AXISLABEL_FS)
    axA.set_ylabel("Domain bit score", fontsize=AXISLABEL_FS)
    axA.tick_params(axis="both", labelsize=TICK_FS)
    axA.legend(title="", markerscale=1.2, fontsize=10, frameon=False, loc="upper left")

    # ===== Panel B: bar chart of clade counts among hits >= 200 =====
    # (No MTGs, no runIDs — just aggregate counts.)
    bar_df = counts.reset_index()
    bar_df.columns = ["assigned_clade", "count"]

    sns.barplot(
        data=bar_df,
        x="assigned_clade",
        y="count",
        order=CLADE_ORDER,
        #ax=axB
    )

    axB.set_title(f"Top-hit clade counts (bitscore ≥ {BITSCORE_CUTOFF})", fontsize=TITLE_FS)
    axB.set_ylabel("Count", fontsize=AXISLABEL_FS)
    axB.tick_params(axis="both", labelsize=TICK_FS)
    axB.tick_params(axis="x", rotation=45)

    # optional: annotate counts above bars (keeps it readable)
    y_max = bar_df["count"].max() if len(bar_df) else 0
    axB.set_ylim(0, y_max * 1.15 + 1)
    for i, row in enumerate(bar_df.itertuples(index=False)):
        axB.text(i, row.count + max(1, 0.02 * y_max), str(row.count),
                 ha="center", va="bottom", fontsize=10)



    panel_labels = ["A", "B"]  # or ["A", "B"]

    for ax, lab in zip(axes, panel_labels):
        ax.text(
            -0.08, 1.04, lab,
            transform=ax.transAxes,
            ha="right", va="bottom",
            fontsize=PANELLABEL_FS,
            fontweight="bold"
        )
    fig.tight_layout()
    out_png = os.path.join(FIG_DIR, "hmmer_topHits_PanelA_PanelB.png")
    out_pdf = os.path.join(FIG_DIR, "hmmer_topHits_PanelA_PanelB.pdf")
    fig.savefig(out_png)
    fig.savefig(out_pdf)
    plt.close(fig)

    print(f"[✓] Wrote:\n  {out_png}\n  {out_pdf}")

if __name__ == "__main__":
    main()
