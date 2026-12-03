
"""
Supplementary Heatmap (v2): per-transcriptome opsin clade counts, split into MTG panels.

Updates (requested):
- Row label = italic Genus species + normal RunID (mathtext).
- Show ALL row labels (no subsampling); adjust layout so labels don't overlap.
- Two-column A4 page layout with a vertical separator line between columns.
- Add per-panel clade totals above each heatmap (numbers on top).
- Optional secondary grouping within MTGs by Family (if column 'family' exists): sort by family, draw separators, and label families.

Inputs:
    tree_analysis.csv (output of tree_tip_table_from_nexus.py)
Output:
    SuppFig_MTG_panels_heatmap_v2.pdf
    SuppFig_MTG_panels_heatmap_v2.png
"""

from __future__ import annotations

import string
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


# ----------------------
# Config
# ----------------------
IN_CSV = Path("/path/to/spider_opsin/16_plot_figures/table_csv/tree_analysis.csv")  # <- adjust if needed

OUT_PDF = Path("SuppFig_MTG_panels_heatmap_v2.pdf")
OUT_PNG = Path("SuppFig_MTG_panels_heatmap_v2.png")

A4_W, A4_H = 11.69, 8.27   # A4 landscape
MAX_ROWS_PER_PAGE = 45     # tune: 40–55 depending on your row label length


# canonical MTG order
MTG_ORDER = [
    "Outgroups",
    "Myg+Liph",
    "Syns+Fili+Hypo",
    "Palp+Aust+Lept",
    "Entel-nonRTA",
    "RTA",
]

# Fixed clade order (same as your scripts)
CLADE_ORDER = [
    "LWS_RH1", "LWS_RH2", "LWS_RH2B", "MWS", "SWS_RH3",
    "RH7", "Arthropsin", "Peropsin", "Pteropsin"
]

# Normalize clade names (edit here if you have additional spellings)
NORM_CLADE = {
    # old -> new
    "Rh1": "LWS_RH1",
    "Rh2": "LWS_RH2",
    "Rh2B": "LWS_RH2B",
    "MWS": "MWS",
    "Rh3": "SWS_RH3",
    "Rh7": "RH7",
    "RH7": "RH7",
    "Arthropsin": "Arthropsin",
    "Peropsin": "Peropsin",
    "Pteropsin": "Pteropsin",
}

# Row label formatting
ITALIC_ROWLABEL = True  # set False if you ever need plain text labels


# ----------------------
# Style (match fig2)
# ----------------------
sns.set_theme(
    style="ticks",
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
    },
)

TITLE_FS = 11
AXISLABEL_FS = 10
TICK_FS = 6.5
PANELLABEL_FS = 12
TOPCOUNT_FS = 7.0


def _math_italic_genus_species(genus: str, species: str) -> str:
    # mathtext: italicize genus+species inside \it{}, keep run outside
    # Use "\ " for spaces inside math mode.
    g = (genus or "").strip()
    s = (species or "").strip()
    if not g and not s:
        return ""
    # Escape backslashes (rare) and keep it simple; underscores are OK in math mode but can subscript
    # so we replace "_" with "\_" to be safe.
    g = g.replace("_", r"\_")
    s = s.replace("_", r"\_")
    return rf"$\it{{{g}\ {s}}}$"


def make_row_id(df: pd.DataFrame) -> pd.Series:
    """
    Row identifier: italic Genus species + normal RunID.
    Falls back to 'tip' if genus/species missing.
    """
    genus = df.get("genus", pd.Series([""] * len(df))).fillna("").astype(str).str.strip()
    species = df.get("species", pd.Series([""] * len(df))).fillna("").astype(str).str.strip()
    run = df.get("run", pd.Series([""] * len(df))).fillna("").astype(str).str.strip()
    tip = df.get("tip", pd.Series([""] * len(df))).fillna("").astype(str).str.strip()

    labels = []
    for g, s, r, t in zip(genus, species, run, tip):
        if g or s:
            if ITALIC_ROWLABEL:
                gs = _math_italic_genus_species(g, s)
            else:
                gs = f"{g} {s}".strip()
        else:
            gs = t if t else "NA"

        if r:
            labels.append(f"{gs} {r}")
        else:
            labels.append(gs)
    return pd.Series(labels, index=df.index)


def _a4_two_column_gridspec(fig, n_left: int, n_right: int):
    """
    Build a GridSpec with:
    - left panel column
    - middle gutter (for vertical separator line area)
    - right panel column
    - colorbar column
    """
    # Use max rows among columns; empty slots will be unused
    nrows = max(n_left, n_right)

    gs = fig.add_gridspec(
        nrows=nrows,
        ncols=4,
        width_ratios=[1.0, 0.06, 1.0, 0.08],
        wspace=0.15,
        hspace=0.35,
    )
    return gs


def _draw_family_separators(ax, families: list[str]):
    """
    Draw horizontal lines at family boundaries and write family labels on the left.
    families: list aligned to the heatmap row order.
    """
    if not families:
        return

    # Identify boundary indices where family changes
    boundaries = []
    for i in range(1, len(families)):
        if families[i] != families[i - 1]:
            boundaries.append(i)

    # Draw separators (in heatmap coordinates: y=boundary)
    for b in boundaries:
        ax.hlines(b, *ax.get_xlim(), colors="white", linewidth=0.8, alpha=0.9)

    # Add family labels at midpoints
    start = 0
    for b in boundaries + [len(families)]:
        fam = families[start]
        mid = (start + b - 1) / 2.0 + 0.5  # center of block in heatmap coordinates
        ax.text(
            -0.02,
            mid,
            fam,
            transform=ax.get_yaxis_transform(),  # x in axes coords, y in data coords
            ha="right",
            va="center",
            fontsize=TICK_FS,
        )
        start = b


def main() -> None:
    if not IN_CSV.exists():
        raise FileNotFoundError(f"Input CSV not found: {IN_CSV.resolve()}")

    df = pd.read_csv(IN_CSV)

    # dataset only
    df = df[df["type"] == "dataset"].copy()

    # MTG order
    df["MTG_label"] = pd.Categorical(df["MTG_label"], categories=MTG_ORDER, ordered=True)

    # clade normalization
    df["assigned_clade"] = df["opsin_clade"].map(NORM_CLADE).fillna(df["opsin_clade"])

    # include any extra clades but keep canonical order first
    extra_clades = sorted(set(df["assigned_clade"].dropna()) - set(CLADE_ORDER))
    clade_order_final = CLADE_ORDER + extra_clades
    df["assigned_clade"] = pd.Categorical(df["assigned_clade"], categories=clade_order_final, ordered=True)

    # row id
    df["row_id"] = make_row_id(df)

    # counts per row x clade
    mat = pd.pivot_table(
        df,
        index="row_id",
        columns="assigned_clade",
        values="tip",
        aggfunc="count",
        fill_value=0,
    )

    # ensure all clade columns exist
    for c in clade_order_final:
        if c not in mat.columns:
            mat[c] = 0
    mat = mat[clade_order_final]

    # Attach MTG + family per row
    # (MTG should be unique per row_id; family too, if present.)
    keep_cols = ["row_id", "MTG_label"]
    if "family" in df.columns:
        keep_cols.append("family")

    row_meta = (
        df[keep_cols]
        .dropna(subset=["MTG_label"])
        .drop_duplicates(subset=["row_id"])
        .set_index("row_id")
    )

    mat = mat.join(row_meta, how="left")
    mat = mat.dropna(subset=["MTG_label"]).copy()

    # Sorting: within MTG, optionally by family, then by row label
    mat["row_sort"] = mat.index.astype(str)

    sort_cols = ["MTG_label"]
    if "family" in mat.columns:
        mat["family_sort"] = mat["family"].fillna("Unknown").astype(str)
        sort_cols += ["family_sort"]
    sort_cols += ["row_sort"]

    mat = mat.sort_values(sort_cols)

    # Split by MTG into blocks
    panels = []
    for mtg in MTG_ORDER:
        block = mat[mat["MTG_label"] == mtg].copy()
        if block.empty:
            continue

        fam_list = None
        if "family" in block.columns:
            fam_list = block["family"].fillna("Unknown").astype(str).tolist()
            block = block.drop(columns=["family", "family_sort"], errors="ignore")

        block = block.drop(columns=["MTG_label", "row_sort"], errors="ignore")
        panels.append((mtg, block, fam_list))

    if not panels:
        raise ValueError("No rows found after filtering; check MTG_label and type=='dataset'.")

    # Global vmax for consistent scaling
    vmax = max(int(b.values.max()) for _, b, _ in panels)
    vmax = max(vmax, 1)

    # ---- Layout (NO MTG splitting) ----

    # helper for dynamic font sizing (so labels don't collide)
    def _font_params_for_nrows(nrows: int):
        if nrows <= 15:
            return dict(tick=7.0, annot=6.0, lw=0.35)
        if nrows <= 25:
            return dict(tick=6.2, annot=5.4, lw=0.30)
        if nrows <= 40:
            return dict(tick=5.6, annot=4.8, lw=0.28)
        return dict(tick=5.0, annot=4.2, lw=0.25)

    def plot_block(ax, mtg, block, fam_list):
        fp = _font_params_for_nrows(block.shape[0])

        sns.heatmap(
            block,
            ax=ax,
            cmap="viridis",
            vmin=0,
            vmax=vmax,
            cbar=True,
            linewidths=fp["lw"],
            linecolor="white",
            square=True,
            annot=True,
            fmt="d",
            annot_kws={"fontsize": fp["annot"]},
        )

        ax.set_title(f"{mtg} (n={block.shape[0]})", fontsize=11, loc="left")
        ax.set_xlabel("Opsin clade", fontsize=9.5)
        ax.set_ylabel("")
        ax.set_yticks(np.arange(block.shape[0]) + 0.5)
        ax.set_yticklabels(block.index.tolist(), fontsize=fp["tick"])
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=fp["tick"])

    panel_dict = {mtg: (block, fam_list) for mtg, block, fam_list in panels}

    with PdfPages(OUT_PDF) as pdf:

        # -------- Page 1: 2x2 grid (smaller MTGs) --------
        page1_mtgs = ["Outgroups", "Myg+Liph", "Syns+Fili+Hypo", "Palp+Aust+Lept"]

        fig, axes = plt.subplots(2, 2, figsize=(A4_W, A4_H))
        axes = axes.ravel()

        for i, mtg in enumerate(page1_mtgs):
            ax = axes[i]
            if mtg not in panel_dict:
                ax.axis("off")
                continue

            block, fam_list = panel_dict[mtg]
            plot_block(ax, mtg, block, fam_list)

        fig.suptitle("Opsin clade composition across transcriptomes (split by MTG)", fontsize=11, y=0.98)
        fig.subplots_adjust(left=0.24, right=0.98, top=0.92, bottom=0.18,
                            wspace=0.35, hspace=0.40)

        pdf.savefig(fig)
        plt.close(fig)

        # -------- Page 2: Entel-nonRTA alone --------
        if "Entel-nonRTA" in panel_dict:
            block, fam_list = panel_dict["Entel-nonRTA"]

            fig, ax = plt.subplots(1, 1, figsize=(A4_W, A4_H))
            plot_block(ax, "Entel-nonRTA", block, fam_list)

            fig.suptitle("Opsin clade composition across transcriptomes (split by MTG)", fontsize=11, y=0.98)
            fig.subplots_adjust(left=0.40, right=0.98, top=0.92, bottom=0.20)

            pdf.savefig(fig)
            plt.close(fig)

        # -------- Page 3: RTA alone --------
        if "RTA" in panel_dict:
            block, fam_list = panel_dict["RTA"]

            fig, ax = plt.subplots(1, 1, figsize=(A4_W, A4_H))
            plot_block(ax, "RTA", block, fam_list)

            fig.suptitle("Opsin clade composition across transcriptomes (split by MTG)", fontsize=11, y=0.98)
            fig.subplots_adjust(left=0.40, right=0.98, top=0.92, bottom=0.20)

            pdf.savefig(fig)
            plt.close(fig)

    print(f"[OK] Wrote: {OUT_PDF}")

    if extra_clades:
        print(f"[NOTE] Extra clades appended after CLADE_ORDER: {extra_clades}")


if __name__ == "__main__":
    main()
