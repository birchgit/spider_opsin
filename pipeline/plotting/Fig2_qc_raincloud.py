import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb, to_hex
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
from matplotlib.collections import PolyCollection

# df already loaded:
# df has columns: run, MTG_label, color_code, tissue_norm,
#                 Araneae_Complete, Arthropod_Complete, N50,
#                 family, genus, species
sns.set_theme(style="ticks", #whitegrid
              context="paper", #talk
              rc={
                  "font.family":"sans-serif",
                  "font.sans-serif":["Arial","DejaVu Sans","Liberation Sans"],
                  "figure.dpi":150,
                  "savefig.dpi":300,
                  "savefig.bbox":"tight",
                  "savefig.pad_inches":0.1,
                  "pdf.fonttype":42,  # embed TrueType
                  "ps.fonttype":42,
              }
              )


TITLE_FS      = 14   # main figure title
AXISLABEL_FS  = 13   # y- and x-axis labels
TICK_FS       = 10   # tick labels
PANELLABEL_FS = 16   # A, B, C


# ----------------------
# 1) Fixed MTG order and base palette
# ----------------------
mtg_order = [
    "Outgroups",
    "Myg+Liph",
    "Syns+Fili+Hypo",
    "Palp+Aust+Lept",
    "Entel-nonRTA",
    "RTA",
]
df["MTG_label"] = pd.Categorical(df["MTG_label"], categories=mtg_order, ordered=True)

# ensure exactly one color_code per MTG_label
base_hex_per_mtg = {}
for m in mtg_order:
    vals = df.loc[df["MTG_label"] == m, "color_code"].dropna().unique().tolist()
    if not vals:
        raise ValueError(f"No color_code present for MTG_label={m}.")
    if len(vals) > 1:
        raise ValueError(f"Inconsistent color_code for MTG_label={m}: {vals}")
    base_hex_per_mtg[m] = vals[0]

# palette for all 3 subplots: one hue per MTG
mtg_palette = [base_hex_per_mtg[m] for m in mtg_order]

# ----------------------
# 2) Prepare long format and n/m/k
# ----------------------
# keep only runs with at least one metric
keep_mask = df[["Araneae_Complete", "Arthropod_Complete", "N50"]].notna().any(axis=1)
df_plot = df.loc[keep_mask].copy()

# compute n per MTG
n_per_mtg = df_plot.groupby("MTG_label")["run"].nunique().reindex(mtg_order)

# optional: clean BUSCO into [0, 100]
for c in ["Araneae_Complete", "Arthropod_Complete"]:
    df_plot.loc[~df_plot[c].between(0, 100, inclusive="both"), c] = np.nan

# ----------------------
# 3) Set up 1x3 subplots
# ----------------------


fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharex=True)
ax_aran, ax_arth,  ax_n50 = axes

panel_labels = ["A", "B", "C"]
for ax, lab in zip(axes, panel_labels):
    ax.text(
        -0.08, 1.04, lab,
        transform=ax.transAxes,
        ha="right", va="bottom",
        fontsize=PANELLABEL_FS, fontweight="bold"
    )


metric_info = [
    ("Araneae_Complete",   ax_aran, "BUSCO Araneae (%)"),
    ("Arthropod_Complete", ax_arth, "BUSCO Arthropoda (%)"),
    ("N50",                ax_n50,  "N50 (bp)"),
]

marker_map = {"cephalothorax": "X", "whole_body": "o", "other": "^"}

# ----------------------
# 4) Plot each metric in its own panel
# ----------------------
for metric_col, ax, ylabel in metric_info:


    # violin
    sns.violinplot(
        data=df_plot,
        x="MTG_label", y=metric_col,
        order=mtg_order, palette=mtg_palette,
        bw_adjust=.5,

        cut=0, inner=None, linewidth=1, ax=ax
    )
    ax.set_xlabel("")  # we later set x-label on middle axis only
    ax.set_ylabel(ylabel,  fontsize=AXISLABEL_FS)

    # BUSCO: fix 0–100; N50: leave free
    if "BUSCO" in ylabel:
        ax.set_ylim(0, 100)

        # ================================================================
    # (A) HALF the violin bodies (left or right half)
    # ================================================================

    # get axis center positions of each MTG (0,1,2,3,4,5)
    positions = np.arange(len(mtg_order))

    # get all violin polygons
    violin_poly = [c for c in ax.collections if isinstance(c, PolyCollection)]

    vindex = 0
    for i, mtg in enumerate(mtg_order):
        # one violin per MTG in this axis
        body = violin_poly[vindex]
        verts = body.get_paths()[0].vertices

        # choose “left half” logic:
        # clip all x-values to be <= category center
        verts[:, 0] = np.minimum(verts[:, 0], i)

        # if you prefer right half instead, use:
        # verts[:, 0] = np.maximum(verts[:, 0], i)

        vindex += 1

    # ================================================================
    # (B) Add a boxplot at the category centers
    # ================================================================

    sns.boxplot(
        data=df_plot,
        x="MTG_label", y=metric_col,
        order=mtg_order,
        showcaps=False,
        showfliers=False,
        width=0.15,              # narrow box
        boxprops={"facecolor": "white", "alpha": 0.6},
        whiskerprops={"linewidth": 1},
        linewidth=1.0,
        ax=ax
    )
    ax.set_xlabel("")  # we later set x-label on middle axis only

    # ================================================================
    # (C) Scatter points placed on the opposite half
    # ================================================================

    for i, mtg in enumerate(mtg_order):
        sub = df_plot[df_plot["MTG_label"] == mtg]

        for tissue, mk in marker_map.items():
            sub2 = sub[sub["tissue_norm"] == tissue]
            if sub2.empty:
                continue

            # shift scatter to right half of the slot
            xvals = np.full(len(sub2), i + 0.12)

            ax.scatter(
                xvals,
                sub2[metric_col],
                s=5,
                marker=mk,
                color="black",
                edgecolors="white",
                linewidth=0.4,
                alpha=0.55,
                zorder=10,
            )
            ax.set_xlabel("")  # we later set x-label on middle axis only

    # # overlay tissue markers
    # for tissue, mk in marker_map.items():
    #     d = df_plot.loc[df_plot["tissue_norm"] == tissue]
    #     if d.empty:
    #         continue
    #     sns.stripplot(
    #         data=d, x="MTG_label", y=metric_col,
    #         order=mtg_order,
    #         ax=ax, dodge=False, jitter=0.18,
    #         marker=mk, linewidth=0.6, edgecolor="black",
    #         alpha=0.55, s=3, color="black"
    #     )
    #     ax.set_xlabel("")  # we later set x-label on middle axis only

# x tick labels & MTG labels
for ax in axes:
    ax.set_xticklabels(mtg_order, rotation=30, ha="right", fontsize=TICK_FS)
    ax.tick_params(axis='both', labelsize=TICK_FS)

# put a single x-label on the middle axis
ax_arth.set_xlabel("Major taxonomic group (MTG)", fontsize=AXISLABEL_FS)

# y-position in axis coordinates
#   1.03 = just above the top of the axis
trans = ax_arth.get_xaxis_transform()  # x in data, y in axes coords

for i, mtg in enumerate(mtg_order):
    n = n_per_mtg.loc[mtg]
    ax_arth.text(
        i,              # x-coordinate = MTG category index
        1.03,           # y just above axes
        f"n={n}",
        ha="center", va="bottom",
        fontsize=10,
        transform=trans
    )

# ----------------------
# 6) Tissue legend (one, outside)
# ----------------------
tissue_handles = [
    Line2D([0],[0], marker='X', color='none', label='cephalothorax',
           markeredgecolor='black', markerfacecolor='white', markersize=7, linewidth=0),
    Line2D([0],[0], marker='o', color='none', label='whole body',
           markeredgecolor='black', markerfacecolor='white', markersize=7, linewidth=0),
    Line2D([0],[0], marker='^', color='none', label='other',
           markeredgecolor='black', markerfacecolor='white', markersize=7, linewidth=0),
]
ax_n50.legend(
    handles=tissue_handles, title="Tissue (norm)",
    loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, title_fontsize=11, fontsize=9
)

# tidy & save
for ax in axes:
    sns.despine(ax=ax)
    ax.grid(axis='y', alpha=0.2)

#fig.suptitle("Assembly quality by major taxonomic group (MTG)", fontsize=TITLE_FS, y= 1.0 )
plt.tight_layout()
plt.savefig("Fig2_qc_raincloud.png", dpi=300, bbox_inches="tight")
plt.close()
