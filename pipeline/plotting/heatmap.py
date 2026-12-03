import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# 1) Load the output of tree_tip_table_from_nexus.py
# (i.e., the CSV that script writes)
df = pd.read_csv("/path/to/spider_opsin/16_plot_figures/table_csv/tree_analysis.csv")

# 2) Use only your dataset tips (exclude landmarks)
df = df[df["type"] == "dataset"].copy()

# 3) Define a stable species identifier
# Prefer genus+species if present; fall back to species; fall back to tip.
df["species_id"] = (
    df["genus"].fillna("NA").astype(str).str.strip() + "_" +
    df["species"].fillna("NA").astype(str).str.strip()
)
df.loc[df["species_id"].str.contains("NA_", na=False), "species_id"] = df["species"].fillna("NA")
df.loc[df["species_id"].isin(["NA", "nan"]), "species_id"] = df["tip"]

# -------------------------
# A) # sequences per clade
# -------------------------
seq_per_clade = df.groupby("opsin_clade").size().sort_values(ascending=False)

# -------------------------
# B) # unique species per clade
# -------------------------
species_per_clade = df.groupby("opsin_clade")["species_id"].nunique().sort_values(ascending=False)

# -------------------------
# C) # duplicated species per clade
#     (species that have >1 sequence in that clade)
# -------------------------
dup_species_per_clade = (
    df.groupby(["opsin_clade", "species_id"])
      .size()
      .reset_index(name="n_seq")
      .query("n_seq > 1")
      .groupby("opsin_clade")["species_id"]
      .nunique()
      .sort_values(ascending=False)
)

# -------------------------
# D) MTG x clade matrix
# Choose ONE:
#   - species matrix: unique species counts
#   - seq matrix: raw sequence counts
# -------------------------

# Species matrix (recommended for readability)
mtg_x_clade_species = pd.pivot_table(
    df,
    index="MTG_label",
    columns="opsin_clade",
    values="species_id",
    aggfunc=pd.Series.nunique,
    fill_value=0
)

# Sequence matrix (optional)
mtg_x_clade_seq = pd.pivot_table(
    df,
    index="MTG_label",
    columns="opsin_clade",
    values="tip",
    aggfunc="count",
    fill_value=0
)

# -------------------------
# E) Plot heatmap (matplotlib-only)
# -------------------------
mat = mtg_x_clade_species  # <- choose species matrix or seq matrix
fig, ax = plt.subplots(figsize=(10, 4))
im = ax.imshow(mat.values, aspect="auto")

ax.set_xticks(np.arange(mat.shape[1]))
ax.set_xticklabels(mat.columns, rotation=45, ha="right")
ax.set_yticks(np.arange(mat.shape[0]))
ax.set_yticklabels(mat.index)

# annotate cells
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        val = mat.values[i, j]
        if val != 0:
            ax.text(j, i, str(val), ha="center", va="center", fontsize=8)

ax.set_xlabel("Opsin clade")
ax.set_ylabel("Major taxonomic group (MTG)")
fig.colorbar(im, ax=ax, label="Unique species count")
plt.tight_layout()
plt.savefig("FigX_MTGxClade_heatmap.png", dpi=300)
plt.close()

# -------------------------
# F) (Optional) Export summary table for Results/Table 1
# -------------------------
summary = pd.DataFrame({
    "seq_count": seq_per_clade,
    "species_count": species_per_clade,
}).join(dup_species_per_clade.rename("duplicated_species_count")).fillna(0).astype({"duplicated_species_count": int})

summary.to_csv("Table_clade_summary.csv")
print(summary)
