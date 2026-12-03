"""
tree_tip_table_from_nexus.py

This script assumes you have generated protein type categories by color coding the entire clade subset clade with one specific color and saved the nexus file, which you will use as input. other input is your dataset table! must have RunID in run column!


Reads a FigTree-exported NEXUS tree that contains per-tip color annotations like:
    TaxonLabel[&!color=#006600]

Builds a table with:
    tip, type (dataset/landmark), run, MTG, color_code, opsin_clade

Rules:
- type = dataset if tip contains _SRR/ERR/DRR<digits>_ (your gen_spe_RUNID_DN..._len_... pattern)
- otherwise landmark
- run extracted from tip for dataset tips
- MTG joined from df_master via run column
- opsin_clade assigned from color_code via lookup dict (edit below if needed)

Outputs a CSV.
"""

from pathlib import Path
import re
import pandas as pd

# =========================
# INPUT CONFIG (edit these)
# =========================
TREE_NEXUS_PATH = Path("/path/to/spider_opsin/15_Phylogeny/pX_final_bir_madefor_finaltreeanalysis_code")  # <-- your annotated NEXUS
DF_MASTER_PATH  = Path("/path/to/spider_opsin/16_plot_figures/table_csv/final_opsin_version/df_master_20102025_MTG_finalopsin_UPDATED.csv")
OUT_CSV_PATH    = Path("/path/to/spider_opsin/16_plot_figures/table_csv/tree_analysis.csv")

# -------------------------
# OPSIN CLADE LOOKUP TABLE
# -------------------------
# This script assumes you have a final version of the tree colored per opsin clade,
# The hex color code you assigned to the branch can be copied from: colour> RGB in FigTree
# Modify the hex code before running the code
# If you ever change colors in FigTree, update this dictionary accordingly.
COLORHEX_TO_OPSIN_CLADE = {
    "006600": "Rh1",        # green
    "000099": "Rh2",        # dark blue
    "666600": "MWS",        # greenish-yellow / olive
    "cc00cc": "Rh7",        # pink/magenta (if you intended Rh7 as pink)
    "660099": "Rh3",        # purple
    "ff9900": "Opsin5",     # orange-yellow
    "00ffff": "Peropsin",   # turquoise
    "ff0033": "Pteropsin",  # red
    "660033": "Arthropsin", # brown

    # If these appear and you want them mapped, fill them in:
    # "0066cc": "???",
    # "660033": "???",
}

# =========================
# INTERNAL SETTINGS
# =========================
RUN_RE = re.compile(r"_(SRR\d+|ERR\d+|DRR\d+)_", re.IGNORECASE)
COLOR_RE = re.compile(r"&!color=#([0-9A-Fa-f]{6})")


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def extract_taxlabels_block(nexus_text: str) -> list[str]:
    """
    Returns raw lines inside the 'taxlabels' block up to the terminating ';'
    """
    lines = nexus_text.splitlines()
    in_taxlabels = False
    out = []

    for raw in lines:
        line = raw.strip()
        if not line:
            continue

        if not in_taxlabels:
            # Start at the "taxlabels" line in the taxa block
            if line.lower() == "taxlabels":
                in_taxlabels = True
            continue

        # End of taxlabels block
        if line == ";":
            break

        out.append(line)

    if not out:
        raise ValueError("Could not find any taxlabels lines. Is this a FigTree-exported NEXUS with a taxa block?")
    return out


def parse_tip_and_color(taxlabel_line: str) -> tuple[str, str]:
    """
    Input example:
        'Idi_ber_SRR1514907_DN372_c1_g1_i1_len_1528'[&!color=#006600]
        Abru_KAF8773575[&!color=#ff0033]
        SomeDatasetTip_without_color
    Returns:
        tip (str), color_hex (str or "NA")
    """
    # Extract color if present
    m = COLOR_RE.search(taxlabel_line)
    color_hex = m.group(1).lower() if m else "NA"

    # Remove annotation brackets if present
    tip_part = taxlabel_line.split("[", 1)[0].strip()

    # Remove surrounding single quotes if present
    if tip_part.startswith("'") and tip_part.endswith("'"):
        tip_part = tip_part[1:-1]

    return tip_part, color_hex


def classify_and_extract_run(tip: str) -> tuple[str, str]:
    """
    type = dataset if RUN_RE found, else landmark
    run = extracted run id or "NA"
    """
    m = RUN_RE.search(tip)
    if m:
        return "dataset", m.group(1).upper()
    return "landmark", "NA"


# def find_mtg_column(df_master: pd.DataFrame) -> str:
#     """
#     Tries common MTG column names.
#     """
#     for cand in [ "MTG_label"]:
#         if cand in df_master.columns:
#             return cand
#     raise ValueError(
#         "Could not find an MTG column in df_master. "
#         f"Available columns: {list(df_master.columns)}"
#     )
#
#
# def main() -> None:
#     # Read inputs
#     nexus_text = read_text(TREE_NEXUS_PATH)
#     taxlabel_lines = extract_taxlabels_block(nexus_text)
#
#     df_master = pd.read_csv(DF_MASTER_PATH)
#     if "run" not in df_master.columns:
#         raise ValueError(f"`run` column not found in df_master. Available columns: {list(df_master.columns)}")
#     mtg_col = find_mtg_column(df_master)
#
#     # Parse tips
#     rows = []
#     for line in taxlabel_lines:
#         tip, color_hex = parse_tip_and_color(line)
#         tip_type, run = classify_and_extract_run(tip)
#         opsin_clade = COLORHEX_TO_OPSIN_CLADE.get(color_hex, "NA") if color_hex != "NA" else "NA"
#
#         rows.append(
#             {
#                 "tip": tip,
#                 "type": tip_type,
#                 "run": run,
#                 "color_code": color_hex,
#                 "opsin_clade": opsin_clade,
#             }
#         )
#
#     df = pd.DataFrame(rows)
#
#     # Join MTG
#     df = df.merge(
#         df_master[["run", mtg_col]].drop_duplicates("run"),
#         on="run",
#         how="left",
#     ).rename(columns={mtg_col: "MTG"})
#
#     df["MTG"] = df["MTG"].fillna("NA")
#
#     # Optional: report unmapped colors present in the tree
#     present_colors = sorted({c for c in df["color_code"].unique() if c != "NA"})
#     unmapped_colors = [c for c in present_colors if c not in COLORHEX_TO_OPSIN_CLADE]
#     print(f"Total tips: {len(df)}")
#     print(f"Dataset tips: {(df['type']=='dataset').sum()} | Landmark tips: {(df['type']=='landmark').sum()}")
#     print(f"Colors present (excluding NA): {present_colors}")
#     if unmapped_colors:
#         print(f"Unmapped colors detected (add to COLORHEX_TO_OPSIN_CLADE if needed): {unmapped_colors}")
#
#     # Write output
#     OUT_CSV_PATH.parent.mkdir(parents=True, exist_ok=True)
#     df.to_csv(OUT_CSV_PATH, index=False)
#     print(f"Wrote: {OUT_CSV_PATH}")
#
#
# if __name__ == "__main__":
#     main()


def main() -> None:
    # Read inputs
    nexus_text = read_text(TREE_NEXUS_PATH)
    taxlabel_lines = extract_taxlabels_block(nexus_text)

    df_master = pd.read_csv(DF_MASTER_PATH)

    # ---- REQUIRED df_master columns (exactly as you requested)
    needed = ["run", "MTG_label", "Major_Tax_Group", "family", "genus", "species"]
    missing = [c for c in needed if c not in df_master.columns]
    if missing:
        raise ValueError(
            f"df_master is missing columns: {missing}\n"
            f"Available columns: {list(df_master.columns)}"
        )

    # Keep only necessary columns and deduplicate by run
    df_master_sub = df_master[needed].drop_duplicates("run")

    # Parse tips -> base table
    rows = []
    for line in taxlabel_lines:
        tip, color_hex = parse_tip_and_color(line)
        tip_type, runid = classify_and_extract_run(tip)

        opsin_clade = (
            COLORHEX_TO_OPSIN_CLADE.get(color_hex, "NA") if color_hex != "NA" else "NA"
        )

        rows.append(
            {
                "tip": tip,
                "type": tip_type,         # dataset / landmark
                "run": runid,             # IMPORTANT: lowercase 'run' as requested
                "color_code": color_hex,  # hex without '#', or NA
                "opsin_clade": opsin_clade,
            }
        )

    df = pd.DataFrame(rows)

    # Join df_master metadata onto tips via 'run'
    df = df.merge(df_master_sub, on="run", how="left")

    # Fill NAs for readability
    for c in ["MTG_label", "Major_Tax_Group", "family", "genus", "species"]:
        df[c] = df[c].fillna("NA")

    # Report unmapped colors present in the tree
    present_colors = sorted({c for c in df["color_code"].unique() if c != "NA"})
    unmapped_colors = [c for c in present_colors if c not in COLORHEX_TO_OPSIN_CLADE]
    print(f"Total tips: {len(df)}")
    print(f"Dataset tips: {(df['type']=='dataset').sum()} | Landmark tips: {(df['type']=='landmark').sum()}")
    print(f"Colors present (excluding NA): {present_colors}")
    if unmapped_colors:
        print(f"Unmapped colors detected (add to COLORHEX_TO_OPSIN_CLADE): {unmapped_colors}")

    # Write
    OUT_CSV_PATH.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_CSV_PATH, index=False)
    print(f"Wrote: {OUT_CSV_PATH}")


if __name__ == "__main__":
    main()