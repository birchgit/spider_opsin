#~/Users/herculesinbivio/compbio/spider_opsin/qc_pipeline/hmmer_seed_analysis.py

# Re-run after state reset
from pathlib import Path
import re
import pandas as pd
import matplotlib.pyplot as plt

files = [
    "/mnt/data/Arthropsin.fasta",
    "/mnt/data/LWS_RH1.fasta",
    "/mnt/data/LWS_RH2A.fasta",
    "/mnt/data/Peropsin.fasta",
    "/mnt/data/Pteropsin.fasta",
    "/mnt/data/RH7.fasta",
    "/mnt/data/SWS_RH3:RH4.fasta",
]

def parse_fasta(path):
    records = []
    with open(path, "r") as f:
        header = None
        seq_chunks = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_chunks)))
                header = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if header is not None:
            records.append((header, "".join(seq_chunks)))
    return records

def has_npxxY(seq):
    return bool(re.search(r"NP[A-Z]{2}Y", seq))

def has_dry(seq):
    return bool(re.search(r"DRY", seq))

def aa_ok(seq):
    allowed = set(list("ACDEFGHIKLMNPQRSTVWY"))
    invalid = [c for c in seq if c not in allowed]
    return (len(seq) - len(invalid)) / len(seq), len(invalid)

master = []
for fp in files:
    p = Path(fp)
    if not p.exists():
        continue
    clade = p.stem
    for hdr, seq in parse_fasta(fp):
        name_token = hdr.split()[0]
        if "_" in name_token:
            code, sub = name_token.split("_", 1)
        else:
            code, sub = name_token, ""
        valid_frac, invalid_count = aa_ok(seq)
        master.append({
            "clade": clade,
            "header": hdr,
            "name_token": name_token,
            "code": code,
            "label": sub,
            "length": len(seq),
            "starts_with_M": seq.startswith("M"),
            "has_DRY": has_dry(seq),
            "has_NPxxY": has_npxxY(seq),
            "has_Lys_K": ("K" in seq),
            "invalid_char_count": invalid_count,
            "valid_fraction": round(valid_frac, 3),
        })

import numpy as np
df = pd.DataFrame(master)
if df.empty:
    raise RuntimeError("No sequences parsed.")

def seed_ok(row):
    return (row["length"] >= 280 and
            row["has_DRY"] and
            row["has_NPxxY"] and
            row["has_Lys_K"] and
            row["valid_fraction"] >= 0.99)

df["seed_ok"] = df.apply(seed_ok, axis=1)

cj.display_dataframe_to_user("Opsin seed audit (all clades)", df)

summary = df.groupby("clade").agg(
    n=("header", "count"),
    median_len=("length", "median"),
    seed_ok=("seed_ok", "sum")
).reset_index().sort_values("clade")

cj.display_dataframe_to_user("Per-clade summary (count, median length, seed_ok)", summary)

plt.figure()
plt.bar(summary["clade"], summary["seed_ok"])
plt.title("Seed-eligible sequences per clade (strict rule of thumb)")
plt.xlabel("Clade")
plt.ylabel("Count seed_ok")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.show()

plt.figure()
data = [df[df["clade"]==c]["length"] for c in summary["clade"]]
plt.boxplot(data, labels=summary["clade"])
plt.title("Sequence length distribution by clade")
plt.ylabel("Length (aa)")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.show()

out_csv = "/mnt/data/opsin_seed_audit.csv"
df.to_csv(out_csv, index=False)
out_csv
