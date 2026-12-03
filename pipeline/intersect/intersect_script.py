# spider_opsin/pipeline/intersect_script.py
# -*- coding: utf-8 -*-
"""
Build Intersection on full headers:
- pyHMMER table (_merged_assigned.tsv) → filter bitscore >= 200, normalize headers
- BLAST len_filtered_renamed FASTAs → collect headers
- Intersect the two header sets
- Extract protein sequences from AA_renamed proteomes by exact header match
- Write A_intersection_opsins.faa and A_intersection_metadata.tsv

Assumptions:
- pyHMMER ProteinHeader looks like: TRINITY_DN..._len_####_<RUNID>[_plus|_minus]
- BLAST renamed headers look like: TRINITY_DN..._len_####_<RUNID>
- AA_renamed proteomes contain those exact headers
"""
import os, glob
import pandas as pd
from Bio import SeqIO

# ---- INPUT FILES ----
PYHMMER_TSV = "/path/to/spider_opsin/12_profileHMM/scans/_merged_assigned.tsv"

#BLAST_DIR   = "/path/to/spider_opsin/06_len_filtered_renamed"
BLAST_DIR   = "/path/to/spider_opsin/06_len_filtered_iqtree"

#PROTEOME_DIR= "/path/to/spider_opsin/11_TIdes_translated/AA_renamed"
PROTEOME_DIR= "/path/to/spider_opsin/11_TIdes_translated/AA_renamed_final"

# ---- OUTPUTS ----
OUTPUT_DIR = "/path/to/spider_opsin/14_overlap"

REPORT_TSV  =  os.path.join(OUTPUT_DIR, "opsin_overlap_report.tsv" )        # homology type of all headers
OUT_FASTA   = os.path.join(OUTPUT_DIR, "A_intersection_opsins.faa" )        # intersection protein sequences
OUT_TSV     = os.path.join(OUTPUT_DIR, "A_intersection_metadata.tsv")       # metadata for intersection



BITSCORE_THRESHOLD = 200.0


def normalize_header(h):
    if h.endswith("_plus"):
        return h[:-5]
    if h.endswith("_minus"):
        return h[:-6]
    return h

# 1. Load pyhmmer results
df = pd.read_csv(PYHMMER_TSV, sep="\t")

# 2. Filter by bitscore >=200
df = df[df["best_domain_bitscore"] >= BITSCORE_THRESHOLD].copy()

# 3. Normalize headers
df["Header"] = df["tides_id"].apply(normalize_header)

hmmer_ids = set(df["Header"])

# 4. Collect BLAST headers
blast_ids = set()
for fp in glob.glob(os.path.join(BLAST_DIR, "*.fasta")):
    for rec in SeqIO.parse(fp, "fasta"):
        blast_ids.add(rec.id.strip())

intersection = hmmer_ids & blast_ids
blast_only   = blast_ids - hmmer_ids
hmmer_only   = hmmer_ids - blast_ids

print(f"Intersection: {len(intersection)} | BLAST-only: {len(blast_only)} | HMMER-only: {len(hmmer_only)}")


# 5) Build report DataFrame
def rows_from(headers, homology_type, meta=False):
    if meta:
        sub = df[df["Header"].isin(headers)].copy()
        sub = sub[["Header","assigned_clade","best_domain_bitscore","best_hmm_coverage"]]
    else:
        sub = pd.DataFrame({"Header": list(headers)})
        sub["assigned_clade"] = ""
        sub["best_domain_bitscore"] = ""
        sub["best_hmm_coverage"] = ""
    sub["homology_type"] = homology_type
    return sub

report = pd.concat([
    rows_from(intersection, "intersection", meta=True),
    rows_from(blast_only,   "blast_only",  meta=False),
    rows_from(hmmer_only,   "hmmer_only",  meta=True),
], ignore_index=True)

report.to_csv(REPORT_TSV, sep="\t", index=False)

# 6) Index proteomes once
prot_index = {}
for faa in glob.glob(os.path.join(PROTEOME_DIR, "*.fa*")):
    for rec in SeqIO.parse(faa, "fasta"):
        prot_index[normalize_header(rec.id.strip())] = rec

# 7) Extract intersection proteins
df_inter = report[report["homology_type"]=="intersection"].drop_duplicates(subset=["Header"])
with open(OUT_FASTA, "w") as fasta_out, open(OUT_TSV, "w") as meta_out:
    df_inter[["Header","assigned_clade","best_domain_bitscore","best_hmm_coverage"]]\
        .to_csv(meta_out, sep="\t", index=False)
    kept = 0
    for hdr in df_inter["Header"]:
        rec = prot_index.get(hdr)
        if rec is None:
            continue
        rec.id = hdr
        rec.name = hdr
        rec.description = ""
        SeqIO.write(rec, fasta_out, "fasta")
        kept += 1
print(f"[DONE] Report: {REPORT_TSV} | Intersection FASTA: {OUT_FASTA} ({kept} seqs) | Metadata: {OUT_TSV}")