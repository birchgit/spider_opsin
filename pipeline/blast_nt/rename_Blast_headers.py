#spider_opsin/pipeline/rename_Blast_headers.py
# -*- coding: utf-8 -*-
"""
Rename BLAST len-filtered FASTAs so headers match TIDES/pyHMMER convention:
>TRINITY_DNxxx_cY_gZ_iW len=1287 path=...  -->  >TRINITY_DNxxx_cY_gZ_iW_len_1287_<RUNID>

Input dirs:
  /path/to/spider_opsin/06_len_filtered/batch_1
  /path/to/spider_opsin/06_len_filtered/batch_2
  /path/to/spider_opsin/06_len_filtered/batch_3

Output dir:
  /path/to/spider_opsin/06_len_filtered_renamed
Files are saved as: <RUNID>.fasta (e.g., DRR296868.fasta)

Strict behavior:
- Requires a 'len=NUMBER' token in the original header.
- Skips zero-byte inputs.
- No heuristic fallbacks.
"""

import os, re, sys
from Bio import SeqIO

INPUT_DIRS = [
    "/path/to/spider_opsin/06_len_filtered/batch_1",
    "/path/to/spider_opsin/06_len_filtered/batch_2",
    "/path/to/spider_opsin/06_len_filtered/batch_3",
]
OUT_DIR = "/path/to/spider_opsin/06_len_filtered_renamed"

LEN_RE = re.compile(r"\blen=(\d+)\b")

def process_file(in_path, out_dir):
    runid = os.path.basename(in_path).split("_", 1)[0]  # e.g., DRR296868_len_filtered.fasta -> DRR296868
    if not runid:
        print(f"[WARN] Could not parse RunID from filename: {in_path}")
        return 0, 0

    if os.path.getsize(in_path) == 0:
        print(f"[SKIP] Zero-byte file: {in_path}")
        return 0, 0

    out_path = os.path.join(out_dir, f"{runid}.fasta")
    renamed = 0
    total = 0

    with open(out_path, "w") as out_handle:
        for rec in SeqIO.parse(in_path, "fasta"):
            total += 1
            # rec.id = token up to first whitespace (e.g., TRINITY_DN..._i1)
            trinity_id = rec.id

            # rec.description = full header line without '>'
            desc = rec.description
            m = LEN_RE.search(desc)
            if not m:
                # strict: refuse to guess; report and skip
                print(f"[WARN] Missing len= token; skipping record in {runid}: '{desc}'")
                continue
            length_token = m.group(1)

            new_header = f"{trinity_id}_len_{length_token}_{runid}"
            rec.id = new_header
            rec.name = new_header
            rec.description = ""  # keep header clean

            SeqIO.write(rec, out_handle, "fasta")
            renamed += 1

    print(f"[OK] {runid}: {renamed}/{total} records renamed -> {out_path}")
    return renamed, total

def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    grand_total = 0
    grand_renamed = 0

    for d in INPUT_DIRS:
        if not os.path.isdir(d):
            print(f"[WARN] Missing directory: {d}")
            continue
        for fname in sorted(os.listdir(d)):
            if not fname.endswith(".fasta"):
                continue
            in_path = os.path.join(d, fname)
            r, t = process_file(in_path, OUT_DIR)
            grand_renamed += r
            grand_total += t

    print(f"[SUMMARY] Renamed {grand_renamed}/{grand_total} records across batches.")

if __name__ == "__main__":
    sys.exit(main())
