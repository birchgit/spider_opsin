# compbio/spider_opsin/tool/rename_prt_iqtree_ready.py

# Input AA headers like:
#   >TRINITY_DN1_c0_g2_i1_len_1836_SRR6425911_minus
# Output AA headers:
#   >{TAX_TAG}_{RUNID}_{DN1_c0_g2_i1}_len_{1836}_{minus}

import os, re
import pandas as pd
from Bio import SeqIO

# --- paths (edit if needed) ---
INPUT_DIR = "/path/to/spider_opsin/11_TIdes_translated/AA_renamed"
OUTPUT_DIR = "/path/to/spider_opsin/11_TIdes_translated/AA_renamed_final"
os.makedirs(OUTPUT_DIR, exist_ok=True)
RUNMAP_CSV = "/path/to/spider_opsin/metadata/inventory_master_aran.csv"

# Manual overrides for missing run IDs
MANUAL_GEN_SPE = {
    "SRR946952": "HSC_Tac_tri",
    "SRR1145694": "WS_Dam_var",
    "SRR1145698": "UWS_Mas_gig",
    "SRR1145732": "HSC_Lim_pol",
    "SRR1514899": "Oec_nav",
    "SRR1721600": "SCRP_Pan_imp",
    "SRR1721804": "SCRP_Cha_cel",
    "SRR6997625": "SHZ_Ste_por",
}

# Accept SRR/ERR/DRR
RUNID_RE = r'(?:SRR|ERR|DRR)\d+'
HDR_RE = re.compile(rf'^TRINITY_(?P<dn>DN\d+_c\d+_g\d+_i\d+)_len_(?P<len>\d+)_(?P<run>{RUNID_RE})_(?P<strand>plus|minus)$')

FA_EXTS = (".faa", ".fa", ".fasta", ".fas")

def build_run_map(csv_path):
    df = pd.read_csv(csv_path)
    # expects: 'genus','species','run'
    gen = df['genus'].astype(str).str[:3].str.capitalize()
    spe = df['species'].astype(str).str[:3].str.lower()
    df['Gen_spe'] = gen + '_' + spe
    run_map = df.set_index('run')['Gen_spe'].to_dict()
    run_map.update(MANUAL_GEN_SPE)
    return run_map

def make_new_header(old_id, run_map):
    m = HDR_RE.match(old_id)
    if not m:
        raise ValueError(f"Header pattern mismatch: {old_id}")
    dn = m.group('dn')
    ln = m.group('len')
    run = m.group('run')
    strand = m.group('strand')
    tax = run_map.get(run, "UNK_UNK")
    return f"{tax}_{run}_{dn}_len_{ln}_{strand}"

def process_one_file(in_path, out_path, run_map):
    n_in, n_ok, n_skip = 0, 0, 0
    out_records = []
    for rec in SeqIO.parse(in_path, "fasta"):
        n_in += 1
        new_id = make_new_header(rec.id, run_map)
        if new_id is None:
            n_skip += 1
            continue
        rec.id = new_id
        rec.name = new_id
        rec.description = ""
        out_records.append(rec)
        n_ok += 1
    if out_records:
        SeqIO.write(out_records, out_path, "fasta")
    print(f"[{os.path.basename(in_path)}] {n_in} read | {n_ok} renamed | {n_skip} skipped -> {os.path.basename(out_path)}")

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    run_map = build_run_map(RUNMAP_CSV)
    for fn in os.listdir(INPUT_DIR):
        if not fn.lower().endswith(FA_EXTS):
            continue
        in_path = os.path.join(INPUT_DIR, fn)
        root, ext = os.path.splitext(fn)
        out_path = os.path.join(OUTPUT_DIR, f"{root}.IQtreenames{ext}")
        process_one_file(in_path, out_path, run_map)
    print("[done] AA header unification complete.")

if __name__ == "__main__":
    main()
