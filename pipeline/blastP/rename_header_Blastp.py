#tool/rename_header_Blastp.py

import os, subprocess
from Bio import SeqIO
import re



proteome_dir = os.path.expanduser("/path/to/spider_opsin/08_qc_assembly/top15_low5")

#Get all fasta files in the directory
fasta_files = [f for f in os.listdir(proteome_dir) if f.endswith(".faa")]

for fasta_file in fasta_files:
    proteome_path = os.path.join(proteome_dir, fasta_file)
    output_path = proteome_path  # overwrite in place

    new_records = []
    for record in SeqIO.parse(proteome_path, "fasta"):
        header = record.description
        parts = header.split("_", 7)  # split at most 7 times
        if len(parts) == 8:
            # replace the 7th underscore with a space
            new_header = "_".join(parts[:7]) + " " + "_".join(parts[7:])
        else:
            new_header = header
        record.id = new_header.split()[0]
        record.description = new_header
        new_records.append(record)

    SeqIO.write(new_records, output_path, "fasta")
    print(f"[✔] Normalized headers written to: {output_path}")

    #performace:    >TRINITY_DN10_c0_g1_i1_len_3781_ERR14379120_minus
    #to:            >TRINITY_DN0_c1_g1_i13_len_2651 SRR3144083_minus