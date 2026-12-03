#pipeline/BlastP_topbusco.py

import os, subprocess
from Bio import SeqIO
import re


proteome_dir = os.path.expanduser("/path/to/spider_opsin/08_qc_assembly/top15_low5")
blastdb_dir = os.path.expanduser("/13_BLastP/Top_LowScoring_only/db")
query_file = os.path.expanduser("/path/to/spider_opsin/query/aa/NCBI_Araneae_opsin_proteins_partial_reduced.fas")
hits_dir = os.path.expanduser("/13_BLastP/Top_LowScoring_only/hits")
os.makedirs(blastdb_dir, exist_ok=True)
os.makedirs(hits_dir, exist_ok=True)

#Get all fasta files in the directory
fasta_files = [f for f in os.listdir(proteome_dir) if f.endswith(".faa")]


for fasta_file in fasta_files:
    proteome_path = os.path.join(proteome_dir, fasta_file)

    # Extract SRA ID (filename without extension)
    basename = os.path.splitext(fasta_file)[0]
    sra_id = [part for part in basename.split('.') if
              part.startswith('SRR') or part.startswith('DRR') or part.startswith('ERR')][0]

    # Define BLAST database and output file names
    db_name = os.path.join(blastdb_dir, sra_id)
    output_file = os.path.join(hits_dir, f"{sra_id}_blastp_results.txt")

    # Step 1: Create BLAST database
    print(f"Creating BLAST database for {sra_id}...")
    subprocess.run([
        "makeblastdb",
        "-in", proteome_path,
        "-out", db_name,
        "-parse_seqids",
        "-blastdb_version", "5",
        "-dbtype", "prot"
    ], check=True)

    # Step 2: Run blastP search for this transcriptome
    print(f"Running BLAST for {sra_id}...")
    subprocess.run([
        "blastp",
        "-db", db_name,
        "-query", query_file,
        "-evalue", "1e-5",
        "-seg", "yes",
        "-comp_based_stats", "2",
        "-max_hsps", "1",
        "-max_target_seqs", "50",
        "-num_threads", "9",
        "-outfmt",
        "6 qseqid sseqid pident length mismatch gapopen qstart qend qlen sstart send slen evalue bitscore qcovs qcovhsp"
        ,
        "-out", output_file
    ], check=True)

print("✅ BLASTP completed for all proteomes.")