import os
import subprocess

#Define paths

transcriptome_dir = os.path.expanduser("/path/to/spider_opsin/00_assembled/batch_2")
blastdb_dir = os.path.expanduser("/path/to/spider_opsin/01_tblastn/batch_2/db")
query_file = os.path.expanduser("/path/to/spider_opsin/query/NCBI_Araneae_opsin_proteins.fas")
hits_dir = os.path.expanduser("/path/to/spider_opsin/01_tblastn/batch_2/hits")
os.makedirs(blastdb_dir, exist_ok=True)
os.makedirs(hits_dir, exist_ok=True)

#Get all fasta files in the directory
fasta_files = [f for f in os.listdir(transcriptome_dir) if f.endswith(".fasta")]

for fasta_file in fasta_files:
    transcriptome_path = os.path.join(transcriptome_dir, fasta_file)

    # Extract SRA ID (filename without extension)
    basename = os.path.splitext(fasta_file)[0]
    sra_id = [part for part in basename.split('_') if
              part.startswith('SRR') or part.startswith('DRR') or part.startswith('ERR')][0]

    # Define BLAST database and output file names
    db_name = os.path.join(blastdb_dir, sra_id)
    output_file = os.path.join(hits_dir, f"{sra_id}_blast_results.fasta")

    # Step 1: Create BLAST database
    print(f"Creating BLAST database for {sra_id}...")
    subprocess.run([
        "makeblastdb",
        "-in", transcriptome_path,
        "-out", db_name,
        "-parse_seqids",
        "-blastdb_version", "5",
        "-dbtype", "nucl"
    ], check=True)

    # Step 2: Run tblastn search for this transcriptome
    print(f"Running BLAST for {sra_id}...")
    subprocess.run([
        "tblastn",
        "-db", db_name,
        "-query", query_file,
        "-evalue",  "1e-5",
        #-max_target_seqs flag at default 500
        "-out", output_file,
        "-num_threads", "9",
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore sseq"
    ], check=True)

print("BLAST search completed for all transcriptomes.")