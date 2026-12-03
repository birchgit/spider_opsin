#pipeline/cdhit_est_deduplication.py
import os
import subprocess
from Bio import SeqIO
import pandas as pd

def run_cdhit_deduplication(batch_name, input_base, output_base, run_id = None):
    """
    Deduplicates transcriptomes using CD-HIT-EST at 95% identity.
    Keeps only deduplicated sequences.

        batch_name (str): Name of the batch, e.g. 'batch_1'
        input_base (str): Base input dir (e.g. '04_reciprocal_blast')
        output_base (str): Base output dir (e.g. '05_deduplication')
        run_id (str, optional) : If set, only this RunID will be processed

    Returns:
        dict: Stats per run_id, including input and output sequence counts
    """

    #0 Construct paths from batch name
    input_dir = os.path.join(input_base, batch_name)
    output_dir = os.path.join(output_base, batch_name)
    os.makedirs(output_dir, exist_ok=True)

    stats = {}

    #1 Collect fasta files
    if run_id:
        fasta_files = [run_id]
    else:
        fasta_files = [
            f for f in os.listdir(input_dir) if f.endswith('.fasta')
        ]

    #2 Run CD-HIT-EST for each transcriptome
    for fasta_file in fasta_files:
        run_id = fasta_file.replace(".fasta", "")
        input_path = os.path.join(input_dir, f"{run_id}.fasta")
        output_path = os.path.join(output_dir, f"{run_id}_cdhit_c95.fasta")

        subprocess.run( [
            "cd-hit-est", "-i", input_path, "-o", output_path,
            "-c", "0.95", "-aS", "0.0", "-n", "10"
        ], check = True
        )

        #2.1 Count i/o sequences
        input_count = sum(1 for record in SeqIO.parse(input_path, "fasta"))
        output_count = sum(1 for record in SeqIO.parse(output_path, "fasta"))

        stats[run_id] = {
            "input_count": input_count,
            "output_count": output_count
        }

    metadata_dir = "/path/to/spider_opsin/metadata/05_cdhit_c95"
    os.makedirs(metadata_dir, exist_ok=True)
    summary_rows = []
    for run_id, stats in stats.items():
        summary_rows.append({
            "RunID": run_id,
            "post_04_rb": stats["input_count"],
            "CD-HIT-EST c0.95": stats["output_count"],
        })
    df_summary = pd.DataFrame(summary_rows)
    csv_path = os.path.join(metadata_dir, f"{batch_name}_cdhit_c95.summary.csv")
    df_summary.to_csv(csv_path, index = False)

    return stats
