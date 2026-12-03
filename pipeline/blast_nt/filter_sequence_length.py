# pipeline/filter_sequence_length.py
from Bio import SeqIO
import os
import pandas as pd

def filter_fasta_by_length(batch_name, input_base, output_base, min_length=600):
    """
    Filters FASTA files by sequence length using Biopython.

    Parameters:
        batch_name (str): name of the batch (e.g. "batch_1")
        input_base (str): path to the directory containing batch folders
        output_base (str): path to the directory where filtered FASTAs will be written
        min_length (int): minimum sequence length to retain
    """
    # Construct input/output paths
    input_dir = os.path.join(input_base, batch_name)
    output_dir = os.path.join(output_base, batch_name)
    os.makedirs(output_dir, exist_ok=True)

    # Where to drop per-batch summary CSVs
    metadata_dir = "/path/to/spider_opsin/metadata/06_length_filtered"
    os.makedirs(metadata_dir, exist_ok=True)

    # Collect stats per file
    stats = {}

    # Pick up all .fasta files in the batch directory
    fasta_files = sorted([f for f in os.listdir(input_dir) if f.endswith(".fasta")])

    for fasta_file in fasta_files:
        run_id = fasta_file.replace("_cdhit_c95.fasta", "")
        input_fasta_path = os.path.join(input_dir, fasta_file)

        # Output filename: <run>_len_filtered.fasta (stable and not dependent on specific suffixes)
        output_fasta_path = os.path.join(output_dir, f"{run_id}_len_filtered.fasta")

        # Parse and filter sequences
        records = list(SeqIO.parse(input_fasta_path, "fasta"))
        filtered_records = [r for r in records if len(r.seq) >= min_length]

        # Write filtered sequences (writes empty file if none kept — that’s OK/explicit)
        SeqIO.write(filtered_records, output_fasta_path, "fasta")

        # Counts
        input_count = len(records)
        output_count = len(filtered_records)

        # Store per-run stats
        stats[run_id] = {
            "total": input_count,
            "kept": output_count,
            "removed": input_count - output_count,
            "input_count": input_count,
            "output_count": output_count,
        }

        print(
            f"{fasta_file}: {output_count} kept (≥{min_length}), "
            f"{input_count - output_count} removed"
        )

    # Write one summary CSV per batch (outside the loop)
    summary_rows = []
    for run_id, s in stats.items():
        summary_rows.append({
            "RunID": run_id,
            "CD-HIT-EST c0.95": s["input_count"],   # adjust label if needed
            "600_Length_filter": s["output_count"],
            "Removed": s["removed"],
        })
    df_summary = pd.DataFrame(summary_rows)
    csv_path = os.path.join(metadata_dir, f"{batch_name}_len_filter.summary.csv")
    df_summary.to_csv(csv_path, index=False)

    print(f"Summary written to: {csv_path}")
    return stats


if __name__ == "__main__":

    input_base = "/path/to/spider_opsin/05_cdhit_95_deduplication"
    output_base = "/path/to/spider_opsin/06_len_filtered"

    # List of all batches you want to process
    batches = ["batch_1", "batch_2", "batch_3", "batch_4"]

    for batch in batches:
        print(f"\n=== Processing {batch} ===")
        filter_fasta_by_length(batch, input_base, output_base, min_length=600)
