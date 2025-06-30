# pipeline/unique_grep.py
import os
from Bio import SeqIO

def run_unique_grep(batch_name, transcriptome_dir, hits_dir, output_dir, id_txt_dir):
    """
    Extract unique opsin transcripts from local tBLASTn results and save filtered FASTA files.

    Parameters:
        batch_name (str): Name of the batch (e.g. 'batch_2')
        transcriptome_dir (str): Path to original transcriptomes from Trinity
        hits_dir (str): Path to BLAST result .fasta files
        output_dir (str): Path to write filtered .fasta output
        id_txt_dir (str): Path to write transcript ID lists

    Returns:
        dict: RunID-wise stats: {run_id: {'total': X, 'matched': Y}}
    """

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(id_txt_dir, exist_ok=True)

    stats = {}
    blast_files = [f for f in os.listdir(hits_dir) if f.endswith("_blast_results.fasta")]

    for blast_file in blast_files:
        run_id = blast_file.replace("_blast_results.fasta", "")
        uniq_id_path = os.path.join(id_txt_dir, f"{run_id}.txt")
        fasta_out_path = os.path.join(output_dir, f"{run_id}.fasta")
        blast_file_path = os.path.join(hits_dir, blast_file)

        transcript_ids = {}
        with open(blast_file_path, "r") as infile:
            for line in infile:
                fields = line.strip().split("\t")
                if len(fields) > 1 and fields[1].startswith("TRINITY"):
                    transcript_ids[fields[1]] = None

        with open(uniq_id_path, "w") as out:
            for tid in transcript_ids:
                out.write(tid + "\n")

        matching_files = [f for f in os.listdir(transcriptome_dir) if run_id in f and f.endswith(".fasta")]
        if not matching_files:
            print(f"[{batch_name}] ❌ No transcriptome for {run_id}")
            continue

        transcriptome_path = os.path.join(transcriptome_dir, matching_files[0])
        records = SeqIO.to_dict(SeqIO.parse(open(transcriptome_path), "fasta"))

        matched_ids = 0
        with open(fasta_out_path, "w") as out_file:
            for tid in transcript_ids:
                if tid in records:
                    SeqIO.write(records[tid], out_file, "fasta")
                    matched_ids += 1
                else:
                    print(f"[{run_id}] ⚠️ ID not found: {tid}")

        stats[run_id] = {'total_ids': len(transcript_ids), 'matched': matched_ids}

    return stats
