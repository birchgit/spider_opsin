#pipeline/split_large_fasta.py

import os

def split_fasta_by_character_limit(input_fasta, output_dir, max_chars=100000):
    """
    Splits a FASTA file into smaller chunks such that each chunk contains up to `max_chars` characters total.

    Parameters:
    - input_fasta (str): Path to the input FASTA file.
    - output_dir (str): Directory where the chunked FASTA files will be saved.
    - max_chars (int): Maximum number of characters allowed per chunk (default 100000).

    Returns:
    - None (writes chunked FASTA files to disk)
    """
    if os.path.getsize(input_fasta) < 200000:
        print(f"✅ {input_fasta} is under 200KB — skipping split.")
        return

    os.makedirs(output_dir, exist_ok=True)
    run_id = os.path.splitext(os.path.basename(input_fasta))[0]
    chunk, chunk_len, chunk_index = [], 0, 1

    def write_chunk(chunk_lines, index):
        if chunk_lines:
            out_file = os.path.join(output_dir, f"{run_id}_chunk{index}.fasta")
            with open(out_file, "w") as f:
                f.write("".join(chunk_lines))
            print(f"📦 Saved {out_file} ({sum(len(l) for l in chunk_lines)} characters)")

    with open(input_fasta) as f:
        current_record = []
        for line in f:
            if line.startswith(">") and current_record:
                record_len = sum(len(l) for l in current_record)
                if chunk_len + record_len > max_chars:
                    write_chunk(chunk, chunk_index)
                    chunk_index += 1
                    chunk, chunk_len = [], 0
                chunk.extend(current_record)
                chunk_len += record_len
                current_record = []
            current_record.append(line)

        if current_record:
            record_len = sum(len(l) for l in current_record)
            if chunk_len + record_len > max_chars:
                write_chunk(chunk, chunk_index)
                chunk = current_record
                chunk_index += 1
            else:
                chunk.extend(current_record)
        write_chunk(chunk, chunk_index)


def run_batch_split(input_dir, output_base_dir, run_id=None, max_chars=100000):
    for file in os.listdir(input_dir):
        if file.endswith(".fasta"):
            current_run = os.path.splitext(file)[0]
            if run_id and current_run != run_id:
                continue
            input_path = os.path.join(input_dir, file)
            output_dir = os.path.join(output_base_dir, current_run)
            split_fasta_by_character_limit(input_path, output_dir, max_chars=max_chars)