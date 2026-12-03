# qc_pipeline/read_content.py
import os
import subprocess


def build_bowtie2(batch_name, transcriptome_dir, output_base, run_id= None,):
    """
        Build bowtie2 indexes  from transcriptomes in a batch

        Parameters:
            batch_name (str): e.g. 'batch_1'
            transcriptome_dir (str): base path that contains the batch's assemblies
                                     (we will search recursively under transcriptome_dir/batch_name)
            output_dir (str): base path to write logs under {output_dir}/{batch_name}/{run_id}/stats.log
            run_id (str, optional): if set, only process this run

        Returns:
            dict: {run_id: {'fasta': path, 'log': path, 'status': 'ok'|'error'|'dry-run', 'command': '...'}}
        """

    input_dir = os.path.join(transcriptome_dir, batch_name)
    output_dir = os.path.join(output_base, batch_name)
    os.makedirs(output_dir, exist_ok=True)

    stats = {}

    # Get all fasta files in the directory
    fasta_files = [f for f in os.listdir(input_dir) if f.endswith(".fasta")]

    for fasta_file in fasta_files:
        transcriptome_path = os.path.join(input_dir, fasta_file)

        # Extract run ID
        basename = os.path.splitext(fasta_file)[0]
        current_run = [part for part in basename.split('_')
                       if part.startswith(('SRR', 'DRR', 'ERR'))]
        if not current_run:
            print(f"⚠️ No run ID found in {fasta_file}, skipping")
            continue
        current_run = current_run[0]

        # If filtering for a single run_id
        if run_id and current_run != run_id:
            continue

        # Output prefix = output_dir + run_id
        prefix_file = os.path.join(output_dir, current_run)
        os.makedirs(prefix_file, exist_ok=True)
        prefix = os.path.join(prefix_file, current_run)

        cmd =[
            "bowtie2-build",
            "--threads", "6",
            transcriptome_path, #input fasta (read-only)
            prefix #output prefix, controls .bt2 output
        ]

        print(f"[{batch_name}] Building index with bowtie2-build for {current_run}")
        print("CMD:", " ".join(cmd))

        try:
            subprocess.run(cmd, check=True)
            status = "ok"
        except subprocess.CalledProcessError as e:
            status = f"error({e.returncode})"


        stats[current_run] = {
        "fasta": transcriptome_path,
        "prefix": prefix,
        "status": status,
        "command": " ".join(cmd),
        }

    print(f"[{batch_name}] bowtie2-build finished for {len(fasta_files)} assemblies.")
    return stats