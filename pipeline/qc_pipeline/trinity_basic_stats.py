# qc_pipeline/trintity_basic_stats.py
import os
import subprocess


def trinity_basic_stats(batch_name, transcriptome_dir, output_dir, run_id= None,):
    """
        Run Trinity util/TrinityStats.pl in Docker for each Trinity FASTA (batch-aware).

        Parameters:
            batch_name (str): e.g. 'batch_1'
            transcriptome_dir (str): base path that contains the batch's assemblies
                                     (we will search recursively under transcriptome_dir/batch_name)
            output_dir (str): base path to write logs under {output_dir}/{batch_name}/{run_id}/stats.log
            run_id (str, optional): if set, only process this run
            docker_image (str): Trinity Docker image (TrinityStats.pl must be on PATH)
            docker_platform (str, optional): set to "linux/amd64" if image lacks arm64
            dry_run (bool): print commands only

        Returns:
            dict: {run_id: {'fasta': path, 'log': path, 'status': 'ok'|'error'|'dry-run', 'command': '...'}}
        """

    input_dir = os.path.join(transcriptome_dir, batch_name)
    out_dir = os.path.join(output_dir, batch_name)
    os.makedirs(out_dir, exist_ok=True)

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
            print(f"⚠ No run ID found in {fasta_file}, skipping")
            continue
        current_run = current_run[0]

        # If filtering for a single run_id
        if run_id and current_run != run_id:
            continue


        # Output file name
        log_name = f"{current_run}_basic_stat.log"


        # Docker mounts and command
        # host represents local file, cont. expresses the mounted docker container
        host_in_dir = os.path.abspath(input_dir)
        host_out_dir = os.path.abspath(out_dir)
        cont_in = "/in"
        cont_out = "/out"
        cont_fasta = f'{cont_in}/{fasta_file}'

        cmd =[
            "docker", "run", "--rm", "--platform", "linux/amd64",
            "-v", f"{host_in_dir}:{cont_in}:ro",
            "-v", f"{host_out_dir}:{cont_out}",
            "trinityrnaseq/trinityrnaseq",
            "bash", "-lc",
            f'/usr/local/bin/util/TrinityStats.pl "{cont_fasta}" &> "{cont_out}/{log_name}"'

        ]

        print(f"[{batch_name}] Running TrinityStats for {current_run}")
        print("CMD:", " ".join(cmd))

        try:
            subprocess.run(cmd, check=True)
            status = "ok"
        except subprocess.CalledProcessError as e:
            status = f"error({e.returncode})"


        stats[current_run] = {
            "fasta": transcriptome_path,
            "log": log_path,
            "status": status,
            "command": " ".join(cmd),

        }

    print(f"[{batch_name}] TrinityStats finished for {len(fasta_files)} assemblies.")
    return stats