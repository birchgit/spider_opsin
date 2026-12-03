#pipeline/orf_tides.py
#conda activate tides_ml

import os
import subprocess
from Bio import SeqIO
import pandas as pd


def run_tides_orf(batch_name, transcriptome_dir,  run_id = None):
    """
    Translates transcriptomes using TIDES at 95% identity.

    -Walks a batch folder of transcriptomes (FASTA assemblies)
    -Runs TIdeS per transcriptome to predict ORFs (proteins)
    - Optionally uses a compact protein DB for composition/decontam (TIdeS -d)
    - Writes per‑run outputs in a clean layout under /output_base/run_id
    - (Optional) filters predicted proteins by AA length window (e.g., 260–450 aa)
    - Produces a CSV summary of counts


        batch_name (str): Name of the batch, e.g. 'batch_1'
        input_base (str): Base transcriptome dir (e.g. '04_reciprocal_blast')
        output_base (str): Base output dir (e.g. '05_deduplication')
        run_id (str, optional) : If set, only this RunID will be processed

    Returns:
        fasta files:  per run_id, CDS.fasta, protein.fasta
    """

    #0 Construct paths from batch name
    input_dir = os.path.join(transcriptome_dir, batch_name)
    #output_dir = os.path.join(output_base, batch_name)
    #os.makedirs(output_dir, exist_ok=True)

    #stats = {}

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



        print(f"[TIdeS] {current_run} ")

        #2 Run TIDES for each transcriptome
        """
        The first Tides we performed was:
        SRR17250291 _ Lactro_Hep Transcriptome Batch 2 (The highest Aranea Busco Scoring Transcripome) 
        This singular TIdes was performed without passing --model argument. 
        
        Subsequent TIdes were performed with --model argument. Passing the .pkl 
        (ML trained on the highest scoring transcriptome) 
        To prevent retraining in each step (reducing runtime). And taking advantage of the highest Busco SCORE.  
        
        """

        subprocess.run( [
            "tides", 
            "-i", transcriptome_path, 
            "-o", current_run,
            "-id", "95", # CDHIT cutoff
            "--threads", "10", #Computation useage
            "--min-orf", "600",
            "--max-orf", "10000",   "-d", "/path/to/spider_opsin/11_orf/db/tides_aa_db.dmnd",
            "--model", "/path/to/spider_opsin/11_orf/db/SRR17250291.TIdeS.pkl"
            #"--clean", We want to keep SRR17250291.600bp.NameConversion.tsv so we do need the intermediate files.
            # "--no-filter",
        ], check = True
        )

    return None
