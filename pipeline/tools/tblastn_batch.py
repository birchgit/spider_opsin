import os
import subprocess
import pandas

def run_tblastn_batch(batch_name, input_base, output_base, run_id = None):
    """
       Run tblastn for a batch of transcriptomes.

       Parameters:
           batch_name (str): Name of the batch (e.g. 'batch_1')
           input_base (str): Path to base input dir (e.g. '01_assembled')
           output_base (str): Path to base output dir (e.g. '02_tblastn')
           query_file (str): Path to opsin protein query file
           run_id (str, optional): If set, only run BLAST for this RunID
       """

    #0 Construct paths
    input_dir = os.path.join(input_base, batch_name)
    blastdb_dir = os.path.join(output_base, batch_name, "db")
    hits_dir = os.path.join(output_base, batch_name, "hits")
    os.makedirs(blastdb_dir, exist_ok=True)
    os.makedirs(hits_dir, exist_ok=True)

    #0.1 introduce query
    query_file = os.path.expanduser("/path/to/spider_opsin/query/NCBI_Araneae_opsin_proteins.fas")

    #1 Collect fasta files
    fasta_files =
