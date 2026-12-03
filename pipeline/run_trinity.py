from qc_pipeline.trinity_post_trim import trinity_run_trim


in_dir =  "/Volumes/Small_black/birce_transfer/web_run_fastq"
out_dir = "/Volumes/Small_black/birce_transfer/trimmed_fastq"
RUNID = "SRR1024076"

trinity_run_trim( in_dir,  out_dir, runid=RUNID, execute=True)