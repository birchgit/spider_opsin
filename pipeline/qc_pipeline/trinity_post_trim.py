# qc_pipeline/trinity_post_trim.py
# Minimal, commented: (1) find_pairs → discover *_1/_2.fastq.gz pairs
#                     (2) trinity_run → run ONE run or ALL runs (runid=None)

import os
import subprocess


def find_pairs(data_dir):
    """Return {runid: (left_host, right_host)} for *_1.fastq.gz/*_2.fastq.gz in data_dir (recursively)."""
    pairs = {}

    # os.walk recurses through all folders under data_dir
    for root, _, files in os.walk(data_dir):
            # We only consider  files ending with "_1.fastq.gz"
            if f.endswith("_1.fastq.gz"):
                rid = f[:-len("_1.fastq.gz")] # strip the suffix to get the RUNID
                left  = os.path.join(root, f) # absolute host path to _1.fastq.gz
                right = os.path.join(root, rid + "_2.fastq.gz") # expected mate file

                # Only accept if the mate exists next to it
                if os.path.exists(right):
                    pairs[rid] = (left, right)
    return pairs

def trinity_run_trim(
                host_in_dir, host_out_dir,
                runid=None,
                execute=False,
                continue_on_error=True
):

    """
    Build (and optionally run) the docker command for Trinity

    1. First calls find_pairs(host_in_dir) to discover all *_1/_2.fastq.gz pairs.
    If runid is None → run **all** detected pairs under host_in_dir.
    If runid is set → run only that pair.

    Mount:
        host_in_dir  -> /data  (read-only)
        host_out_dir -> /out
    This means, inside the container, inputs are under /data/... and outputs will be written to /out/<RUNID>.
    If execute=False → DRY RUN: print the full docker command for each run, do not launch containers.

    Trinity command:
    Trinity --seqType fq -trimmomatic --no_run_inchworm --left ... --right ... --CPU 7 --max_memory= 30

    RETURNS:
      A dict {runid: {"status": "ok"|"error(rc)"|"dry-run", "rc": int|None, "cmd": list}}

    """


    cont_in, cont_out = "/data", "/out"

    # 1) Discover all pairs under the input directory.
    pairs = find_pairs(host_in_dir)

    if not pairs:
        print(f"[WARNING] no pairs found under: {host_in_dir}")
        return

    # 2) Decide whether to run one specific run or all of them.
    if runid is not None:
        if runid not in pairs:
            print(f"[ERROR] requested runid '{runid}' not found.")
            return
        items = [(runid,) + pairs[runid]] # [(rid, left_host, right_host)]
    else:
        # Sort for stable, predictable order
        items = [(rid,) + v for rid, v in sorted(pairs.items())]

    results = {}

    # 3) Loop over the selected runs.
    for rid, left_host, right_host in items:
        # Ensure the host output dir for this run exists so Docker can write into it via /out
        os.makedirs(os.path.join(host_out_dir, rid), exist_ok=True)

        # Convert host paths to container-visible paths
        #They are made relative to 'host_in_dir'
        left_ctr = f"{cont_in}/{os.path.relpath(left_host, host_in_dir).replace(os.sep, '/')}"
        right_ctr = f"{cont_in}/{os.path.relpath(right_host, host_in_dir).replace(os.sep, '/')}"

        out_ctr_run = f"{cont_out}/{runid}"
        cont_fasta = f"{out_ctr_run}/Trinity.fasta"
        os.makedirs(os.path.join(host_out_dir, runid), exist_ok=True)



        cmd = [
            "docker", "run", "--rm", "--platform", "linux/amd64",
            "-v", f"{host_in_dir}:{cont_in}:ro",
            "-v", f"{host_out_dir}:{cont_out}",
            "trinityrnaseq/trinityrnaseq",
            "Trinity",
            "--seqType", "fq", "--trimmomatic",
            "--CPU", "7", "--max_memory", "30G",
            "--no_run_inchworm", "--no_normalize_reads"
            "--left", left_ctr,
            "--right", right_ctr,
            "--output", cont_fasta
        ]


        print(f"[INFO] Running Trinity for {runid}")
        print("CMD:", " ".join(cmd))

        if execute:
            # Real run (not dry-run). We *do not* raise on error so we can continue.
            host_log = os.path.join(host_out_dir, rid, "trinity.log")
            with open(host_log, "wb") as logf:
                proc = subprocess.run(cmd, stdout=logf, stderr=subprocess.STDOUT)
            rc = proc.returncode
            if rc == 0:
                results[rid] = {"status": "ok", "rc": 0, "cmd": cmd}
                print(f"[OK] {rid}")
            else:
                results[rid] = {"status": f"error({rc})", "rc": rc, "cmd": cmd}
                print(f"[FAIL] {rid} (rc={rc})")
                if not continue_on_error:
                    break
        else:
            # DRY-RUN path: we only recorded the command and move on.
            results[rid] = {"status": "dry-run", "rc": None, "cmd": cmd}


    # Simple summary at the end (useful in both dry-run and execute modes).
    ok = sum(1 for v in results.values() if v["status"] == "ok")
    fail = sum(1 for v in results.values() if str(v["status"]).startswith("error"))
    dry = sum(1 for v in results.values() if v["status"] == "dry-run")
    print(f"[SUMMARY] total={len(results)} ok={ok} fail={fail} dry={dry}")
    return results



    print(f"[{INFO}] No INCHWORM Trinity run for all {len(fasta_files)} assemblies.")
