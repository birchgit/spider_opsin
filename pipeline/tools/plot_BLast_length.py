# tool/plotting/plot_Blast_length.py


#MATPLOTLIB

"""
Path-1 length histogram (final reciprocal-BLAST hits, nucleotide).
- Scans 04_tophit_evalue_minus10_rb/batch_* for *.fasta
- Skips 'no_hits' and zero-byte files
- Writes:
  - path1_lengths_per_seq.csv
  - path1_lengths_per_run.csv
  - F1_path1_histogram_matplotlib_linear.png
  - F1_path1_histogram_matplotlib_logx.png
"""

import os, sys, math, csv
from pathlib import Path
from statistics import mean, pstdev
from Bio import SeqIO
import matplotlib.pyplot as plt
import matplotlib as mpl


BASE = Path("/path/to/spider_opsin")
IN_RB_04  = BASE / "04_tophit_evalue_minus10_rb"
IN_CDHITEST_05 = BASE / "05_cdhit_95_deduplication"
OUT_DIR = BASE / "09_visualization" / "Blastlength_vs_busco"
OUT_DIR.mkdir(parents=True, exist_ok=True)

per_seq_rows, per_run_rows = [], []
all_lengths, contributing_runs = [], set()
diag = []

batches = [d for d in IN_CDHITEST_05.iterdir() if d.is_dir() and d.name.startswith("batch_")]


def freedman_diaconis_bins(lengths):
    if len(lengths) < 2:
        return 10
    q1 = np.percentile(lengths, 25)
    q3 = np.percentile(lengths, 75)
    iqr = q3 - q1
    if iqr == 0:
        return min(50, max(10, int(math.sqrt(len(lengths)))))
    bw = 2 * iqr / (len(lengths) ** (1/3))
    if bw <= 0:
        return min(50, max(10, int(math.sqrt(len(lengths)))))
    n_bins = int((max(lengths) - min(lengths)) / bw)
    return max(10, min(200, n_bins))

# numpy only used for percentiles; falls back if missing
try:
    import numpy as np
except ImportError:
    np = None

for batch_dir in sorted(batches):
    batch = batch_dir.name
    for fp in sorted(batch_dir.glob("*.fasta")):
        if fp.name == "README" or fp.name == "manifest.csv":
            continue
        if fp.stat().st_size == 0:
            diag.append((batch, fp.name, "zero-byte"))
            continue
        run = fp.stem  # e.g., SRR1048826
        if run.lower() == "no_hits":
            continue
        lengths = []
        ids = []
        try:
            for rec in SeqIO.parse(fp, "fasta"):
                L = len(rec.seq)
                per_seq_rows.append([run, batch, rec.id, L])
                lengths.append(L); ids.append(rec.id)
        except Exception as e:
            diag.append((batch, fp.name, f"parse-error:{e}"))
            continue

        if len(lengths) == 0:
            per_run_rows.append([run, batch, 0, None, None, None, None, None, None, None])
            continue

        # summary stats
        arr = np.array(lengths) if np is not None else sorted(lengths)
        def percentile(p):
            if np is not None:
                return float(np.percentile(arr, p))
            # simple fallback:
            idx = int(round((p/100)*(len(arr)-1)))
            return float(arr[idx])

        n = len(lengths)
        mn = min(lengths); q1 = percentile(25); med = percentile(50); avg = sum(lengths)/n; q3 = percentile(75); mx = max(lengths)
        sd = (pstdev(lengths) if n>1 else 0.0)
        per_run_rows.append([run, batch, n, mn, q1, med, avg, q3, mx, sd])

# write CSVs
seq_csv = OUT_DIR / "path1_lengths_per_seq.csv"
run_csv = OUT_DIR / "path1_lengths_per_run.csv"
with open(seq_csv, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["Run","Batch","seq_id","nt_length"]); w.writerows(per_seq_rows)
with open(run_csv, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["Run","Batch","n_hits","len_min","len_q1","len_median","len_mean","len_q3","len_max","len_sd"]); w.writerows(per_run_rows)

# Use Arial if present; otherwise fall back cleanly
mpl.rcParams['font.family'] = 'sans-serif'
mpl.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
mpl.rcParams['font.size'] = 11
mpl.rcParams['axes.titlesize'] = 12
mpl.rcParams['axes.labelsize']  = 11
mpl.rcParams['xtick.labelsize'] = 10
mpl.rcParams['ytick.labelsize'] = 10

mpl.rcParams['figure.dpi']   = 150     # on-screen
mpl.rcParams['savefig.dpi']  = 300     # file export
mpl.rcParams['savefig.bbox'] = 'tight'
mpl.rcParams['savefig.pad_inches'] = 0.1
mpl.rcParams['pdf.fonttype'] = 42      # embed TrueType (crisper text)
mpl.rcParams['ps.fonttype']  = 42

# Plot histogram (all runs pooled)
all_lengths = [row[3] for row in per_seq_rows]  # nt_length
if all_lengths:
    # counts for legend
    n = len(all_lengths)
    m = len({row[0] for row in per_seq_rows})  # unique RunIDs
    max_len = max(all_lengths)

    # choose bins
    if np is not None:
        bins = freedman_diaconis_bins(all_lengths)
    else:
        bins = min(100, max(20, int(math.sqrt(n))))

        # --- Side-by-side plots ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    # Linear scale
    ax1.hist(all_lengths, bins=bins, edgecolor="black")
    ax1.set_xlim(0, max_len)
    ax1.set_xlabel("Transcript length [nt] (bp)")
    ax1.set_ylabel("Count")
    ax1.set_title("Length distribution (linear scale)")
    ax1.plot([], [], " ", label=f"n = {n} transcripts")
    ax1.plot([], [], " ", label=f"m = {m} RunIDs")
    ax1.legend(loc="upper right", frameon=True)

    # Log x-axis
    ax2.hist(all_lengths, bins=bins, edgecolor="black")
    ax2.set_xscale("log")
    ax2.set_xlim(1, max_len)  # avoid log(0)
    ax2.set_xlabel("Transcript length [nt] (bp, log scale)")
    ax2.set_ylabel("Count")
    ax2.set_title("Length distribution (log scale)")
    ax2.plot([], [], " ", label=f"n = {n} transcripts")
    ax2.plot([], [], " ", label=f"m = {m} RunIDs")
    ax2.legend(loc="upper right", frameon=True)

    # Shared title
    # fig.suptitle("Length distribution of Post-04-Rec.BLAST Opsin hits", fontsize=14)
    fig.suptitle("Length distribution of Post-Deduplication Opsin hits", fontsize=14)


    plt.tight_layout(rect=[0, 0, 1, 0.96])  # leave space for suptitle
    #plt.savefig(OUT_DIR / "F1_path1_POSTRB_side_by_side.png", dpi=500)
    plt.savefig(OUT_DIR / "F1_path1_POST05_side_by_side.png", dpi=500)
    plt.close()