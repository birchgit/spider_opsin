
# pipeline/summarize_hmmr_search.py


import os, glob, pandas as pd
#SCANS_ROOT = "/path/to/spider_opsin/12_profileHMM/scans"
SCANS_ROOT =  "/path/to/spider_opsin/12_profileHMM/Analysis_1/scans"
OUT_DIR = os.path.join(SCANS_ROOT, "Search_analysis")
os.makedirs(OUT_DIR, exist_ok=True)

# Coverage thresholds per clade for the main per-run counts
COV_THRESH = {
    "LWS_RH1":      0.6,
    "LWS_RH2":     0.6,
    "MWS" : 0.6,
    "SWS_RH3":  0.6,   # <-- use this exact name
    "RH7":          0.6,
    "Peropsin":     0.9,
    "Pteropsin":    0.8,
    "Arthropsin":   0.8,
}

VISUAL_CLADE_NAMES = ["LWS_RH1", "LWS_RH2", "MWS", "SWS_RH3"]

def load_runs():
    rows = []
    for run_dir in sorted(glob.glob(os.path.join(SCANS_ROOT, "*"))):
        base = os.path.basename(run_dir)
        run_id = base.replace(".AA.renamed", "")
        if not os.path.isdir(run_dir) or run_id.startswith("_"):
            continue
        p = os.path.join(run_dir, "assigned.tsv")
        if os.path.exists(p):
            df = pd.read_csv(p, sep="\t")
            df["RunID"] = run_id
            rows.append(df)
    if not rows:
        raise SystemExit("No assigned.tsv files found.")
    return pd.concat(rows, ignore_index=True)

A = load_runs()
A["best_hmm_coverage"] = pd.to_numeric(A["best_hmm_coverage"], errors="coerce")


# Normalize clade names coming from HMM names like 'LWS_RH2.c98'
def norm_clade(s: str) -> str:
    s = str(s)
    for suf in (".c98", ".c95", ".hmm"):
        if s.endswith(suf):
            s = s[: -len(suf)]
    return s.replace(":", "_").replace("-", "_")


A["assigned_clade"] = A["assigned_clade"].map(norm_clade)


# Helper: count assigned hits for a clade with a coverage floor
def count_clade(df, clade, cov_min):
    sub = df[(df["assigned_clade"] == clade) & (df["best_hmm_coverage"] >= cov_min)]
    return int(len(sub))

runs = sorted(A["RunID"].unique())
records = []
for r in runs:
    AR = A[A["RunID"] == r]

    counts = {
        "Rh1_count(≥0.6cov)":      count_clade(AR, "LWS_RH1",     COV_THRESH["LWS_RH1"]),
        "Rh2_count(≥0.6cov)":      count_clade(AR, "LWS_RH2",    COV_THRESH["LWS_RH2"]),
        "MWS_count(≥0.6cov)":      count_clade(AR, "MWS",    COV_THRESH["MWS"]),
        "Rh3_count(≥0.6cov)":      count_clade(AR, "SWS_RH3", COV_THRESH["SWS_RH3"]),
        "Rh7_count(≥0.6cov)":      count_clade(AR, "RH7",         COV_THRESH["RH7"]),
        "Peropsin_count(≥0.9cov)": count_clade(AR, "Peropsin",    COV_THRESH["Peropsin"]),
        "Pteropsin_count(≥0.8cov)":count_clade(AR, "Pteropsin",   COV_THRESH["Pteropsin"]),
        "Arthropsin_count(≥0.8cov)":count_clade(AR, "Arthropsin", COV_THRESH["Arthropsin"]),
    }

    # Totals
    total_visual = (
        counts["Rh1_count(≥0.6cov)"] +
        counts["Rh2_count(≥0.6cov)"] +
        counts["MWS_count(≥0.6cov)"] +
        counts["Rh3_count(≥0.6cov)"]
    )
    total_opsins = sum(counts.values())

    # Mean coverage over all kept rows (use each clade's own threshold)
    kept_frames = []
    for clade, cov in COV_THRESH.items():
        kept_frames.append(
            AR[(AR["assigned_clade"] == clade) & (AR["best_hmm_coverage"] >= cov)][["best_hmm_coverage"]]
        )
    kept = pd.concat(kept_frames) if kept_frames else AR.iloc[0:0]
    mean_cov = kept["best_hmm_coverage"].mean() if not kept.empty else 0.0

    records.append({
        "RunID": r,
        **counts,
        "Total_visual_opsins": total_visual,
        "Total_opsins": total_opsins,
        "mean_coverage_all": round(float(mean_cov or 0.0), 3),
    })

pd.DataFrame(records).to_csv(os.path.join(OUT_DIR, "all_hmmr_opsins_2.csv"), index=False)

# Run × Clade metrics table (one row per run×clade)
metrics = []
for (r, c), sub in A.groupby(["RunID", "assigned_clade"]):
    if sub.empty:
        continue
    metrics.append({
        "RunID": r,
        "clade": c,
        "n_assigned": len(sub),
        "median_bits": sub["best_domain_bitscore"].median(),
        "p10_bits": sub["best_domain_bitscore"].quantile(0.10),
        "p90_bits": sub["best_domain_bitscore"].quantile(0.90),
        "median_cov": sub["best_hmm_coverage"].median(),
        "frac_cov_ge_0.6": (sub["best_hmm_coverage"] >= 0.6).mean(),
    })
pd.DataFrame(metrics).to_csv(os.path.join(OUT_DIR, "run_clade_metrics_2.tsv"), sep="\t", index=False)

# All-runs totals per clade
tot = A.groupby("assigned_clade").agg(
    N_total_assigned=("tides_id", "size"),
    median_bits=("best_domain_bitscore", "median"),
    median_cov=("best_hmm_coverage", "median")
).reset_index().rename(columns={"assigned_clade": "clade"})

print(sorted(A["assigned_clade"].unique()))
tot.to_csv(os.path.join(OUT_DIR, "clade_totals_2.tsv"), sep="\t", index=False)

print("[✓] Wrote:",
      os.path.join(OUT_DIR, "all_hmmr_opsins_2.csv"),
      os.path.join(OUT_DIR, "run_clade_metrics_2.tsv"),
      os.path.join(OUT_DIR, "clade_totals_2.tsv"))
