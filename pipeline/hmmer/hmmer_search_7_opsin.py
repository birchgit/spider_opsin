#/path/to/spider_opsin/pipeline/hmmer_search_7_opsin.py

"""
Script description:
-1. Loads all opsin clade HMMs (*.hmm) from HMM_DIR
-2. Runs hmmsearch of all HMMs against each proteome FASTA in PROTEOME_DIRS
-3. Exracts domain hits (per hit, per domain), computes coverage + fragmenation diagnostics
-4. Filters domains by domain i-Evlaue threshold (DOMAIN_I_E_MAX)
-5. For each (protein × clade) pair, keeps only the best-scoring domain (highest domain bitscore).
-6. For each protein, ranks clades by bitscore and records best + second-best, and flags “ambiguous” if the delta is small.
-7. Writes two TSV output files per proteome:
            all_hits.tsv = one row per (protein × clade), best domain only
            assigned.tsv = one row per protein, best/second-best summary + ambiguity flag

"""





import os, sys, glob, math, csv, pathlib
from collections import defaultdict
import pyhmmer

# -------------------------
# CONFIG — adjust as needed
# -------------------------
HMM_DIR = "/path/to/spider_opsin/12_profileHMM/profile_fastas/HMMR"
PROTEOME_DIRS = [
   "/path/to/spider_opsin/11_TIdes_translated/AA_renamed_final"
   # "/path/to/spider_opsin/11_TIdes_translated/AA_renamed",
  ]

OUT_ROOT = "/path/to/spider_opsin/12_profileHMM/scans"
os.makedirs(OUT_ROOT, exist_ok=True)

CPUS = max(1, (os.cpu_count() or 8) - 1)
PREFETCH_BLOCK = True          # True = faster, more RAM; False = stream from file

# Thresholds / rules
DOMAIN_I_E_MAX   = 1e-5        # accept domains with i-E <= this
AMBIG_DELTA_BITS = 12.0         # gap best-vs-second clade to be "unambiguous"
FRAG_GAP_AA      = 50          # large gap between domains suggests fragmentation
COVERAGE_NOTE    = 0.7         # note (not filter) if coverage below this

FA_EXT = (".faa", ".fa", ".fasta")

# -------------------------
# Helpers
# -------------------------
def list_proteomes():
    files = []
    for d in PROTEOME_DIRS:
        if not os.path.isdir(d):
            continue
        for ext in FA_EXT:
            files.extend(glob.glob(os.path.join(d, f"*{ext}")))
    return sorted(files)

def load_all_hmms(alphabet):
    names, models = [], []
    hmm_paths = sorted(glob.glob(os.path.join(HMM_DIR, "*.hmm")))
    if not hmm_paths:
        sys.exit(f"No HMM files found in {HMM_DIR}")
    for path in hmm_paths:
        with pyhmmer.plan7.HMMFile(path) as hf:
            for hmm in hf:
                name = hmm.name.decode() if hmm.name else pathlib.Path(path).stem
                names.append(name)
                models.append(hmm)
    return names, models

def dom_rows_from_hits(hmm_name, hmm, hits):
    """Extract per-domain info from TopHits for one HMM."""
    rows = []
    for hit in hits:

        target = hit.name.decode()
        # gather all passing domains
        doms = []
        for dom in hit.domains:

            hmmfrom = dom.alignment.hmm_from
            hmmto   = dom.alignment.hmm_to
            qlen    = hmm.M
            alifrom = dom.alignment.target_from
            alito   = dom.alignment.target_to
            envfrom = dom.env_from
            envto   = dom.env_to
            dscore  = dom.score
            die     = dom.i_evalue
            cov     = (hmmto - hmmfrom + 1) / float(qlen) if qlen else 0.0
            doms.append({
                "hmmfrom": hmmfrom, "hmmto": hmmto, "qlen": qlen,
                "alifrom": alifrom, "alito": alito,
                "envfrom": envfrom, "envto": envto,
                "domain_bitscore": dscore, "domain_iE": die,
                "hmm_coverage": cov,
            })
        if not doms:
            continue

        # multi-domain diagnostics (same HMM → same protein)
        doms_sorted = sorted(doms, key=lambda d: d["domain_bitscore"], reverse=True)
        domain_count = len(doms_sorted)
        domains_summary = "; ".join(f'{d["alifrom"]}-{d["alito"]}' for d in doms_sorted)

        # total coverage on HMM axis (merge overlapping [hmmfrom,hmmto])
        intervals = sorted([(d["hmmfrom"], d["hmmto"]) for d in doms_sorted])
        merged, cur = [], None
        for a,b in intervals:
            if not cur or a > cur[1]:
                if cur: merged.append(cur)
                cur = [a,b]
            else:
                cur[1] = max(cur[1], b)
        if cur: merged.append(cur)
        total_len = sum(b-a+1 for a,b in merged)
        total_cov = min(1.0, total_len / float(doms_sorted[0]["qlen"]))

        # largest gap between domain envelopes on target
        gaps = []
        if domain_count > 1:
            envs = sorted([(d["envfrom"], d["envto"]) for d in doms_sorted])
            for (a1,b1),(a2,b2) in zip(envs, envs[1:]):
                gaps.append(max(0, a2 - b1))
        max_gap = max(gaps) if gaps else 0
        fragment_like = (domain_count > 1) and (total_cov < 0.7 or max_gap >= FRAG_GAP_AA)

        # emit one row per domain (we'll keep top per (protein×clade) later)
        for d in doms_sorted:
            rows.append({
                "tides_id": target,
                "clade": hmm_name,
                "domain_bitscore": round(d["domain_bitscore"], 3),
                "domain_iE": d["domain_iE"],
                "hmmfrom": d["hmmfrom"], "hmmto": d["hmmto"], "qlen": d["qlen"],
                "alifrom": d["alifrom"], "alito": d["alito"],
                "envfrom": d["envfrom"], "envto": d["envto"],
                "hmm_coverage": round(d["hmm_coverage"], 3),
                "domain_count": domain_count,
                "domains_summary": domains_summary,
                "total_hmm_coverage": round(total_cov, 3),
                "max_inter_domain_gap": max_gap,
                "is_fragment_like": fragment_like,
            })
    return rows

def write_tsv(path, rows, header):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)

# -------------------------
# Main
# -------------------------
def main():
    alphabet = pyhmmer.easel.Alphabet.amino()
    names, hmms = load_all_hmms(alphabet)
    proteomes = list_proteomes()
    if not proteomes:
        sys.exit("No proteome FASTAs found in the given directories")

    print(f"[i] {len(hmms)} HMMs; {len(proteomes)} proteomes; {CPUS} CPUs")

    for prot in proteomes:
        run_id = pathlib.Path(prot).stem
        out_dir = os.path.join(OUT_ROOT, run_id)
        print(f"[+] {run_id}: loading sequences…")
        # Load sequences (block = faster if memory allows; else stream)
        if PREFETCH_BLOCK:
            with pyhmmer.easel.SequenceFile(prot, digital=True, alphabet=alphabet) as sf:
                seqs = sf.read_block()   # DigitalSequenceBlock
            seq_source = seqs
        else:
            seq_source = pyhmmer.easel.SequenceFile(prot, digital=True, alphabet=alphabet)

        print(f"[+] {run_id}: hmmsearch across all clades…")
        # hmmsearch returns one TopHits per HMM, in the same order
        hits_iter = pyhmmer.hmmer.hmmsearch(hmms, seq_source, cpus=CPUS)

        # Collect all domain rows across all HMMs
        domain_rows = []
        for hmm_name, hmm, top_hits in zip(names, hmms, hits_iter):
            domain_rows.extend(dom_rows_from_hits(hmm_name, hmm, top_hits))

        # Filter by domain i-Evalue
        domain_rows = [r for r in domain_rows if r["domain_iE"] <= DOMAIN_I_E_MAX]

        # Keep top domain per (protein × clade)
        best_by_pair = {}
        for r in domain_rows:
            key = (r["tides_id"], r["clade"])
            if key not in best_by_pair or r["domain_bitscore"] > best_by_pair[key]["domain_bitscore"]:
                best_by_pair[key] = r
        all_hits = list(best_by_pair.values())

        # Save all_hits.tsv
        all_hits_hdr = [
            "tides_id","clade","domain_bitscore","domain_iE",
            "hmmfrom","hmmto","qlen","alifrom","alito","envfrom","envto",
            "hmm_coverage","domain_count","domains_summary","total_hmm_coverage",
            "max_inter_domain_gap","is_fragment_like"
        ]
        write_tsv(os.path.join(out_dir, "all_hits.tsv"), all_hits, all_hits_hdr)

        # Build assigned.tsv (best & second-best clade per protein)
        by_prot = defaultdict(list)
        for r in all_hits:
            by_prot[r["tides_id"]].append(r)

        assigned = []
        for tid, rows in by_prot.items():
            rows_sorted = sorted(rows, key=lambda x: x["domain_bitscore"], reverse=True)
            best = rows_sorted[0]
            second = rows_sorted[1] if len(rows_sorted) > 1 else None
            delta = (best["domain_bitscore"] - second["domain_bitscore"]) if second else float("inf")
            is_amb = (delta < AMBIG_DELTA_BITS)
            assigned.append({
                "tides_id": tid,
                "assigned_clade": best["clade"],
                "best_domain_bitscore": best["domain_bitscore"],
                "best_domain_iE": best["domain_iE"],
                "best_hmm_coverage": best["hmm_coverage"],
                "domain_count": best["domain_count"],
                "total_hmm_coverage": best["total_hmm_coverage"],
                "second_best_clade": (second["clade"] if second else "-"),
                "second_best_bitscore": (second["domain_bitscore"] if second else "-"),
                "delta_bits": (round(delta,3) if math.isfinite(delta) else "-"),
                "is_ambiguous": is_amb,
                "note": ("LowCoverage" if best["hmm_coverage"] < COVERAGE_NOTE else ""),
            })

        assigned_hdr = [
            "tides_id","assigned_clade","best_domain_bitscore","best_domain_iE",
            "best_hmm_coverage","domain_count","total_hmm_coverage",
            "second_best_clade","second_best_bitscore","delta_bits","is_ambiguous","note"
        ]
        write_tsv(os.path.join(out_dir, "assigned.tsv"), assigned, assigned_hdr)

        print(f"[✓] {run_id}: {len(all_hits)} rows → all_hits.tsv; {len(assigned)} rows → assigned.tsv")

    print("\nDone.")

if __name__ == "__main__":
    main()
