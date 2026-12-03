# HMMER pipeline (protein-based opsin discovery)

This folder contains the HMMER-based opsin identification path.

Core steps:
1. Translate transcriptomes into protein ORFs using TIdeS
2. Normalize protein headers to maintain traceability to Trinity IDs
3. Parse InterProScan outputs to support manual seed selection
4. Build per-opsin-clade profile HMMs from curated seed sequences
5. Scan translated proteomes using HMMER (hmmsearch)
6. Assign best and second-best clade hits and record diagnostics

Notes:
- InterPro-based seed selection involved manual inspection; only the
  canonical parsing script used in practice is retained.
- This branch was not batch-structured in the original project.
- Downstream filtering used a bitscore threshold (≥200) determined
  through exploratory analysis.
