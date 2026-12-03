# Spider opsin discovery workflow

This repository contains research code used for transcriptome-based opsin discovery in spiders.

The code is provided as a research-code archive supporting the associated study project. It is not intended as a general-purpose software package or fully automated end-to-end pipeline.

## Project scope

The workflow was developed to identify candidate opsin sequences from spider transcriptomes using complementary homology-search approaches:

1. tBLASTn searches against Trinity-assembled transcriptomes using annotated spider opsin protein queries.
2. HMMER searches of translated transcriptome-derived proteomes using clade-specific profile hidden Markov models.
3. Reconciliation of BLAST- and HMMER-derived candidate sets.
4. Preparation of candidate sequences for phylogenetic validation.
5. Generation of summary tables and figures used in the study project report.

## Repository structure

The main analysis code is organized under `pipeline/`.

- `pipeline/blast_nt/`: BLAST-based transcript-level candidate recovery and filtering.
- `pipeline/hmmer/`: TIdeS translation, profile-HMM construction, and HMMER-based candidate recovery.
- `pipeline/intersect/`: reconciliation of BLAST and HMMER candidate sets.
- `pipeline/inventory_maintainance/`: SRA metadata parsing, inventory maintenance, and dataset summaries.
- `pipeline/phylogeny/`: sequence alignment and phylogenetic preparation scripts.
- `pipeline/plotting/`: figure and table generation scripts.
- `pipeline/analysis/`: exploratory analyses used during candidate validation and isoform pruning.
- `pipeline/tools/`: helper scripts used during file handling and intermediate processing.

## Data availability

Large input datasets are not included in this repository. This includes raw sequencing reads, transcriptome assemblies, local BLAST databases, complete HMMER outputs, BUSCO output folders, and large intermediate files.

Where applicable, public accession identifiers and metadata are reported in the associated study project report and supplementary tables.

## Reproducibility notes

The scripts were written for a project-specific directory structure and may contain paths that need to be adapted before reuse. Example path and parameter files are provided under `config/`.

This repository documents the analysis logic and parameter settings used in the study project. It does not currently provide a fully automated workflow manager such as Snakemake or Nextflow.

## Associated report

This repository supports the study project report:

**Development and validation of a computational workflow for opsin discovery in arthropod transcriptomes**

## Citation

If referring to this repository, please cite the associated study project report and the external tools used in the workflow.
