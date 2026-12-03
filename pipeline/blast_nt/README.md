# BLAST Homology Search Branch

## Overview

This branch identifies high-confidence opsin candidates from Trinity transcriptomes using a reciprocal BLAST strategy.

The workflow combines:
- Local tBLASTn screening
- Manual reciprocal BLAST (NCBI web interface)
- Stringent top-hit and e-value filtering
- Redundancy reduction (CD-HIT)
- Length filtering
- Header standardization

All per-run statistics are appended to a unified tracking table (`blast_stats.csv`), ensuring reproducibility across batches.

---

## Step Descriptions

### 1. `tBlastn_runner.py`

**Purpose:**  
Protein reference opsins are queried against nucleotide transcriptome assemblies using local tBLASTn.

**Input:**  
- Trinity assemblies (`*.fasta`)
- Query protein sequences (opsin references) (`*.fasta`)

**Output:**  
- tBLASTn result files (`*_blast_results.txt`)
- Per-run statistics appended to `blast_stats.csv`

---

### 2. `unique_grep.py`

**Purpose:**  
Extract unique transcript sequences matching BLAST hits.

**Input:**  
- tBLASTn result files (`*_blast_results.txt`)
- Original Trinity transcriptomes (`*.fasta`)

**Output:**  
- Filtered FASTA files per RunID (`*.fasta`)
- Hit statistics appended to `blast_stats.csv`

---

### 3. `split_large_fasta.py`

**Purpose:**  
Prepare FASTA files for manual reciprocal BLAST by splitting files exceeding web upload limits.

**Behavior:**  
- FASTA files ≥ 200 KB are split into ≤ 100 KB chunks.
- Files smaller than threshold are left unchanged.

**Output Structure:**  

    {output_base_dir}/ 
    └── {runid}/
            runid_chunk1.fasta
            runid_chunk2.fasta

---

### 4. Manual Reciprocal BLAST (NCBI Web Interface)

**Purpose:**  
Perform reciprocal nucleotide BLAST against NCBI databases to confirm transcript identity and refine candidate selection. 

**Procedure:**

1. Upload each FASTA (or chunk) to the NCBI BLASTn web interface.
2. Select the "More dissimilar sequences" alignment program.
3. Download results in XML format.
4. Name each XML file: "{runid}_moredissAlignment.xml"

5. Store XML files under: "04_reciprocal_blast/<batch_name>/blast_xml"


If a FASTA was split, multiple XML files may exist per RunID.

---

### 5. `rb_parser_tophit_evalue.py`

**Purpose:**  
Parse reciprocal BLAST XML files and extract high-confidence opsin candidates.

**Filtering Criteria:**

- The best-scoring alignment (first hit in XML record) must be annotated as an opsin.
- E-value ≤ 1e-10.

The script distinguishes:
- All opsin hits
- High-confidence hits
- Top-hit high-confidence hits
- Zero-hit sequences

Only top-hit high-confidence sequences are retained as final candidates.

Statistics are appended to `blast_stats.csv`.


    {base_out_dir}/
    └── {batch_name}/
            runid.fasta
            no_hits/
                runid_no_hit_trncrpts.fasta

---

### 6. `cdhit_est_deduplication.py`

**Purpose:**  
Reduce redundancy among candidate sequences.

**Method:**  
CD-HIT clustering at 95% sequence identity threshold to collapse highly similar transcripts.

**Output:**  
- Deduplicated FASTA per RunID
- Input/output counts appended to `blast_stats.csv`

---

### 7. `filter_sequence_length.py`

**Purpose:**  
Remove sequences below a defined minimum length threshold.

**Output:**  
- Length-filtered FASTA per RunID
- Filtering statistics appended to `blast_stats.csv`

---

### 8. `rename_Blast_headers.py`

**Purpose:**  
Standardize FASTA headers for compatibility with downstream tools (e.g., TIDES, HMMER, IQ-TREE).

Original headers containing: len={NUMBER}

are reformatted to: >TRINITY_ID_len_{NUMBER}_{RUNID}


---



## Final Outputs

For each RunID, the BLAST branch produces:

- Deduplicated, length-filtered opsin candidate FASTA files
- Standardized headers suitable for downstream analysis
- Unified statistics table documenting all filtering steps

These outputs are subsequently integrated with results from the HMMER branch for comparative analysis.

---

pipeline/blast/

Inputs:

        02_tblastn/{batch_name}/
        03_unique_grep/{batch_name}/
        04_split_chunks/{batch_name}/{runid}/

Manual:

    04_reciprocal_blast/{batch_name}/blast_xml/
        runid_moredissAlignment.xml
        runid_chunk1_moredissAlignment.xml
        ...

Outputs:

    04_reciprocal_blast/{batch_name}/
        runid.fasta
        no_hits/
            runid_no_hit_trncrpts.fasta

Unified statistics:

    blast_stats.csv

