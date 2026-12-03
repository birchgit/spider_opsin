import pandas as pd
import os

# Load metadata
file_path = "/metadata/old_dfs/df_essential_metadata_4.1_24042025.csv"
df = pd.read_csv(file_path)

# Standardize existing column names to match pipeline stage format
df.rename(columns={
    "fastq": "00_fastq",
    "assembled": "01_assembled",
    "Blasted": "02_tBlastn",
}, inplace=True)

# Add project tracking columns
df["00_fastq"] = False
df["01_assembled"] = False
df["02_tBlastn"] = False
df["03_unique_grep"] = False
df["04_reciprocal"] = False
df["05_deduplicated"] = False
df["06_msa"] = False
df["07_phylogeny"] = False
df["08_qc"] = False

# Batch 1: Web-assembled transcriptomes
web_assembled_dir = "/path/to/spider_opsin/01_assembled/batch_1"
web_sra_ids = {os.path.splitext(f)[0] for f in os.listdir(web_assembled_dir) if f.endswith(".fasta")}
df.loc[df['run'].isin(web_sra_ids), ['01_assembled', '02_tBlastn','03_unique_grep', '04_reciprocal']] = True

# Batch 2: Manually curated cephalothorax-rich list
cephalo_run = [
    'SRR1024075', 'SRR6028673', 'SRR6028672', 'SRR6028671', 'SRR3144072', 'SRR10321106',
    'SRR10321103', 'SRR3543374', 'SRR21492454', 'SRR21315190', 'SRR12959054', 'SRR12959055',
    'SRR3144073', 'SRR3144088', 'SRR3144089', 'SRR3144091', 'SRR6425923', 'SRR8512125',
    'SRR3144092', 'SRR12968644', 'SRR3144094', 'SRR3144095', 'SRR27783280', 'SRR6381089',
    'SRR6425924', 'SRR3144074', 'SRR3144075', 'SRR17250291', 'SRR3144076', 'SRR3144078',
    'SRR16156603', 'SRR8755629', 'SRR1833279', 'SRR25534125', 'SRR25534131', 'SRR3144083',
    'SRR8512124', 'SRR15558030', 'SRR6425929', 'SRR6425928', 'SRR19626862', 'SRR6425910',
    'SRR6943116', 'SRR8512114', 'SRR32027828', 'ERR14379120'
]
df.loc[df['run'].isin(cephalo_run), ['00_fastq','01_assembled', '02_tBlastn','03_unique_grep', '04_reciprocal']] = True

#BATCH N

#BATCH N + 1

# Preferred tissue filtering
filtered_priority = [
    'cephalothorax', 'head', 'prosoma', 'whole body', 'whole organism', 'body',
    'whole animal', 'brain', 'whole spider', 'whole individual']

df_preferred_tissue = df[df['tissue_info'].str.contains('|'.join(filtered_priority), na=False)].copy()

## I want df_filtered = preferred_tissues + all assembled == True entries, regardless of tissue
# Ensure all assembled samples are included
assembled_df = df[df['01_assembled'] == True].copy()
df_filtered = pd.concat([df_preferred_tissue, assembled_df]).drop_duplicates(subset='run').reset_index(drop=True)

# Track family presence
assembled_families = set(df_filtered[df_filtered['01_assembled'] == True]['family'].dropna().unique())
filtered_families = set(df_filtered['family'].dropna().unique())
all_families = set(df['family'].dropna().unique())

discarded_families = sorted(list(all_families - filtered_families))
unassembled_families = sorted(list(filtered_families - assembled_families))

# Check that all assembled runs were retained in df_filtered
assembled_runs_all = set(df[df['01_assembled'] == True]['run'])
filtered_runs = set(df_filtered['run'])
missing_assembled_runs = assembled_runs_all - filtered_runs
print(f"Assembled 'run' IDs excluded from df_filtered: {len(missing_assembled_runs)}")
print(missing_assembled_runs)

# Export df_filtered
output_path = "/metadata/old_dfs/df_filtered_4.1_14072025.csv"
df_filtered.to_csv(output_path, index=False)
