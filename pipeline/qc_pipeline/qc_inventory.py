# scripts/qc_inventory.py

import os
import re
import json
import glob
import pandas as pd


# ==== Configuration =======
root = "/Users/herculesinbivio/compbio/spider_opsin/08_qc_assembly"
base_runid_dir = "/Users/herculesinbivio/compbio/spider_opsin/04_tophit_evalue_minus10_rb"
araneae_busco = os.path.join(root, "araneae_odb12_json")  # expects batch_1/, batch_2/, batch_3/
arthropod_busco = os.path.join(root, "arthropod_odb12_json")  # expects batch_1/, batch_2/, batch_3/
trinity_stats = os.path.join(root, "trinity_stats")  # expects batch_1/, batch_2/, batch_3/


#Global QC Dictionary keyed by (RUNID, Batch)
qc_runid_batch = {}

qc_columns = {
    # identifiers
    # "RunID", "Batch" are set per record
    # Trinity
    "Trinity_genes": None,
    "Trinity_isoforms": None,
    "GC": None,
    "N50": None,
    "Total_assembled_bases": None,
    # BUSCO (Araneae)
    "Araneae_Complete": None,
    "Araneae_Single": None,
    "Araneae_Duplicated": None,
    "Araneae_Fragmented": None,
    "Araneae_Missing": None,
    # BUSCO (Arthropod)
    "Arthropod_Complete": None,
    "Arthropod_Single": None,
    "Arthropod_Duplicated": None,
    "Arthropod_Fragmented": None,
    "Arthropod_Missing": None,
}

# +++ Helper Functions +++
def batch_to_number(batch_name):
    """
    'batch_1' -> 1, 'batch_2' -> 2, '3' -> 3.
    Falls back to None if it can't parse.
    """
    s = str(batch_name)
    if "_" in s:
        last = s.split("_")[-1]
    else:
        last = s
    return int(last) if last.isdigit() else None

def extract_runid_from_filename(qc_file):
    """
        Extract SRR/DRR/ERR from a filename (or path), stripping any trailing '.fasta'
        so Trinity and BUSCO keys match exactly.
        """
    basename = os.path.splitext(os.path.basename(qc_file))[0]  # strip .json (or last ext)
    for part in basename.split("_"):
        if part.startswith(("SRR", "DRR", "ERR")):
            return part.split(".")[0]  # <- drops '.fasta' if present
    return None

def ensure_record(run_id, batch_number):
    key = (run_id, batch_number)
    if key not in qc_runid_batch:
        record = {"run": run_id, "Batch": batch_number}
        record.update(qc_columns)
        qc_runid_batch[key] = record
    return qc_runid_batch[key]

def get_batch_runids(batch_name, run_id= None):
    """
    This function seeds the one global dict. qc_runid_batch once per batch with (RunID, Batch number)
    keys from the Assembly fasta file names,

    Returns: the run_id list you can reuse to filter Trinity + BUSCO.
    """


    batch_dir = os.path.join(base_runid_dir, batch_name)
    batch_num = batch_to_number(batch_name)
    run_ids = []

    # === Identify RunIDs to process ===
    if run_id:
        run_ids = [run_id]
    else:
        for f in os.listdir(batch_dir):
            if not f.endswith(".fasta"):
                continue
            base = os.path.splitext(f)[0]
            parts = base.split("_")
            current_run = next((p for p in parts if p.startswith(("SRR", "DRR", "ERR"))), None)
            if current_run:
                run_ids.append(current_run)

    #Ensure that run_ids are unique and create base records for qc_inventory once
    run_ids = sorted(set(run_ids))
    for run_id in run_ids:
        ensure_record(run_id, batch_num)
    return run_ids

def parse_trinity_basic_stat_log(batch_name, run_id = None):
    """ Extract the following information per run_id from TrinityStats.pl output.
        Read *_basic_stat.log under trinity_stats/<batch_name>/ and update qc_runid_batch.

        -# of Trinity genes
        -# of isoforms
        -GC percentage
        -N50
        -Total Bases
        --- Add if any other info you want from basic stats log file ---

        Return: add basic Trinity stats to the global RunID_batchnum-wise keyed dictionary
    """
    input_dir = os.path.join(trinity_stats, batch_name)


    #Get all .txt files in the directory
    batch_number = batch_to_number(batch_name)
    log_files = [t for t in os.listdir(input_dir) if t.endswith("_basic_stat.log")]

    for log_file in log_files:
        current_run = extract_runid_from_filename(log_file)
        if not current_run:
            print (f"⚠ No RunID in {log_file}, skipping")
            continue
        if run_id and current_run != run_id:
            continue

        log_path= os.path.join(input_dir, log_file)
        with open(log_path, "r", encoding="utf-8", errors="ignore") as f:
            text = f.read()


        basic_trinity_stats = ensure_record(current_run, batch_number)

        m = re.search(r"Total trinity 'genes'\s*:\s*(\d+)", text)
        if m: basic_trinity_stats["Trinity_genes"] = int(m.group(1))

        m = re.search(r"Total trinity transcripts\s*:\s*(\d+)", text)
        if m: basic_trinity_stats["Trinity_isoforms"] = int(m.group(1))

        m = re.search(r"Percent GC\s*:\s*([\d.]+)", text)
        if m: basic_trinity_stats["GC"] = float(m.group(1))

        # Prefer the N50 from the "ALL transcript contigs" block, fallback to any N50
        m = re.search(r"Stats based on ALL transcript contigs:.*?Contig N50\s*:\s*(\d+)", text, re.S)
        if not m:
            m = re.search(r"Contig N50\s*:\s*(\d+)", text)
        if m: basic_trinity_stats["N50"] = int(m.group(1))

        m = re.search(r"Stats based on ALL transcript contigs:.*?Total assembled bases\s*:\s*(\d+)", text, re.S)
        if not m:
            m = re.search(r"Total assembled bases\s*:\s*(\d+)", text)
        if m: basic_trinity_stats["Total_assembled_bases"] = int(m.group(1))

def busco_percentages(results_dictionary):
    """
    Normalize BUSCO v6 numbers to:
      complete, single, duplicated, fragmented, missing.

    Accepts compact keys (C/S/D/F/M), *_percent / *_percentage,
    and plain-word keys like 'Complete percentage', 'Single copy percentage',
    'Multi copy percentage', etc.
    """
    if results_dictionary is None:
        results_dictionary = {}

    # lowercase + underscores so 'Complete percentage' -> 'complete_percentage'
    normalized = {
        str(k).strip().lower().replace(" ", "_"): v
        for k, v in results_dictionary.items()
    }

    def pick(*keys):
        for k in keys:
            if k in normalized:
                return normalized[k]
        return None

    return {
        "complete":   pick("complete", "c", "complete_percent", "complete_percentage"),
        "single":     pick("single", "single_copy", "s", "single_copy_percent", "single_copy_percentage"),
        "duplicated": pick("duplicated", "multi_copy", "d", "duplicated_percent", "multi_copy_percent", "multi_copy_percentage"),
        "fragmented": pick("fragmented", "f", "fragmented_percent", "fragmented_percentage"),
        "missing":    pick("missing", "m", "missing_percent", "missing_percentage"),
    }

def lineage_to_prefix(lineage_name):
    """
    Map BUSCO lineage_dataset.name to our column prefix.
    araneae_odb12  -> 'Araneae'
    arthropoda_odb10/12 -> 'Arthropod'
    Fallback: first token title-cased.
    """
    ln = (lineage_name or "").lower()
    if "araneae" in ln:
        return "Araneae"
    if "arthropod" in ln or "arthropoda" in ln:
        return "Arthropod"
    return (ln.split("_")[0] or "Busco").title()

def parse_busco_json(db_name, batch_name, run_id = None):
    """
    Parse BUSCO JSONs under the given DB + batch folder and update qc_runid_batch.
     - RunID is extracted from the JSON filename ONLY
     - DB prefix comes from data['lineage_dataset']['name'].
     - Writes fields into qc_runid_batch[(RunID, BatchNumber)].

    :return:
    """

    # choose DB root by name
    db_lower = db_name.lower()
    if "aran" in db_lower:
        db_root = araneae_busco
    elif "arth" in db_lower:
        db_root = arthropod_busco
    else:
        db_root = os.path.join(root, db_name)  # fallback

    input_dir = os.path.join(db_root, batch_name)
    batch_number = batch_to_number(batch_name)

    for dirpath, _, filenames in os.walk(input_dir):
        for filename in filenames:
            if not filename.endswith(".json"):
                continue

            # --- RunID strictly from filename ---
            current_run = extract_runid_from_filename(filename)
            if not current_run:
                continue
            if run_id and current_run != run_id:
                continue

            json_path = os.path.join(dirpath, filename)
            try:
                with open(json_path, "r", encoding="utf-8") as f:
                    data = json.load(f)
            except Exception as e:
                print(f"⚠ Failed to read {json_path}: {e}")
                continue

            # --- DB prefix from lineage_dataset.name ---
            lineage_obj = data.get("lineage_dataset") or {}
            prefix = lineage_to_prefix(lineage_obj.get("name"))

            # --- Percentages (BUSCO 'results') ---
            results = data.get("results") or data.get("summary") or data
            percentage = busco_percentages(results)  # uses your PEP8 normalizer

            # --- Update the ONE global record ---
            record = ensure_record(current_run, batch_number)
            record[f"{prefix}_Complete"] = percentage["complete"]
            record[f"{prefix}_Single"] = percentage["single"]
            record[f"{prefix}_Duplicated"] = percentage["duplicated"]
            record[f"{prefix}_Fragmented"] = percentage["fragmented"]
            record[f"{prefix}_Missing"] = percentage["missing"]

# === Dict -> DataFrame ===
def qc_dict_to_df(batch_name=None):
    if not qc_runid_batch:
        return pd.DataFrame(columns=["run", "Batch"] + list(qc_columns.keys()))
    rows = list(qc_runid_batch.values())
    if batch_name is not None:
        bn = batch_to_number(batch_name)
        rows = [r for r in rows if r.get("Batch") == bn]
    df = pd.DataFrame(rows)
    preferred = ["run", "Batch"] + list(qc_columns.keys())
    cols = [c for c in preferred if c in df.columns] + [c for c in df.columns if c not in preferred]
    return df[cols].sort_values(["Batch","run"], na_position="last").reset_index(drop=True)

# === One batch ===
def build_qc_inventory_for_batch(batch_name, run_id=None):
    #Seed records from FASTAs (and get the run list)
    _ = get_batch_runids(batch_name, run_id=run_id)

    #Fill Trinity + BUSCO (BUSCO v6; RunID from filename; DB from lineage_dataset.name)
    parse_trinity_basic_stat_log(batch_name, run_id=run_id)
    parse_busco_json("araneae",  batch_name, run_id=run_id)
    parse_busco_json("arthropod", batch_name, run_id=run_id)

    # 3) DataFrame for this batch
    return qc_dict_to_df(batch_name)

# === All batches (NO taxonomy) ===
def build_qc_inventory_all_batches(batches, out_csv=None, taxonomy_csv=None):
    qc_runid_batch.clear()  # clean slate

    frames = []
    for b in batches:
        frames.append(build_qc_inventory_for_batch(b))
    qc = pd.concat(frames, ignore_index=True) if frames else qc_dict_to_df()



    # optional taxonomy merge (last step)
    if taxonomy_csv and os.path.isfile(taxonomy_csv):
        meta = pd.read_csv(taxonomy_csv)
        if "run" not in meta.columns and "run" in meta.columns:
            meta = meta.rename(columns={"run": "run"})
        # keep common useful columns if present
        keep = [c for c in ["run", "raw_reads", "order",  "color_code", "MTG_label", "Major_Tax_Group", "family","genus","species", "tissue_norm"] if c in meta.columns]
        if "run" not in keep:
            keep = ["run"]
        qc = qc.merge(meta[keep].drop_duplicates(), on="run", how="left")

    if out_csv:
        qc.to_csv(out_csv, index=False)
        print("Wrote:", out_csv)
    return qc

# ---- example usage ----
qc_runid_batch.clear()
batches = ["batch_1", "batch_2", "batch_3"]

taxonomy_csv = "/Users/herculesinbivio/compbio/spider_opsin/metadata/df_master_20102025_MTG.csv"  # or None
out_csv = os.path.join(root, "qc_inventory_MTG.csv")
df = build_qc_inventory_all_batches(batches, out_csv=out_csv, taxonomy_csv = taxonomy_csv)
print(df[df["run"].str.contains(r"\.fasta", na=False)].shape)
# print(df.head())


