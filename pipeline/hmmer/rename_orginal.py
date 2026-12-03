# /path/to/spider_opsin/tool/rename_original.py
import os, re, csv, glob, sys, pathlib

# INPUTS â€“ adjust these:
MAPPING_DIRS = [
    "/path/to/spider_opsin/11_TIdes_translated/maps"

]  # dir(s) containing *.tsv with columns: Updated-Name\tOriginal-Name
PROTEOME_DIRS = [
    "/path/to/spider_opsin/11_TIdes_translated/AA",

]
OUT_DIR = "/path/to/spider_opsin/11_TIdes_translated/AA_renamed"
os.makedirs(OUT_DIR, exist_ok=True)

FA_EXT = (".faa", ".fa", ".fasta")

# --- regex helpers ---
RE_LEN_ORIG = re.compile(r"len=(\d+)")
RE_LEN_UPD  = re.compile(r"_Len_(\d+)", re.IGNORECASE)
RE_PORF     = re.compile(r"\.pORF\d+$")            # strip .pORF# from the ID token
RE_COORDS   = re.compile(r"\(([\+\-])\)")          # extract strand sign
RE_TRINITY  = re.compile(r"^(TRINITY\S+)")         # first token of Original-Name
RE_TRAILPUNC = re.compile(r"[,\s]+$")

def load_name_map():
    """Return dict: updated_key -> (trinity_id, length_str)"""
    name_map = {}
    for d in MAPPING_DIRS:
        for tsv in glob.glob(os.path.join(d, "*.tsv")):
            with open(tsv, "r", newline="") as fh:
                reader = csv.reader(fh, delimiter="\t")
                header = next(reader, None)
                # tolerate files with/without header
                for row in reader if header else csv.reader(open(tsv), delimiter="\t"):
                    if not row or len(row) < 2:
                        continue
                    updated = row[0].strip()
                    original = row[1].strip()
                    # Normalize updated key (no .pORF part)
                    updated_key = RE_PORF.sub("", updated.split()[0])
                    # TRINITY ID from Original-Name (first token)
                    m_tid = RE_TRINITY.search(original)
                    if not m_tid:
                        continue
                    trinity_id = m_tid.group(1)
                    # length: prefer Original-Name's len=XXXX; fallback to Updated-Name's _Len_XXXX
                    m_len = RE_LEN_ORIG.search(original)
                    if m_len:
                        length = m_len.group(1)
                    else:
                        m_len2 = RE_LEN_UPD.search(updated_key)
                        length = m_len2.group(1) if m_len2 else None
                    if not length:
                        continue
                    name_map[updated_key] = (trinity_id, length)
    return name_map

def make_new_header(raw_header, name_map):
    """
    raw_header is the full FASTA header line WITHOUT leading '>'.
    We build: TRINITY..._len_<LEN>_<RUNID>_{plus|minus}
    """
    # Strip trailing punctuation (commas etc.)
    raw_header = RE_TRAILPUNC.sub("", raw_header.strip())
    # ID token is the first whitespace-separated token; remove .pORF suffix if present
    token = raw_header.split()[0]
    updated_key = RE_PORF.sub("", token)
    # RUNID is everything before the first '|'
    runid = updated_key.split("|", 1)[0]
    # Strand from "(+)" or "(-)" anywhere in the line; default to "plus" if not found
    strand = "plus"
    m_strand = RE_COORDS.search(raw_header)
    if m_strand:
        strand = "plus" if m_strand.group(1) == "+" else "minus"
    # Lookup TRINITY id and length from mapping
    if updated_key in name_map:
        trinity_id, length = name_map[updated_key]
    else:
        # fallback: build something sane without TRINITY (should be rare if TSV complete)
        # try to pull length from Updated-Name like _Len_####, else unknown
        m_len2 = RE_LEN_UPD.search(updated_key)
        length = m_len2.group(1) if m_len2 else "NA"
        # build a normalized token (no pipes)
        trinity_id = updated_key.replace("|", "_")
    # Compose final header (no pipes)
    new_header = f"{trinity_id}_len_{length}_{runid}_{strand}"
    return new_header

def rename_fasta(in_fa, out_fa, name_map):
    os.makedirs(os.path.dirname(out_fa), exist_ok=True)
    n, mapped, missing = 0, 0, 0
    seen_headers = set()
    with open(in_fa, "r") as fin, open(out_fa, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                n += 1
                raw = line[1:].strip()
                new = make_new_header(raw, name_map)
                # Count mapping hits (only if we actually had a TRINITY mapping)
                if new.startswith("TRINITY"):
                    mapped += 1
                else:
                    missing += 1
                # Avoid accidental duplicates (shouldnâ€™t happen with TIdeS single-best-ORF, but just in case)
                if new in seen_headers:
                    i = 2
                    while f"{new}_dup{i}" in seen_headers:
                        i += 1
                    new = f"{new}_dup{i}"
                seen_headers.add(new)
                fout.write(f">{new}\n")
            else:
                fout.write(line)
    return n, mapped, missing

def main():
    name_map = load_name_map()
    if not name_map:
        print("ERROR: No mappings loaded. Check MAPPING_DIRS and TSV format.", file=sys.stderr)
        sys.exit(1)
    print(f"[i] Loaded {len(name_map)} name mappings")

    total_n = total_mapped = total_missing = 0
    for d in PROTEOME_DIRS:
        for ext in FA_EXT:
            for fa in glob.glob(os.path.join(d, f"*{ext}")):
                stem = pathlib.Path(fa).stem
                out = os.path.join(OUT_DIR, f"{stem}.renamed.faa")
                n, mapped, missing = rename_fasta(fa, out, name_map)
                total_n += n; total_mapped += mapped; total_missing += missing
                print(f"[âœ“] {stem}: wrote {out} (seqs={n}, mapped={mapped}, unmapped={missing})")
    print(f"\n[i] TOTAL: seqs={total_n}, mapped={total_mapped}, unmapped={total_missing}")
    if total_missing > 0:
        print("[!] Some headers could not be mapped to TRINITY IDs; fallback names were used.", file=sys.stderr)

if __name__ == "__main__":
    main()