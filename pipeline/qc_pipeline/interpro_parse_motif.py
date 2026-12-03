# qc_pipeline/interpro_parse_motif.py

"""
This code was made for :
        interproscan-version="5.75-106.0"
InterProScan 6 has removed the old TMHMM analysis.
    It replaces it with DeepTMHMM and TMbed.


"""
# Add motif validation to the existing parser:
# - Detect NPxxY motif (regex: N P . . Y) and DRY/DRH motif.
# - Find lysines (K) and flag K within 35 aa upstream of NPxxY as K296-like (heuristic).
# - Flag a counterion-like glutamate: E within 40 aa upstream of DRY/DRH (heuristic for E113-like).
# - Keep previous columns and append new motif columns.
#
# Re-run on the same input set, save a new CSV, and display it.

import json
import re
from pathlib import Path
from typing import List, Tuple, Optional, Dict, Any

import pandas as pd
from Bio import SeqIO


# ---------------- Config ---------------- #
input_sets: List[Tuple[str, str, Optional[str]]] = [

#    ("/Users/herculesinbivio/compbio/spider_opsin/query/aa/NCBI_Araneae_opsin_proteins.fas",
#     "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/NCBI_Araneae_opsin_43_aa/iprscan5-R20250907-133101-0984-58370315-p1m.json",
#     "NCBI_Aran_43"
#     ),
#     ("/Users/herculesinbivio/compbio/spider_opsin/query/interpro_selection/Profile_sequences_interpro",
#         "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/profile_sequences_2/iprscan5-R20250924-204107-0537-62791462-p1m.json",
#      "Profile_sequences"
#     ),

    # (
    #     "/Users/herculesinbivio/compbio/spider_opsin/query/aa/spider_opsin_source_x_60_aa.fas",
    #     "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/Spider_opsin_Source_X_60_aa/iprscan5-R20250907-134048-0090-3419473-p1m.json",
    #     "Spider_60"
    # ),
#    (
#        "/Users/herculesinbivio/compbio/spider_opsin/docs/literature/Morehouse_2017/Morehouse_opsin_ungapped.fasta",
#        "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/Morhouse_2017/json/Morehouse_2017_combined.json",
#        "Morehouse_2017"
#    )

    # ("/Users/herculesinbivio/compbio/spider_opsin/14_overlap/blast_only_found.faa",
    #  "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/12_BLASTonly_noHMMERHITs.json",
    #  "Translated_Blast_only")

    # ("/Users/herculesinbivio/compbio/spider_opsin/15_Phylogeny/p1_3/interpro/p1_3_set1.fasta",
    #  "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/final_p1_3/p1_3_set1/p1_3_set1.json",
    #  "p1_3_set1"
    # )

    # ("/Users/herculesinbivio/compbio/spider_opsin/15_Phylogeny/p1_3/interpro/p1_3_set2.fasta",
    #  "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/final_p1_3/p1_3_set2/p1_3_set2.json",
    #  "p1_3_set2"
    #  )

# ("/Users/herculesinbivio/compbio/spider_opsin/15_Phylogeny/p1_3/interpro/p1_3_set3.fasta",
#      "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/final_p1_3/p1_3_set3/p1_3_set3.json",
#      "p1_3_set3"
#      )

# ("/Users/herculesinbivio/compbio/spider_opsin/15_Phylogeny/p1_3/interpro/p1_3_set4.fasta",
#      "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/final_p1_3/p1_3_set4/p1_3_set4.json",
#      "p1_3_set4"
#      )

("/Users/herculesinbivio/compbio/spider_opsin/15_Phylogeny/p1_3/interpro/p1_3_set5.fasta",
     "/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/final_p1_3/p1_3_set5/p1_3_set5.json",
     "p1_3_set5"
     )


]
# ---------------------------------------- #

# Motif regexes
RE_NPxxY = re.compile(r"NP..Y")
RE_DRY = re.compile(r"DR[HY]")  # DRY or DRH


def load_fasta_maps(fasta_file: Path):
    recs = list(SeqIO.parse(str(fasta_file), "fasta"))
    by_header = {rec.id: str(rec.seq) for rec in recs}
    by_seq = {str(rec.seq): rec.id for rec in recs}
    lengths = {rec.id: len(rec.seq) for rec in recs}
    return by_header, by_seq, lengths


def motif_scan(seq: str) -> Dict[str, Any]:
    """Return motif positions and heuristic flags from a protein sequence."""
    # NPxxY positions
    np_hits = [m.start() for m in RE_NPxxY.finditer(seq)]
    dry_hits = [m.start() for m in RE_DRY.finditer(seq)]
    k_positions = [m.start() for m in re.finditer(r"K", seq)]
    e_positions = [m.start() for m in re.finditer(r"E", seq)]

    np_pos = np_hits[0] if np_hits else -1
    dry_pos = dry_hits[0] if dry_hits else -1

    # Heuristic: K296-like if any K within 35 aa upstream of NPxxY
    k_near_np = False
    if np_pos != -1:
        window_start = max(0, np_pos - 35)
        k_near_np = any(window_start <= k < np_pos for k in k_positions)

    # Heuristic: Counterion-like if any E within 40 aa upstream of DRY/DRH
    counterion_like = False
    if dry_pos != -1:
        e_window_start = max(0, dry_pos - 40)
        counterion_like = any(e_window_start <= e < dry_pos for e in e_positions)

    return {
        "Motif_NPxxY": bool(np_hits),
        "Motif_DRYorDRH": bool(dry_hits),
        "K296_like_near_NPxxY": k_near_np,
        "Counterion_like_E_near_DR": counterion_like,
        "NPxxY_pos": np_pos if np_pos != -1 else "",
        "DRY_pos": dry_pos if dry_pos != -1 else ""
    }


def summarize_result(res: Dict[str, Any],
                     by_seq_to_header: Dict[str, str],
                     lengths: Dict[str, int]) -> Dict[str, Any]:
    # Resolve sequence ID
    seq_id = None
    if "xref" in res and res["xref"]:
        x = res["xref"][0]
        seq_id = x.get("id") or x.get("name") or None
    if not seq_id:
        seq_str = res.get("sequence", None)
        if seq_str and seq_str in by_seq_to_header:
            seq_id = by_seq_to_header[seq_str]
    if not seq_id:
        seq_id = res.get("md5", "unknown_md5")

    # Flags and containers
    has_pf00001 = False
    has_ipr000276 = False
    has_IPR050125 = False
    has_IPR001760 = False
    has_IPR027430 = False

    # TM counts and regions
    tm_phobius = 0
    tmhmm_tm = 0
    phobius_cyto = 0
    phobius_noncyto = 0

    # Descriptions
    prints_desc = []
    funfam_descs = []
    cdd_descs = []

    funfam_uv_like = False
    ipr_hits = {}  # code -> description
    sigs = []
    seq_for_motifs = res.get("sequence", "")  # may be present in JSON; fallback later if needed

    # For InterPro_opsin aggregation (type-related)
    interpro_opsin_codes_of_interest = {
        "IPR001760", "IPR050125", "IPR000732", "IPR001391",
        "IPR001521", "IPR000378", "IPR002962", "IPR001735"
    }
    explicit_flag_iprs = {"IPR000276", "IPR050125", "IPR001760", "IPR027430"}

    for m in res.get("matches", []):
        sig = m.get("signature", {})
        lib_rel = sig.get("signatureLibraryRelease", {})
        library = lib_rel.get("library", "")
        accession = sig.get("accession", "") or ""
        description = (sig.get("description") or "")
        entry = sig.get("entry") or {}
        entry_acc = (entry.get("accession") or "")
        entry_desc = (entry.get("description") or "")

        sigs.append(f"{library}:{accession}")

        # PFAM
        #if library == "PFAM" and accession == "PF00001":  # interpro 5 writes PFAM
        if library == "Pfam" and accession == "PF00001":  # interpro 6 writes Pfam, uppercase match correction
            has_pf00001 = True
            if entry_acc == "IPR000276":
                has_ipr000276 = True
                ipr_hits["IPR000276"] = entry_desc or description

        # InterPro entries
        if entry_acc:
            ipr_hits[entry_acc] = entry_desc or description or ipr_hits.get(entry_acc, "")
            if entry_acc == "IPR000276":
                has_ipr000276 = True
            if entry_acc == "IPR050125":
                has_IPR050125 = True
            if entry_acc == "IPR001760":
                has_IPR001760 = True
            if entry_acc == "IPR027430":
                has_IPR027430 = True

        # PHOBIUS regions
        # if library == "PHOBIUS":  # interpro 5 writes PHOBIUS, interpro 6 writes Phobius, uppercase match correction
        if library == "Phobius": # interpro 6 writes Phobius, uppercase match correction
            if accession == "TRANSMEMBRANE":
                tm_phobius += len(m.get("locations", []))
            elif accession == "CYTOPLASMIC_DOMAIN":
                phobius_cyto += len(m.get("locations", []))
            elif accession == "NON_CYTOPLASMIC_DOMAIN":
                phobius_noncyto += len(m.get("locations", []))

        # TMHMM
        if library == "TMHMM" and accession == "TMhelix":
            tmhmm_tm += len(m.get("locations", []))

        # PRINTS descriptions
        if library == "PRINTS":
            text = entry_desc.strip() or description.strip()
            if text:
                prints_desc.append(text)

        # FUNFAM descriptions and UV flag
        if library == "FUNFAM":
            if description:
                funfam_descs.append(description.strip())
            if any(kw in description.lower() for kw in ["ultraviolet", "uv", "violet"]):
                funfam_uv_like = True

        # CDD descriptions
        if library == "CDD":
            text = entry_desc.strip() or description.strip()
            if text:
                cdd_descs.append(text)

    # If JSON lacked the sequence string, try to recover from FASTA maps (by_seq_to_header cannot map back to sequence string)
    # We won't be able to get the raw sequence here, so motif scan would be skipped. To guard, if seq_for_motifs empty,
    # leave motifs as False/empty.
    motif_data = {
        "Motif_NPxxY": False,
        "Motif_DRYorDRH": False,
        "K296_like_near_NPxxY": False,
        "Counterion_like_E_near_DR": False,
        "NPxxY_pos": "",
        "DRY_pos": ""
    }
    if seq_for_motifs:
        motif_data = motif_scan(seq_for_motifs)

    # Inferred opsin type (priority using InterPro hits and FUNFAM UV hint)
    opsin_type = "Unresolved"
    if "IPR001521" in ipr_hits:
        opsin_type = "Blue-sensitive opsin"
    elif "IPR000378" in ipr_hits:
        opsin_type = "Red/Green-sensitive opsin"
    elif "IPR002962" in ipr_hits:
        opsin_type = "Peropsin"
    elif "IPR001735" in ipr_hits:
        opsin_type = "RH1/RH2-like"
    elif "IPR001391" in ipr_hits:
        opsin_type = "Lateral eye opsin"
    elif funfam_uv_like:
        opsin_type = "UV/SWS-like opsin"
    elif has_ipr000276 or has_pf00001:
        opsin_type = "Rhodopsin-family opsin"

    length_aa = lengths.get(seq_id, None)
    tm_any = max(tm_phobius, tmhmm_tm)
    plausible_len = (length_aa is not None and 250 <= length_aa <= 480)
    full_length_like = bool((has_ipr000276 or has_pf00001) and tm_any >= 6 and plausible_len)

    # Build InterPro_opsin list (exclude explicit flags)
    opsin_codes = sorted([c for c in ipr_hits.keys()
                          if c in interpro_opsin_codes_of_interest and c not in explicit_flag_iprs])
    interpro_opsin = ";".join(opsin_codes)

    # Descriptions aligned with InterPro_opsin
    interpro_descs = [ipr_hits.get(c, "") for c in opsin_codes]
    # de-duplicate while preserving order
    seen = set()
    interpro_descs_unique = []
    for d in interpro_descs:
        if d and d not in seen:
            seen.add(d)
            interpro_descs_unique.append(d)
    interpro_description = ";".join(interpro_descs_unique)

    # Retinal binding & N-terminal domain (codes)
    retinal_binding = ";".join([c for c in ["IPR027430", "IPR018229"] if c in ipr_hits])
    n_terminal = ";".join([c for c in ["IPR019477", "IPR037114"] if c in ipr_hits])

    row = {
        "SeqID": seq_id,
        "Length_aa": length_aa,
        "PF00001": has_pf00001,
        "IPR000276": has_ipr000276,
        "IPR050125" : has_IPR050125,
        "IPR001760": has_IPR001760,
        "IPR027430": has_IPR027430,
        "TM_Phobius": tm_phobius,
        "TM_TMHMM": tmhmm_tm,
        "TM_any": tm_any,
        "Phobius_Cytoplasmic_regions": phobius_cyto,
        "Phobius_NonCytoplasmic_regions": phobius_noncyto,
        "InterPro_opsin": interpro_opsin,
        "InterPro_description": interpro_description,
        "Retinal_binding": retinal_binding,
        "N_terminal_domain": n_terminal,
        "PRINTS_description": ";".join(sorted(set(prints_desc))),
        "FunFam_descriptions": ";".join(sorted(set(funfam_descs))),
        "CDD_description": ";".join(sorted(set(cdd_descs))),
        "Opsin_type_inferred": opsin_type,
        "Full_length_like": full_length_like,
        #"All_signatures": ";".join(sorted(sigs)),
        # Motifs
        **motif_data
    }
    return row


def process_set(fasta: Path, ipr_json: Path, label: Optional[str]) -> pd.DataFrame:
    by_header, by_seq, lengths = load_fasta_maps(fasta)
    with ipr_json.open("r") as f:
        ipr = json.load(f)
    results = ipr.get("results") or ipr.get("Results") or []

    rows = [summarize_result(r, by_seq, lengths) for r in results]
    df = pd.DataFrame(rows)

    # Ensure all FASTA sequences appear
    present = set(df["SeqID"].dropna().tolist()) if not df.empty else set()
    missing_ids = [hid for hid in by_header.keys() if hid not in present]
    if missing_ids:
        add = []
        for hid in missing_ids:
            add.append({
                "SeqID": hid,
                "Length_aa": lengths.get(hid, None),
                "PF00001": False,
                "IPR000276": False,
                "IPR050125": False,
                "IPR001760": False,
                "IPR027430": False,
                "TM_Phobius": 0,
                "TM_TMHMM": 0,
                "TM_any": 0,
                "Phobius_Cytoplasmic_regions": 0,
                "Phobius_NonCytoplasmic_regions": 0,
                "InterPro_opsin": "",
                "InterPro_description": "",
                "Retinal_binding": "",
                "N_terminal_domain": "",
                "PRINTS_description": "",
                "FunFam_descriptions": "",
                "CDD_description": "",
                "Opsin_type_inferred": "No InterPro hit",
                "Full_length_like": False,
                #"All_signatures": "",
                "Motif_NPxxY": False,
                "Motif_DRYorDRH": False,
                "K296_like_near_NPxxY": False,
                "Counterion_like_E_near_DR": False,
                "NPxxY_pos": "",
                "DRY_pos": ""
            })
        df = pd.concat([df, pd.DataFrame(add)], ignore_index=True)

    if label:
        df.insert(0, "Source_Set", label)
    return df


# Run
frames = []
for fasta, jpath, label in input_sets:
    fasta_p = Path(fasta)
    json_p = Path(jpath)
    assert fasta_p.exists(), f"FASTA not found: {fasta_p}"
    assert json_p.exists(), f"InterProScan JSON not found: {json_p}"
    frames.append(process_set(fasta_p, json_p, label))

combined = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

combined["SeqID_desc"] = combined["SeqID"]

order_cols = [
    "Source_Set", "SeqID", "Length_aa",
    "PF00001", "IPR000276", "IPR001760",
    "TM_Phobius", "TM_TMHMM", "TM_any",
    "Phobius_Cytoplasmic_regions", "Phobius_NonCytoplasmic_regions", "IPR050125",
    "InterPro_opsin", "InterPro_description",
    "Retinal_binding", "N_terminal_domain","SeqID_desc",
     "FunFam_descriptions", "CDD_description",
    "Opsin_type_inferred", "Full_length_like", "IPR027430",
    #"All_signatures",
    "Motif_NPxxY", "Motif_DRYorDRH", "K296_like_near_NPxxY", "Counterion_like_E_near_DR",
    "NPxxY_pos", "DRY_pos", "PRINTS_description",
]
order_cols = [c for c in order_cols if c in combined.columns]
combined = combined[order_cols].sort_values(
    ["Source_Set" if "Source_Set" in combined.columns else "SeqID",
     "Full_length_like", "TM_any", "Length_aa"],
    ascending=[True, False, False, False]
)

#out_csv = Path("/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/summaries/interpro_BLASTonly_summary2.csv")
out_csv = Path("/Users/herculesinbivio/compbio/spider_opsin/10_interproscan/summaries/interpro_p1_3_set5.csv")
combined.to_csv(out_csv, index=False)
