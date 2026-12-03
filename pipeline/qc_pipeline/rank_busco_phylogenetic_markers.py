#!/usr/bin/env python3
"""Rank Araneae odb12 BUSCOs for a spider species-tree marker set.

The master dataset CSV is authoritative: only its RunIDs are analyzed. Batch 4
and non-Araneae BUSCO results are excluded. This screening identifies BUSCOs
worth extracting and aligning; it does not perform final alignment/gene-tree QC.
"""

from __future__ import annotations

import csv
import io
import re
import sys
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Iterable, Iterator, TextIO


# =============================================================================
# CONFIGURATION — edit here; this script takes no command-line arguments
# =============================================================================

# Either the exported ZIP or an extracted BUSCO-results directory.
BUSCO_INPUT_PATH = Path(
    #r"F:\spider_opsin\busco_full_tables_export.zip"
    r"/Users/herculesinbivio/compbio/spider_opsin/08_qc_assembly/busco_full_tables_export.zip"
)

# Full spider dataset. Every unique RunID in this table is required.
MASTER_DATASET_PATH = Path(
    #r"F:\spider_opsin\df_master_20102025_MTG_finalopsin_UPDATED.csv"
    r"/Users/herculesinbivio/compbio/spider_opsin/16_plot_figures/table_csv/final_opsin_version/df_master_20102025_MTG_finalopsin_UPDATED.csv"
)
MASTER_RUN_COLUMN = "run"

OUTPUT_DIR = Path(
    r"/Users/herculesinbivio/compbio/spider_opsin/18_sequence_analysis/species_tree/01_busco_marker_screen"
)

TARGET_LINEAGE = "araneae_odb12"
RUN_ID_REGEX = r"(?:SRR|ERR|DRR)\d+"

# Batch 4 contains assemblies excluded from the final dataset.
EXCLUDED_PATH_PATTERNS = (
    "BUSCO_batch4_araneae_odb12",
)

# If the same master RunID still occurs in multiple retained locations, select
# by the established dataset source order—not by whichever BUSCO score is best.
# This retains the final Trinity versions over the older batch-1 versions.
# An unresolved tie at the best priority is a hard error.
DUPLICATE_TABLE_SOURCE_PRIORITY = (
    "BUSCO_batch2_araneae_odb12",
    "BUSCO_batch3_araneae_odb12",
    "aran_missing/BUSCO_in",
    "BUSCO_batch1_araneae_odb12",
)

# Screening tiers:
# complete occupancy = (Complete single-copy + Duplicated) / master RunIDs
# duplicate share = Duplicated / (Complete single-copy + Duplicated)
# Duplicated hits require isoform/paralog resolution after sequence extraction.
CANDIDATE_TIERS = (
    ("strict_ready", 0.90, 0.20),
    ("workable", 0.80, 0.25),
    ("exploratory", 0.70, 0.30),
)


STATUS_ORDER = {"Missing": 0, "Fragmented": 1, "Complete": 2, "Duplicated": 3}
EXPECTED_STATUSES = set(STATUS_ORDER)


@dataclass(frozen=True)
class BuscoTable:
    source_path: str
    run_id: str
    lineage: str
    expected_buscos: int | None
    statuses: dict[str, str]

    @property
    def counts(self) -> Counter[str]:
        return Counter(self.statuses.values())


def normalize_path(value: str) -> str:
    return str(PurePosixPath(value.replace("\\", "/")))


def write_csv(path: Path, fields: Iterable[str], rows: Iterable[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fields), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_master_runids() -> list[str]:
    with MASTER_DATASET_PATH.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or MASTER_RUN_COLUMN not in reader.fieldnames:
            raise ValueError(
                f"Master dataset lacks column {MASTER_RUN_COLUMN!r}: {MASTER_DATASET_PATH}"
            )
        rows = list(reader)

    blank_rows = [row for row in rows if not str(row[MASTER_RUN_COLUMN]).strip()]
    if blank_rows:
        raise ValueError(f"Master dataset contains {len(blank_rows)} blank RunIDs")

    counts = Counter(str(row[MASTER_RUN_COLUMN]).strip().upper() for row in rows)
    runids = sorted(counts)
    if not runids:
        raise ValueError("Master dataset contains no RunIDs")
    return runids


def iter_full_tables() -> Iterator[tuple[str, TextIO]]:
    if BUSCO_INPUT_PATH.is_file() and zipfile.is_zipfile(BUSCO_INPUT_PATH):
        with zipfile.ZipFile(BUSCO_INPUT_PATH) as archive:
            members = sorted(
                (
                    item for item in archive.infolist()
                    if not item.is_dir()
                    and normalize_path(item.filename).lower().endswith("full_table.tsv")
                ),
                key=lambda item: normalize_path(item.filename),
            )
            for item in members:
                source = normalize_path(item.filename)
                text = archive.read(item).decode("utf-8-sig", errors="replace")
                yield source, io.StringIO(text)
        return

    if BUSCO_INPUT_PATH.is_dir():
        for path in sorted(BUSCO_INPUT_PATH.rglob("full_table.tsv")):
            with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
                yield normalize_path(str(path)), handle
        return

    raise FileNotFoundError(
        f"BUSCO_INPUT_PATH is neither a ZIP nor a directory: {BUSCO_INPUT_PATH}"
    )


def parse_header(comments: list[str]) -> tuple[str, int | None]:
    lineage = "unknown"
    expected = None
    lineage_pattern = re.compile(r"lineage dataset is:\s*([^\s(]+)", re.IGNORECASE)
    count_pattern = re.compile(r"number of BUSCOs:\s*(\d+)", re.IGNORECASE)
    for line in comments:
        match = lineage_pattern.search(line)
        if match:
            lineage = match.group(1).lower()
        match = count_pattern.search(line)
        if match:
            expected = int(match.group(1))
    return lineage, expected


def parse_table(source: str, handle: TextIO, run_pattern: re.Pattern[str]) -> BuscoTable:
    run_matches = run_pattern.findall(source)
    if not run_matches:
        raise ValueError(f"No RunID found in path: {source}")

    comments: list[str] = []
    data: list[str] = []
    for raw_line in handle:
        line = raw_line.rstrip("\r\n")
        if not line:
            continue
        (comments if line.startswith("#") else data).append(line)

    lineage, expected = parse_header(comments)
    statuses: dict[str, str] = {}
    for row_number, line in enumerate(data, start=1):
        fields = line.split("\t")
        if len(fields) < 2:
            raise ValueError(f"Malformed row {row_number} in {source}")
        busco_id, status = fields[0].strip(), fields[1].strip()
        if status not in EXPECTED_STATUSES:
            raise ValueError(f"Unexpected BUSCO status {status!r} in {source}")
        previous = statuses.get(busco_id)
        if previous is None or STATUS_ORDER[status] > STATUS_ORDER[previous]:
            statuses[busco_id] = status

    if expected is not None and len(statuses) != expected:
        raise ValueError(
            f"{source}: found {len(statuses)} unique BUSCO IDs; expected {expected}"
        )

    return BuscoTable(
        source_path=source,
        run_id=run_matches[-1].upper(),
        lineage=lineage,
        expected_buscos=expected,
        statuses=statuses,
    )


def source_priority(source: str) -> int:
    normalized = normalize_path(source).lower()
    for index, pattern in enumerate(DUPLICATE_TABLE_SOURCE_PRIORITY):
        if normalize_path(pattern).lower() in normalized:
            return index
    return len(DUPLICATE_TABLE_SOURCE_PRIORITY)


def select_master_tables(
    tables: list[BuscoTable], master_runids: list[str]
) -> tuple[dict[str, BuscoTable], list[dict], dict[str, int]]:
    master_set = set(master_runids)
    grouped: dict[str, list[BuscoTable]] = defaultdict(list)
    exclusions = Counter()

    for table in tables:
        if table.lineage != TARGET_LINEAGE.lower():
            exclusions["wrong_lineage"] += 1
            continue
        if any(pattern.lower() in table.source_path.lower() for pattern in EXCLUDED_PATH_PATTERNS):
            exclusions["excluded_batch"] += 1
            continue
        if table.run_id not in master_set:
            exclusions["not_in_master"] += 1
            continue
        grouped[table.run_id].append(table)

    missing = sorted(master_set - set(grouped))
    if missing:
        raise RuntimeError(
            f"{len(missing)} master RunIDs lack an eligible {TARGET_LINEAGE} table: "
            + ", ".join(missing)
        )

    selected: dict[str, BuscoTable] = {}
    audit: list[dict] = []
    unresolved: list[str] = []
    for run_id in master_runids:
        candidates = grouped[run_id]
        best_priority = min(source_priority(table.source_path) for table in candidates)
        best = [table for table in candidates if source_priority(table.source_path) == best_priority]
        chosen = best[0] if len(best) == 1 else None
        if chosen is None:
            unresolved.append(run_id)
        else:
            selected[run_id] = chosen

        for table in candidates:
            counts = table.counts
            audit.append({
                "run_id": run_id,
                "selected": chosen is not None and table.source_path == chosen.source_path,
                "n_eligible_tables_for_run": len(candidates),
                "source_priority": source_priority(table.source_path),
                "complete_single": counts["Complete"],
                "duplicated": counts["Duplicated"],
                "fragmented": counts["Fragmented"],
                "missing": counts["Missing"],
                "source_path": table.source_path,
            })

    if unresolved:
        raise RuntimeError(
            "Unresolved duplicate-table priority ties for: " + ", ".join(unresolved)
        )
    return selected, audit, dict(exclusions)


def assign_tier(complete_occupancy: float, duplicate_share: float) -> str:
    for name, minimum_complete, maximum_duplicate in CANDIDATE_TIERS:
        if complete_occupancy >= minimum_complete and duplicate_share <= maximum_duplicate:
            return name
    return "not_candidate"


def main() -> int:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    master_runids = read_master_runids()

    parsed: list[BuscoTable] = []
    parse_errors: list[dict] = []
    lineage_counts = Counter()
    run_pattern = re.compile(RUN_ID_REGEX, re.IGNORECASE)
    for source, handle in iter_full_tables():
        try:
            table = parse_table(source, handle, run_pattern)
            parsed.append(table)
            lineage_counts[table.lineage] += 1
        except Exception as exc:
            parse_errors.append({"source_path": source, "error": str(exc)})

    if parse_errors:
        write_csv(
            OUTPUT_DIR / "00_parse_errors.csv",
            ("source_path", "error"),
            parse_errors,
        )
        raise RuntimeError(f"{len(parse_errors)} BUSCO tables failed parsing")

    selected, selection_audit, exclusions = select_master_tables(parsed, master_runids)
    write_csv(
        OUTPUT_DIR / "01_table_selection_audit.csv",
        (
            "run_id", "selected", "n_eligible_tables_for_run", "source_priority",
            "complete_single", "duplicated", "fragmented", "missing", "source_path",
        ),
        selection_audit,
    )

    all_buscos = sorted({busco for table in selected.values() for busco in table.statuses})
    n_samples = len(master_runids)
    marker_rows: list[dict] = []
    matrix_rows: list[dict] = []

    for busco_id in all_buscos:
        counts = Counter(selected[run].statuses.get(busco_id, "Missing") for run in master_runids)
        n_single = counts["Complete"]
        n_duplicated = counts["Duplicated"]
        n_fragmented = counts["Fragmented"]
        n_missing = counts["Missing"]
        n_complete = n_single + n_duplicated
        single_occupancy = n_single / n_samples
        complete_occupancy = n_complete / n_samples
        duplication_rate = n_duplicated / n_samples
        duplicate_share = n_duplicated / n_complete if n_complete else 0.0
        tier = assign_tier(complete_occupancy, duplicate_share)

        marker_rows.append({
            "busco_id": busco_id,
            "tier": tier,
            "n_master_runids": n_samples,
            "n_complete_single": n_single,
            "n_duplicated": n_duplicated,
            "n_fragmented": n_fragmented,
            "n_missing": n_missing,
            "single_copy_occupancy": f"{single_occupancy:.6f}",
            "complete_any_occupancy": f"{complete_occupancy:.6f}",
            "duplication_rate_all_runids": f"{duplication_rate:.6f}",
            "duplication_share_among_complete": f"{duplicate_share:.6f}",
        })
        matrix = {"busco_id": busco_id}
        matrix.update({run: selected[run].statuses.get(busco_id, "Missing") for run in master_runids})
        matrix_rows.append(matrix)

    tier_order = {name: index for index, (name, _, _) in enumerate(CANDIDATE_TIERS)}
    tier_order["not_candidate"] = len(tier_order)
    marker_rows.sort(
        key=lambda row: (
            tier_order[row["tier"]],
            -float(row["complete_any_occupancy"]),
            float(row["duplication_share_among_complete"]),
            row["busco_id"],
        )
    )

    marker_fields = (
        "busco_id", "tier", "n_master_runids", "n_complete_single", "n_duplicated",
        "n_fragmented", "n_missing", "single_copy_occupancy",
        "complete_any_occupancy", "duplication_rate_all_runids",
        "duplication_share_among_complete",
    )
    write_csv(OUTPUT_DIR / "02_busco_marker_ranking.csv", marker_fields, marker_rows)
    write_csv(
        OUTPUT_DIR / "03_busco_status_matrix.csv",
        ("busco_id", *master_runids),
        matrix_rows,
    )
    candidates = [row for row in marker_rows if row["tier"] != "not_candidate"]
    write_csv(OUTPUT_DIR / "04_candidate_buscos.csv", marker_fields, candidates)

    tier_counts = Counter(row["tier"] for row in marker_rows)
    duplicated_runids = sum(
        1 for run in master_runids
        if sum(row["run_id"] == run for row in selection_audit) > 1
    )
    summary_path = OUTPUT_DIR / "00_summary.txt"
    with summary_path.open("w", encoding="utf-8") as handle:
        handle.write("ARANEAE ODB12 BUSCO MARKER SCREEN\n")
        handle.write("=================================\n")
        handle.write(f"Master dataset: {MASTER_DATASET_PATH}\n")
        handle.write(f"BUSCO input: {BUSCO_INPUT_PATH}\n")
        handle.write(f"Target lineage: {TARGET_LINEAGE}\n")
        handle.write(f"Discovered lineage tables: {dict(lineage_counts)}\n")
        handle.write(f"Unique master RunIDs analyzed: {n_samples}\n")
        handle.write(f"Selected BUSCO tables: {len(selected)}\n")
        handle.write(f"Master RunIDs with retained duplicate tables resolved: {duplicated_runids}\n")
        handle.write(f"Tables excluded by rule: {exclusions}\n")
        handle.write(f"Unique BUSCO IDs: {len(all_buscos)}\n")
        handle.write("\nCandidate tiers:\n")
        for name, minimum_complete, maximum_duplicate in CANDIDATE_TIERS:
            handle.write(
                f"  {name}: complete occupancy >= {minimum_complete:.0%}; "
                f"duplicate share <= {maximum_duplicate:.0%}; n={tier_counts[name]}\n"
            )
        handle.write(f"  not_candidate: n={tier_counts['not_candidate']}\n")
        handle.write("\nCandidate status is not final marker acceptance.\n")
        handle.write("Next filters require sequence extraction, alignment QC, and gene-tree checks.\n")

    print(summary_path.read_text(encoding="utf-8"))
    print(f"Outputs written to: {OUTPUT_DIR}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(2)
