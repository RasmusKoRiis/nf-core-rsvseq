#!/usr/bin/env python3
"""Translate completed sample reports without inferring types or changing units."""

import argparse
import csv
from pathlib import Path

IDENTITIES = {"fastq": "sample_id"}
SHARED = {
    "RunID": "run_id",
    "Instrument ID": "sequencing_instrument_id",
    "Date": "report_generated_date",
    "Release Version": "method_release_label",
    "Barcode": "barcode_id",
    "PCR-PlatePosition": "pcr_plate_well",
    "KonsCt": "kons_ct",
    "Pool": "sequencing_pool_id",
    "clade": "nextclade_clade",
    "coverage": "nextclade_genome_coverage_fraction",
    "qc.mixedSites.totalMixedSites": "nextclade_genome_mixed_site_count",
}
GENES = ("F", "G", "L")
PROJECT = {
    "seqName": "nextclade_sequence_name",
    "qc.overallScore": "nextclade_genome_qc_score",
    "qc.overallStatus": "nextclade_genome_qc_status",
    "totalMissing": "nextclade_genome_missing_base_count",
    "totalMixed": "nextclade_genome_total_mixed_count",
    "totalSubstitutions": "nextclade_genome_substitution_count",
    "totalDeletions": "nextclade_genome_deletion_count",
    "totalInsertions": "nextclade_genome_insertion_count",
    "alignmentScore": "nextclade_alignment_score",
    "alignmentStart": "nextclade_alignment_start",
    "alignmentEnd": "nextclade_alignment_end",
    "errors": "nextclade_errors",
    "warnings": "nextclade_warnings",
    "substitutions": "nextclade_genome_substitutions",
    "deletions": "nextclade_genome_deletions",
    "insertions": "nextclade_genome_insertions",
    "privateNucMutations": "nextclade_private_nucleotide_mutations",
}


def mapping(mode):
    names = {"Sample": IDENTITIES[mode], **SHARED, **PROJECT}
    for gene in GENES:
        for old, new in (("Substitutions", "substitutions"), ("Deletions", "deletions"), ("Insertions", "insertions")):
            names[f"{gene}_aa{old}"] = f"nextclade_{gene.lower()}_aa_{new}"
    return names


def check_headers(fields):
    normalized = [field.strip().casefold() for field in fields]
    if not normalized or "" in normalized or len(set(normalized)) != len(fields):
        raise ValueError("Empty, duplicate or colliding report headers")


def read_table(source):
    with Path(source).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        headers = reader.fieldnames or []
        check_headers(headers)
        rows = list(reader)
    for n, row in enumerate(rows, 2):
        if None in row or None in row.values():
            raise ValueError(f"Wrong number of cells on row {n}")
    return headers, rows


def check_ids(headers, rows, key):
    if key not in headers or any(k in headers for k in ("Sample", *IDENTITIES.values()) if k != key):
        raise ValueError(f"Expected {key} as the only sample identifier")
    seen = set()
    for n, row in enumerate(rows, 2):
        value = row[key].strip()
        if not value or value in seen:
            raise ValueError(f"Blank or duplicate {key} on row {n}")
        seen.add(value)


def rename(table, names, key):
    """Map only known headers and reject ambiguous mixed-schema input."""
    headers, rows = table
    check_headers(headers)
    check_ids(headers, rows, key)
    if set(headers).intersection(names.values()):
        raise ValueError("Mixed legacy and v2 headers")
    targets = [names.get(field, field) for field in headers]
    check_headers(targets)
    return targets, [{new: row[old] for old, new in zip(headers, targets)} for row in rows]


def export_table(table, mode):
    return rename(table, mapping(mode), "Sample")


def legacy_table(table, mode):
    if "Sample" in table[0]:
        export_table(table, mode)
        return table
    return rename(table, {v: k for k, v in mapping(mode).items()}, IDENTITIES[mode])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", required=True, choices=IDENTITIES)
    parser.add_argument("--to-legacy", action="store_true", help="Expand v2 headers for legacy imports")
    args = parser.parse_args()
    try:
        translate = legacy_table if args.to_legacy else export_table
        headers, rows = translate(read_table(args.source), args.mode)
        with args.output.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=headers, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
