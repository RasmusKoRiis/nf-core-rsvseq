"""Generate both migration tables directly from the deployed adapter."""

import sys
from collections import Counter
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import report_schema as schema

HEADINGS = ("Legacy header", "V2 header", "Unit or format", "Handling")


def unit(name):
    if name.endswith("_fraction"):
        return "Fraction (0–1)"
    if name.endswith("_pct"):
        return "Percent (0–100)"
    if name.endswith("_count"):
        return "Count"
    if name.endswith("_fold_change"):
        return "Fold change"
    if name.endswith("_date"):
        return "YYYY-MM-DD"
    if name.endswith(("_aa_substitutions", "_aa_deletions", "_aa_insertions")):
        return "Comma-separated list"
    return "Text as supplied"


def rows():
    for mode, identifier in schema.IDENTITIES.items():
        yield "Sample", identifier, "Text", mode.upper() + " only"
    names = schema.mapping("fastq")
    del names["Sample"]
    counts = Counter(names.values())
    for old, new in names.items():
        action = "Merge aliases" if counts[new] > 1 else "Rename"
        yield old, new, unit(new), action


def markdown(records):
    intro = (
        "# Sample CSV header mapping\n\n"
        "Generated from [the adapter](../bin/report_schema.py) by "
        "`python3 scripts/report_schema_dictionary.py`. "
        "See [report options](usage.md#sample-csv-versions) and the [Excel workbook](report_schema_v2.xlsx).\n\n"
        "The table includes optional fields. Only source columns present in the report are exported. "
        "Unknown site columns keep their original names. Units describe the source values and remain unchanged.\n\n"
    )
    table = [HEADINGS, *((f"`{old}`", f"`{new}`", fmt, rule) for old, new, fmt, rule in records)]
    widths = [max(map(len, column)) for column in zip(*table)]
    table.insert(1, tuple("-" * width for width in widths))
    return intro + "".join("| " + " | ".join(v.ljust(w) for v, w in zip(row, widths)) + " |\n" for row in table)


def main():
    records = list(rows())
    output = ROOT / "docs/report_schema_v2"
    output.with_suffix(".md").write_text(markdown(records), encoding="utf-8")
    book = Workbook()
    sheet = book.active
    sheet.title = "CSV headers"
    sheet.freeze_panes = "B2"
    sheet.append(HEADINGS)
    for row in records:
        sheet.append(row)
    sheet.auto_filter.ref = sheet.dimensions
    for column, width in zip("ABCD", (38, 48, 30, 26)):
        sheet.column_dimensions[column].width = width
    sheet.row_dimensions[1].height = 28
    for cell in sheet[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="154564")
        cell.alignment = Alignment(vertical="center")
    for row in sheet.iter_rows(min_row=2):
        color = {"Merge aliases": "D9F0ED", "Check display part": "FCEBCB"}.get(row[3].value, "EEF4FA")
        row[3].fill = PatternFill("solid", fgColor=color)
    book.save(output.with_suffix(".xlsx"))


if __name__ == "__main__":
    main()
