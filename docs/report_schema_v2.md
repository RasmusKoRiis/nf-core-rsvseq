# Sample CSV header mapping

Generated from [the adapter](../bin/report_schema.py) by `python3 scripts/report_schema_dictionary.py`. See [report options](usage.md#sample-csv-versions) and the [Excel workbook](report_schema_v2.xlsx).

The table includes optional fields. Only source columns present in the report are exported. Unknown site columns keep their original names. Units describe the source values and remain unchanged.

| Legacy header                   | V2 header                                | Unit or format       | Handling   |
| ------------------------------- | ---------------------------------------- | -------------------- | ---------- |
| `Sample`                        | `sample_id`                              | Text                 | FASTQ only |
| `RunID`                         | `run_id`                                 | Text as supplied     | Rename     |
| `Instrument ID`                 | `sequencing_instrument_id`               | Text as supplied     | Rename     |
| `Date`                          | `report_generated_date`                  | YYYY-MM-DD           | Rename     |
| `Release Version`               | `method_release_label`                   | Text as supplied     | Rename     |
| `Barcode`                       | `barcode_id`                             | Text as supplied     | Rename     |
| `PCR-PlatePosition`             | `pcr_plate_well`                         | Text as supplied     | Rename     |
| `KonsCt`                        | `kons_ct`                                | Text as supplied     | Rename     |
| `Pool`                          | `sequencing_pool_id`                     | Text as supplied     | Rename     |
| `clade`                         | `nextclade_clade`                        | Text as supplied     | Rename     |
| `coverage`                      | `nextclade_genome_coverage_fraction`     | Fraction (0–1)       | Rename     |
| `qc.mixedSites.totalMixedSites` | `nextclade_genome_mixed_site_count`      | Count                | Rename     |
| `seqName`                       | `nextclade_sequence_name`                | Text as supplied     | Rename     |
| `qc.overallScore`               | `nextclade_genome_qc_score`              | Text as supplied     | Rename     |
| `qc.overallStatus`              | `nextclade_genome_qc_status`             | Text as supplied     | Rename     |
| `totalMissing`                  | `nextclade_genome_missing_base_count`    | Count                | Rename     |
| `totalMixed`                    | `nextclade_genome_total_mixed_count`     | Count                | Rename     |
| `totalSubstitutions`            | `nextclade_genome_substitution_count`    | Count                | Rename     |
| `totalDeletions`                | `nextclade_genome_deletion_count`        | Count                | Rename     |
| `totalInsertions`               | `nextclade_genome_insertion_count`       | Count                | Rename     |
| `alignmentScore`                | `nextclade_alignment_score`              | Text as supplied     | Rename     |
| `alignmentStart`                | `nextclade_alignment_start`              | Text as supplied     | Rename     |
| `alignmentEnd`                  | `nextclade_alignment_end`                | Text as supplied     | Rename     |
| `errors`                        | `nextclade_errors`                       | Text as supplied     | Rename     |
| `warnings`                      | `nextclade_warnings`                     | Text as supplied     | Rename     |
| `substitutions`                 | `nextclade_genome_substitutions`         | Text as supplied     | Rename     |
| `deletions`                     | `nextclade_genome_deletions`             | Text as supplied     | Rename     |
| `insertions`                    | `nextclade_genome_insertions`            | Text as supplied     | Rename     |
| `privateNucMutations`           | `nextclade_private_nucleotide_mutations` | Text as supplied     | Rename     |
| `F_aaSubstitutions`             | `nextclade_f_aa_substitutions`           | Comma-separated list | Rename     |
| `F_aaDeletions`                 | `nextclade_f_aa_deletions`               | Comma-separated list | Rename     |
| `F_aaInsertions`                | `nextclade_f_aa_insertions`              | Comma-separated list | Rename     |
| `G_aaSubstitutions`             | `nextclade_g_aa_substitutions`           | Comma-separated list | Rename     |
| `G_aaDeletions`                 | `nextclade_g_aa_deletions`               | Comma-separated list | Rename     |
| `G_aaInsertions`                | `nextclade_g_aa_insertions`              | Comma-separated list | Rename     |
| `L_aaSubstitutions`             | `nextclade_l_aa_substitutions`           | Comma-separated list | Rename     |
| `L_aaDeletions`                 | `nextclade_l_aa_deletions`               | Comma-separated list | Rename     |
| `L_aaInsertions`                | `nextclade_l_aa_insertions`              | Comma-separated list | Rename     |
