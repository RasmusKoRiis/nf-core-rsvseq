# Testing report changes

Use a clean checkout and a Python 3.11 environment. The full check uses Bash, Make, Java 17, Nextflow 24.10.2, nf-test 0.9.5 and Node.js with npm. Install the Python dependencies in the same environment as the pre-commit hook.

```bash
python3 -m pip install -r requirements-test.txt
make check
```

| Target         | What it checks                                                                                                                                 |
| -------------- | ---------------------------------------------------------------------------------------------------------------------------------------------- |
| `make lint`    | Black on tracked Python sources, Prettier on supported tracked files and Bash syntax                                                           |
| `make test`    | CSV conversion in both directions, ambiguous input, repeated imports into a synthetic table and consistency of the Markdown and Excel mappings |
| `make smoke`   | Configuration, command help and the real CSV export process with a synthetic report producer                                                   |
| `make nf-test` | Side-by-side publication of one synthetic report                                                                                               |

The Makefile selects the compatible Nextflow syntax parser for the existing DSL2 code. GitHub also checks the minimum supported version 23.04.0 with nf-test and runs the report checks on the latest stable Nextflow.
Use `NXF_OFFLINE=true` only after the required versions and plugins have been cached. The first online setup may download tools and plugins.

## Before merging

1. Check the CSV jobs and nf-core lint for the proposed commit. The Actions summaries contain the lint results. Published releases have extra nf-core release checks.
2. Compare the two versions in a fresh directory using [both report formats](usage.md#sample-csv-versions). Verify the filenames, row count, sample IDs, units, quoted values and site-specific columns. Include a numeric-looking ID with leading zeros.
3. Import each version into separate disposable copies of the same downstream table. Repeat in reverse order. Check for matching keys and values, duplicate rows and unnecessary updates. Use the compatibility conversion if a consumer still expects the original headers.
4. Keep `legacy` as the default until downstream owners have checked their importers. A return to `legacy` restores the original headers on the next export. Keep earlier reports in separate directories.

The checked-in test profile references placeholder data. CI uses synthetic CSVs for repeatable export checks. These checks do not establish end-to-end validation of the analysis pipeline or compatibility with external databases.
