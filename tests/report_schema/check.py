"""Run isolated export checks with synthetic CSVs in fresh output directories."""

import csv
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = ["RUN.csv"]
MODES = {"fastq": ("report", "sample_id")}


def check(mode, folder, key, schema):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out"
        command = [
            "nextflow",
            "-C",
            HERE / "nextflow.config",
            "run",
            HERE / "main.nf",
            "--outdir",
            out,
            "--file",
            mode + "-workflow",
        ]
        if schema != "legacy":
            command.extend(["--report_schema", schema])
        subprocess.run(command, cwd=tmp, check=True)
        folders = [folder, "report_v2"] if schema == "both" else [folder]
        expected = {out / directory / name for directory in folders for name in FILES}
        assert set(out.rglob("*.csv")) == expected, list(out.rglob("*.csv"))
        for path in expected:
            v2 = schema == "v2" or path.parent.name == "report_v2"
            with path.open(newline="") as handle:
                [row] = csv.DictReader(handle)
            assert row.pop(key if v2 else "Sample") == "00068"
            assert row.pop("run_id" if v2 else "RunID") == "001"
            assert row["Site note"] == "a,b"
            if "_with_" in path.name:
                assert row["software_versions" if v2 else "NGS_Script_vers"] == "fixture"


if __name__ == "__main__":
    for name, (directory, identifier) in MODES.items():
        for version in ("legacy", "both", "v2"):
            check(name, directory, identifier, version)
