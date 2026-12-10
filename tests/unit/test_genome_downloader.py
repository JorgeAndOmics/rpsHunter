"""The genome download writes exactly the assembly asked for, whole or primary only."""

import json
import os
import stat
import subprocess
import zipfile
from pathlib import Path

SCRIPT = Path(__file__).parents[2] / "workflow" / "scripts" / "genome_downloader.sh"
ACCESSION = "GCA_000000001.1"
FASTA = ">CM1.1 chromosome 1\nACGT\nACGT\n>KI9.1 alternate locus\nTTTT\n>J01.1 mitochondrion\nGGGG\n"
REPORT = [
    {
        "genbankAccession": "CM1.1",
        "refseqAccession": "NC_1.1",
        "assemblyUnit": "Primary Assembly",
    },
    {
        "genbankAccession": "KI9.1",
        "refseqAccession": "NT_9.1",
        "assemblyUnit": "ALT_REF_LOCI_1",
    },
    {
        "genbankAccession": "J01.1",
        "refseqAccession": "NC_0.1",
        "assemblyUnit": "non-nuclear",
    },
]


def _archive(folder: Path, with_report: bool = True) -> Path:
    """Build the archive NCBI's tool would deliver for ACCESSION."""
    path = folder / "delivered.zip"
    base = f"ncbi_dataset/data/{ACCESSION}"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(f"{base}/{ACCESSION}_genomic.fna", FASTA)
        if with_report:
            lines = "\n".join(json.dumps(row) for row in REPORT) + "\n"
            archive.writestr(f"{base}/sequence_report.jsonl", lines)
    return path


def _fake_datasets(folder: Path, archive: Path) -> dict[str, str]:
    """Put a stand-in `datasets` on PATH that delivers `archive`; return the environment."""
    tool = folder / "datasets"
    tool.write_text(
        "#!/usr/bin/env bash\n"
        'if [[ "$1" == "--version" ]]; then echo "datasets version 0.0.0"; exit 0; fi\n'
        f'echo "$@" > {folder}/arguments.txt\n'
        'while (($#)); do [[ "$1" == "--filename" ]] && target="$2"; shift; done\n'
        f'cp {archive} "$target"\n'
    )
    tool.chmod(tool.stat().st_mode | stat.S_IXUSR)
    return {**os.environ, "PATH": f"{folder}{os.pathsep}{os.environ['PATH']}"}


def _download(tmp_path: Path, *extra: str, with_report: bool = True):
    tools, out = tmp_path / "bin", tmp_path / "out"
    tools.mkdir()
    out.mkdir()
    environment = _fake_datasets(tools, _archive(tmp_path, with_report))
    command = [
        "bash",
        str(SCRIPT),
        "X_y",
        ACCESSION,
        str(out),
        str(tmp_path / "record.tsv"),
    ]
    done = subprocess.run(
        [*command, *extra], env=environment, capture_output=True, text=True, check=False
    )
    return done, out / "X_y.fa", tools / "arguments.txt"


def test_the_whole_assembly_is_written_by_default(tmp_path):
    done, fasta, arguments = _download(tmp_path)

    assert done.returncode == 0, done.stderr
    assert fasta.read_text() == FASTA
    assert "seq-report" not in arguments.read_text()
    assert (tmp_path / "record.tsv").read_text().split("\t")[5].strip() == "all"


def test_primary_only_keeps_the_primary_assembly_and_the_organelle(tmp_path):
    done, fasta, arguments = _download(tmp_path, "primary")

    assert done.returncode == 0, done.stderr
    assert (
        fasta.read_text()
        == ">CM1.1 chromosome 1\nACGT\nACGT\n>J01.1 mitochondrion\nGGGG\n"
    )
    assert "seq-report" in arguments.read_text()
    record = (tmp_path / "record.tsv").read_text().split("\t")
    assert record[5].strip() == "primary"
    assert "2 of 3 sequences" in done.stdout


def test_primary_only_without_a_sequence_report_fails_and_leaves_no_genome(tmp_path):
    done, fasta, _ = _download(tmp_path, "primary", with_report=False)

    assert done.returncode != 0
    assert "sequence report" in done.stderr
    assert not fasta.exists()


def test_an_unknown_selection_is_refused(tmp_path):
    done, fasta, _ = _download(tmp_path, "some")

    assert done.returncode == 64
    assert not fasta.exists()
