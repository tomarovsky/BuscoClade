"""Run the MUSCLE rule against a completed merge checkpoint."""
import shutil
import subprocess
from pathlib import Path

import pytest
from Bio import AlignIO


ROOT = Path(__file__).resolve().parents[2]


def test_muscle_alignment(tmp_path):
    for tool in ("snakemake", "muscle"):
        if not shutil.which(tool):
            pytest.skip(f"{tool} not on PATH")

    shutil.copytree(ROOT / "config", tmp_path / "config")
    common = tmp_path / "results/ids/common_ids/common.ids"
    common.parent.mkdir(parents=True)
    common.write_text("gene\n")
    merged = tmp_path / "results/ids/merged_sequences/gene.merged.fna"
    merged.parent.mkdir()
    sequences = {"A": "ACGTAGCTACTGATCG", "B": "ACGTAGCTATGATCG", "C": "ACGTAGCTACTGATCA"}
    merged.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
    target = "results/alignments/raw/fna/gene.merged.fna"
    run = subprocess.run(
        ["snakemake", "--snakefile", str(ROOT / "Snakefile"), target, "--cores", "2", "-p",
         "--config", "alignment=muscle", "muscle_params=-maxiters 2",
         "--allowed-rules", "merged_sequences", "muscle"],
        cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    assert run.returncode == 0, run.stdout
    assert "muscle -in " in run.stdout and "-maxiters 2" in run.stdout
    assert "-threads" not in run.stdout
    alignment = AlignIO.read(tmp_path / target, "fasta")
    assert {r.id: str(r.seq).replace("-", "").upper() for r in alignment} == sequences
