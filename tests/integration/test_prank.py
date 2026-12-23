"""Exercise the PRANK rule using an isolated merge checkpoint."""
import os
import shutil
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def run_prank(tmp_path):
    for tool in ("snakemake", "prank", "timeout"):
        if not shutil.which(tool):
            pytest.skip(f"{tool} not on PATH")
    shutil.copytree(ROOT / "config", tmp_path / "config")
    common = tmp_path / "results/ids/common_ids/common.ids"
    common.parent.mkdir(parents=True)
    common.write_text("gene\n")
    merged = tmp_path / "results/ids/merged_sequences/gene.merged.fna"
    merged.parent.mkdir()
    merged.write_text(">A\nATGACGCTAGCA\n>B\nATGACGCTAGCT\n>C\nATGACTCTAGCA\n")

    def run(*options, target="results/alignments/raw/fna/gene.merged.fna"):
        return subprocess.run(
            ["snakemake", "--snakefile", str(ROOT / "Snakefile"), target, "--cores", "1",
             "--config", "alignment=prank", "use_existing_envs=True", *options,
             "--allowed-rules", "merged_sequences", "prank", "add_altref_to_alignment", "prank_summary"],
            cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
        )
    return run


def test_prank_success(tmp_path, run_prank):
    run = run_prank()
    assert run.returncode == 0, run.stdout
    assert (tmp_path / "results/alignments/raw/fna/gene.merged.fna").read_text().count(">") == 3


def test_prank_invalid_option_cannot_reuse_stale_alignment(tmp_path, run_prank):
    raw = tmp_path / "results/alignments/raw/fna"
    raw.mkdir(parents=True)
    (raw / "gene.merged.best.fas").write_text(">stale\nAAA\n")
    run = run_prank("prank_params=-not-a-real-flag")
    assert run.returncode != 0, run.stdout
    assert not (raw / "gene.merged.fna").exists()


@pytest.mark.parametrize("status", [2, 137, 124])
def test_prank_only_skips_timeout(tmp_path, run_prank, monkeypatch, status):
    # Simulate GNU timeout exit statuses without waiting for the configured deadline.
    shim = tmp_path / "timeout"
    shim.write_text(f"#!/bin/sh\nexit {status}\n")
    shim.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    output = tmp_path / "results/alignments/raw/fna/gene.merged.fna"
    if status != 124:
        run = run_prank()
        assert run.returncode != 0, run.stdout
        assert f"PRANK failed (exit {status})" in run.stdout
        assert not output.exists()
        return

    ref = tmp_path / "input/reconstruct/ref"
    (ref / "vcf").mkdir(parents=True)
    (ref / "A.fa").touch()
    (ref / "vcf/S.vcf.gz").touch()
    (tmp_path / "results/busco/S.A.AltRef/busco_sequences/single_copy_busco_sequences").mkdir(parents=True)
    run = run_prank("altref_gapaware_insertion=True", target="prank_summary")
    assert run.returncode == 0, run.stdout
    assert output.read_bytes() == b""
    assert "PRANK timeouts: 1 of 1" in run.stdout
    assert (tmp_path / "results/logs/prank_timeouts.txt").read_text() == "gene.merged\n"


def test_prank_rejects_disabled_timeout(run_prank):
    run = run_prank("prank_time=15m")
    assert run.returncode != 0
    assert "prank_time must exceed" in run.stdout
