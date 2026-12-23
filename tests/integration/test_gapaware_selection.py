"""Check that gap-aware reconstruction respects explicit sample selection."""
import json
import shutil
import subprocess
from pathlib import Path

import pytest
from Bio import SeqIO


ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.skipif(not shutil.which("snakemake"), reason="snakemake not on PATH")


@pytest.mark.parametrize("keep, include_by_default", [([], True), (["R1"], False)])
def test_select_reconstructions_and_reference_templates(tmp_path, keep, include_by_default):
    shutil.copytree(ROOT / "config", tmp_path / "config")
    (tmp_path / "workflow").symlink_to(ROOT / "workflow", target_is_directory=True)
    for ref, sample in [("R1", "vcf/A.vcf.gz"), ("R2", "fasta/B.fa"),
                        ("R1", "vcf/C.vcf.gz"), ("R3", "fasta/D.fa")]:
        folder = tmp_path / "input/reconstruct" / ref
        (folder / sample).parent.mkdir(parents=True, exist_ok=True)
        (folder / sample).touch()
        (folder / f"{ref}.fa").touch()

    selected = ["A.R1.AltRef", "B.R2.Consensus", *keep]
    cmd = ["snakemake", "--snakefile", str(ROOT / "Snakefile"), "--cores", "1", "-p",
           "--config", "altref_gapaware_insertion=True", "use_existing_envs=True",
           f"reconstruct_refs_as_species={include_by_default}", f"species_list={json.dumps(selected)}"]
    plan = subprocess.run(cmd + ["-n"], cwd=tmp_path, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=60)
    assert plan.returncode == 0, plan.stdout
    assert "C.R1.AltRef" not in plan.stdout and "reconstruct/R3/" not in plan.stdout
    for ref in ("R1", "R2"):
        assert f"busco/{ref}/busco_sequences/single_copy_busco_sequences" in plan.stdout

    raw = tmp_path / "results/alignments/pre_altref/gene.merged.fna"
    raw.parent.mkdir(parents=True)
    raw.write_text(">R1\nA-CG\n>R2\nAC-G\n")
    for name in selected[:2]:
        folder = tmp_path / "results/busco" / name / "busco_sequences/single_copy_busco_sequences"
        folder.mkdir(parents=True)
        (folder / "gene.fna").write_text(">gene\nATG\n")
    target = "results/alignments/raw/fna/gene.merged.fna"
    run = subprocess.run(cmd + ["--allowed-rules", "add_altref_to_alignment", "--", target],
                         cwd=tmp_path, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
    assert run.returncode == 0, run.stdout
    records = {r.id: str(r.seq) for r in SeqIO.parse(tmp_path / target, "fasta")}
    assert set(records) == set(selected)
    assert records["A.R1.AltRef"] == "A-TG"
    assert records["B.R2.Consensus"] == "AT-G"


def test_native_only_selection_skips_reconstruction(tmp_path):
    shutil.copytree(ROOT / "config", tmp_path / "config")
    for name in ("genomes/A.fa", "genomes/B.fa", "reconstruct/ref/R.fa", "reconstruct/ref/vcf/C.vcf.gz"):
        path = tmp_path / "input" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
    plan = subprocess.run(
        ["snakemake", "--snakefile", str(ROOT / "Snakefile"), "-np", "--cores", "1",
         "--config", "altref_gapaware_insertion=True", 'species_list=["A","B"]'],
        cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    assert plan.returncode == 0, plan.stdout
    assert "genomes/A.fa" in plan.stdout and "genomes/B.fa" in plan.stdout
    assert "reconstruct/ref/" not in plan.stdout and "C.R.AltRef" not in plan.stdout
