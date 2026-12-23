"""Exercise sample discovery without running BUSCO."""
import shutil
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.skipif(not shutil.which("snakemake"), reason="snakemake not on PATH")


def discover(tmp_path, files):
    shutil.copytree(ROOT / "config", tmp_path / "config")
    for name in files:
        path = tmp_path / "input" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
    return subprocess.run(
        ["snakemake", "--snakefile", str(ROOT / "Snakefile"), "-np", "--cores", "1"],
        cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )


@pytest.mark.parametrize("name", ["Sample 1", "-sample", "Sample;1"])
def test_reject_unsafe_sample_ids(tmp_path, name):
    run = discover(tmp_path, [f"genomes/{name}.fa"])
    assert run.returncode != 0
    assert "Invalid sample ID" in run.stdout and name in run.stdout


def test_dotted_names_and_existing_reference_link(tmp_path):
    genomes = tmp_path / "input/genomes"
    genomes.mkdir(parents=True)
    (genomes / "ref.v1.fa.gz").symlink_to("../reconstruct/a/ref.v1.fa.gz")
    run = discover(tmp_path, ["reconstruct/a/ref.v1.fa.gz", "reconstruct/a/vcf/Sample.1.vcf.gz",
                              "reconstruct/a/vcf/Sample.2.vcf.gz", "genomes/sub/native.fna.gz"])
    assert run.returncode == 0, run.stdout
    assert "['Sample.1.ref.v1.AltRef', 'Sample.2.ref.v1.AltRef', 'native']" in run.stdout
    for sample in ("Sample.1", "Sample.2"):
        assert f"--sample {sample} " in run.stdout
    assert "quastcore.py -i " in run.stdout and "genomes/sub/native.fna.gz" in run.stdout


@pytest.mark.parametrize("files, conflicts", [
    (["genomes/a/X.fa", "genomes/b/X.fasta.gz"], (0, 1)),
    (["reconstruct/a/ref.fa", "reconstruct/a/other.fna", "reconstruct/a/vcf/S.vcf.gz"], (0, 1)),
    (["reconstruct/a/ref.fa", "reconstruct/b/ref.fna", "reconstruct/a/vcf/S.vcf.gz",
      "reconstruct/b/vcf/T.vcf.gz"], (0, 1)),
    (["reconstruct/a/ref.fa", "reconstruct/a/vcf/S.vcf.gz", "genomes/ref.fa"], (0, 2)),
    (["reconstruct/a/ref.fa", "reconstruct/a/vcf/S.vcf.gz", "genomes/S.ref.AltRef.fa"], (1, 2)),
    (["reconstruct/a/ref.fa", "reconstruct/a/fasta/S.fa", "reconstruct/a/fasta/S.fna.gz"], (1, 2)),
    (["reconstruct/a/ref.fa", "reconstruct/a/vcf/S.x.vcf.gz", "reconstruct/b/x.ref.fa",
      "reconstruct/b/vcf/S.vcf.gz"], (1, 3)),
    (["reconstruct/a/vcf/S.vcf.gz"], (0,)),
])
def test_conflicting_inputs_report_paths(tmp_path, files, conflicts):
    run = discover(tmp_path, files)
    assert run.returncode != 0, run.stdout
    for index in conflicts:
        assert files[index] in run.stdout, run.stdout
