"""Run the bundled VCF converter through its Snakemake rule."""
import gzip
import shutil
import subprocess
from pathlib import Path

import pytest
from Bio import SeqIO


ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.skipif(not shutil.which("snakemake"), reason="snakemake not on PATH")


@pytest.mark.parametrize("file_count", [0, 1, 2])
def test_explicit_species_list_does_not_bypass_vcf_discovery(tmp_path, file_count):
    shutil.copytree(ROOT / "config", tmp_path / "config")
    folder = tmp_path / "input/vcf2phylip"
    folder.mkdir(parents=True)
    for i in range(file_count):
        with gzip.open(folder / f"samples{i}.vcf.gz", "wt") as stream:
            stream.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\n")

    run = subprocess.run(
        ["snakemake", "--snakefile", str(ROOT / "Snakefile"), "-n", "vcf2phylip",
         "--config", "vcf2phylip=True", 'species_list=["S0"]'],
        cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    assert run.returncode != 0, run.stdout
    if file_count == 1:
        assert "vcf2phylip does not support species_list" in run.stdout, run.stdout
    else:
        assert "requires exactly one VCF" in run.stdout and f"found {file_count}" in run.stdout


@pytest.mark.parametrize("count, filename", [
    (3, "samples.vcf.gz"),
    (4, "samples.vcf.run.vcf.gz"),
    (5, "samples.vcf.gz"),
])
def test_vcf2phylip_fasta(tmp_path, count, filename):
    shutil.copytree(ROOT / "config", tmp_path / "config")
    (tmp_path / "workflow").symlink_to(ROOT / "workflow", target_is_directory=True)
    vcf = tmp_path / "input/vcf2phylip" / filename
    vcf.parent.mkdir(parents=True)
    samples = [f"S{i}" for i in range(count)]
    with gzip.open(vcf, "wt") as stream:
        stream.write("##fileformat=VCFv4.2\n")
        stream.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
        stream.write("chr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/0" + "\t1/1" * (count - 1) + "\n")

    run = subprocess.run(
        ["snakemake", "--snakefile", str(ROOT / "Snakefile"), "vcf2phylip", "--cores", "1",
         "--config", "vcf2phylip=True", "use_existing_envs=True"],
        cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    assert run.returncode == 0, run.stdout
    output = tmp_path / "results/concat_alignments/concat_alignment.fna"
    records = list(SeqIO.parse(output, "fasta"))
    assert [r.id for r in records] == samples
    assert [str(r.seq) for r in records] == ["A"] + ["G"] * (count - 1)
    assert list(output.parent.iterdir()) == [output]
