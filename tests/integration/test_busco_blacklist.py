"""Check the gene files Snakemake selects after the merge checkpoint."""
import shutil
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.skipif(not shutil.which("snakemake"), reason="snakemake not on PATH")


@pytest.fixture
def workflow(tmp_path):
    shutil.copy(ROOT / "Snakefile", tmp_path)
    for folder in ("config", "workflow"):
        shutil.copytree(ROOT / folder, tmp_path / folder)
    genomes = tmp_path / "input/genomes"
    genomes.mkdir(parents=True)
    (genomes / "A.fa").touch()
    return tmp_path


def test_missing_custom_blacklist_fails(workflow):
    run = subprocess.run(
        ["snakemake", "-n", "--config", "busco_blacklist=missing.ids"],
        cwd=workflow, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    assert run.returncode != 0
    assert "FileNotFoundError" in run.stdout and "missing.ids" in run.stdout


@pytest.mark.parametrize("contents, excluded", [
    ("12at34\n", {"12at34"}),
    ("# skip these\n12at34\n\n 56at78 # comment\n", {"12at34", "56at78"}),
    ("# no exclusions\n", set()),
    (None, set()),
])
def test_blacklist_filters_concat_inputs(workflow, contents, excluded):
    tmp_path = workflow
    if contents is not None:
        (tmp_path / "input/BUSCO.blacklist").write_text(contents)

    common = tmp_path / "results/ids/common_ids/common.ids"
    common.parent.mkdir(parents=True)
    common.touch()
    genes = {"12at34", "56at78", "90at12"}
    for folder in ("results/ids/merged_sequences", "results/alignments/filtered/fna"):
        (tmp_path / folder).mkdir(parents=True)
        for gene in genes:
            (tmp_path / folder / f"{gene}.merged.fna").touch()

    run = subprocess.run(
        ["snakemake", "-np", "concat_fasta", "--allowed-rules", "concat_fasta", "merged_sequences"],
        cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    assert run.returncode == 0, run.stdout
    selected = {gene for gene in genes if f"{gene}.merged.fna" in run.stdout}
    assert selected == genes - excluded
