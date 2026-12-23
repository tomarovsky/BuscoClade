"""Exercise path lists, extra arguments and redirects through real shell rules."""
import csv
import shutil
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.skipif(not shutil.which("snakemake"), reason="snakemake not on PATH")
def test_paths_with_spaces_and_multiple_options(tmp_path):
    work = tmp_path / "run with spaces"
    shutil.copytree(ROOT / "config", work / "config")
    (work / "workflow").symlink_to(ROOT / "workflow", target_is_directory=True)
    genomes = work / "input/genomes/student's data"
    genomes.mkdir(parents=True)
    for name in ("A.fa", "B.fa"):
        (genomes / name).write_text(">contig\nACGT\n")
    results = work / "analysis results"
    copies = results / "busco/A/busco_sequences/multi_copy_busco_sequences"
    copies.mkdir(parents=True)
    (copies / "123at45.fna").touch()
    ids = Path("analysis results/ids/species_ids/multi_copy/A.ids")
    run = subprocess.run(
        ["snakemake", "--snakefile", str(ROOT / "Snakefile"), "quastcore", str(ids), "--cores", "1",
         "--config", "use_existing_envs=True", "output_dir=analysis results", "quastcore_params=-m 0 3 -n 50",
         "--allowed-rules", "quastcore", "species_multi_copy_ids"],
        cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
    )
    assert run.returncode == 0, run.stdout
    assert (work / ids).read_text() == "123at45\n"
    with (results / "assembly_stats/assembly_stats.csv").open() as fh:
        rows = list(csv.reader(fh))
    assert "Contigs(>=3)" in rows[0] and "Contigs(>=150)" not in rows[0]
    assert [row[0] for row in rows[1:]] == [str(genomes / name) for name in ("A.fa", "B.fa")]
