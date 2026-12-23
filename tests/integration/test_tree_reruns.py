"""Run with Snakemake and the tree tools on PATH."""
import random
import shutil
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]


def test_tree_reruns_preserve_unrelated_files(tmp_path):
    for tool in ("snakemake", "dnadist", "neighbor", "rapidnj", "raxml-ng"):
        if not shutil.which(tool):
            pytest.skip(f"{tool} not on PATH")

    shutil.copytree(ROOT / "workflow/rules", tmp_path / "rules")
    shutil.copy(ROOT / "config/default.yaml", tmp_path)
    shutil.copy(ROOT / "workflow/envs/buscoclade_main.yaml", tmp_path)
    (tmp_path / "Snakefile").write_text('''
from pathlib import Path
import shlex
configfile: "default.yaml"
config["raxml_params"] = "--model GTR+G --bs-trees 2 --tree pars --seed 42"
config["rapidnj_params"] = ""
main_env = "../buscoclade_main.yaml"
log_dir_path = cluster_log_dir_path = benchmark_dir_path = Path("logs")
concat_alignments_dir_path = Path("inputs")
phylip_dir_path = rapidnj_dir_path = raxml_dir_path = Path("trees")
fasta_filename, phylip_filename, stockholm_filename = "a.fa", "a.phy", "a.sth"
phylip_tree, rapidnj_tree, rapidnj_matrix = "fixed.tree", "rapid.tree", "rapid.matrix"
include: "rules/phylip.smk"
include: "rules/rapidnj.smk"
include: "rules/raxml.smk"
''')
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    rng = random.Random(42)
    ref = rng.choices("ACGT", k=300)
    seqs = {f"sp{i}": "".join(rng.choice("ACGT") if rng.random() < 0.15 else b for b in ref)
            for i in range(6)}
    (inputs / "a.fa").write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    rows = "".join(f"{k:10}{v}\n" for k, v in seqs.items())
    (inputs / "a.phy").write_text("6 300\n" + rows)
    (inputs / "a.sth").write_text("# STOCKHOLM 1.0\n" + rows + "//\n")

    trees = tmp_path / "trees"
    trees.mkdir()
    unrelated = [trees / name for name in ("notes.txt", "outfile", "outtree", "other.raxml.log")]
    for path in unrelated:
        path.write_text("keep")
    for _ in range(2):
        subprocess.run(["snakemake", "--cores", "1", "--forceall", "phylip_neighbor", "rapidnj", "raxml"],
                       cwd=tmp_path, check=True, timeout=90)
        for path in unrelated:
            assert path.read_text() == "keep"
        for name in ("a.phy.treefile", "rapid.tree", "a.fa.raxml.treefile"):
            assert (trees / name).read_text().strip().endswith(";")
