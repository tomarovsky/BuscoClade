"""Local end-to-end checks for the two reference fixtures."""
import fcntl
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from Bio import AlignIO, Phylo

ROOT = Path(__file__).resolve().parents[2]
REFS = {"reference.species_1", "reference.species_2"}
SAMPLES = {
    "main": {
        *(f"genome_{i}" for i in range(1, 6)),
        *(f"sample_A{i}.{ref}.AltRef" for ref in REFS for i in (1, 2)),
        "species_A3.reference.species_1.Consensus",
        "species_A4.reference.species_1.Consensus",
    },
    "vcf2phylip": {"15FS", "15_1", "15_10", "15_2", "15_3"},
}


def check_results(case, scenario):
    results = scenario / "results"
    expected = SAMPLES[case]
    alignment = AlignIO.read(results / "concat_alignments/concat_alignment.fna", "fasta")
    assert alignment.get_alignment_length() > 0
    assert len(alignment) == len(expected)
    assert {record.id for record in alignment} == expected

    trees = {
        "iqtree": "concat_alignment.fna.treefile",
        "rapidnj": "concat_alignment.fna.rapidnj.treefile",
        "phylip": "concat_alignment.fna.phy.namefix.treefile",
        "raxml": "concat_alignment.fna.raxml.treefile",
    }
    if case == "main":
        trees["astral"] = "concat_alignment.70.fna.astral.treefile"
        for sample in expected | REFS:
            summary = results / "busco" / sample / f"short_summary_{sample}.txt"
            assert summary.stat().st_size > 0, summary
        common = set((results / "ids/common_ids/common.ids").read_text().split())
        blacklist = (scenario / "input/BUSCO.blacklist").read_text().splitlines()
        allowed = common - {line.partition("#")[0].strip() for line in blacklist}
        assert allowed, "No common BUSCOs left after filtering"
        filtered = results / "alignments/filtered/fna"
        assert {p.name for p in filtered.glob("*.fna")} == {f"{gene}.merged.fna" for gene in allowed}

    for tool, filename in trees.items():
        path = results / "phylogeny" / tool / filename
        leaves = Phylo.read(path, "newick").get_terminals()
        assert len(leaves) == len(expected), path
        assert {leaf.name for leaf in leaves} == expected, path
        if tool == "astral":
            svg = filename + ".svg"
        elif tool == "iqtree":
            svg = "concat_alignment.fna.length_and_support_tree.svg"
        else:
            svg = "concat_alignment.fna.only_tree.svg"
        assert path.with_name(svg).is_file(), tool
    for svg in results.rglob("*.svg"):
        assert ET.parse(svg).getroot().tag.split("}")[-1] == "svg", svg


@pytest.mark.parametrize("case", SAMPLES)
def test_pipeline(case, tmp_path, pytestconfig, request):
    mode = pytestconfig.getoption("--e2e")
    if not mode:
        pytest.skip("Select --e2e=dry-run or --e2e=run explicitly")
    source = ROOT / "tests" / case
    if not (source / "input").is_dir():
        pytest.fail(f"Missing local fixture: {source / 'input'}")
    scenario = tmp_path / "tests" / case
    # A previous manual run may have linked reconstruction references into genomes/.
    def ignore_reference_links(directory, names):
        if Path(directory) == source / "input/genomes":
            return [name for name in names if (Path(directory) / name).is_symlink() and Path(name).stem in REFS]
        return []

    scenario.mkdir(parents=True)
    shutil.copy(source / "config.yaml", scenario)
    shutil.copy(ROOT / "Snakefile", tmp_path)
    for directory in ("config", "workflow"):
        shutil.copytree(ROOT / directory, tmp_path / directory)

    cmd = ["snakemake", "--configfile", f"tests/{case}/config.yaml", "--use-conda",
           "--cores", str(pytestconfig.getoption("--e2e-cores")), "--printshellcmds"]
    if case == "main":
        dataset = os.getenv("BUSCO_DATASET_PATH")
        if not dataset and os.getenv("TOOLS"):
            dataset = Path(os.environ["TOOLS"]) / "tools/busco_datasets/saccharomycetes_odb12"
        if dataset:
            dataset = Path(dataset).expanduser().resolve()
            cmd.extend(["--config", f"busco_dataset_path={dataset}"])
        if mode == "run" and not (dataset and (dataset / "dataset.cfg").is_file()):
            pytest.fail("Set BUSCO_DATASET_PATH to the local saccharomycetes_odb12 directory")

    def run(log_name, *options):
        log = source / log_name
        print(f"Snakemake log: {log}", flush=True)
        with log.open("w") as stream:
            proc = subprocess.run([*cmd, *options], cwd=tmp_path, stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode:
            pytest.fail(f"Snakemake failed ({log}):\n{log.read_text()[-3000:]}")
        return log

    inputs = scenario / "input"
    if mode == "run":
        lock = (source / "config.yaml").open()
        request.addfinalizer(lock.close)
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            pytest.fail(f"Another {case} run is active")
        destination = source / "results"
        if pytestconfig.getoption("--e2e-clean") and destination.exists():
            # Only full E2E runs create the private input copy.
            if source.is_symlink() or destination.is_symlink() or not (destination / ".input").is_dir():
                pytest.fail(f"Refusing to delete unrecognized E2E results: {destination}")
            shutil.rmtree(destination)
        try:
            destination.mkdir()
        except FileExistsError:
            pytest.fail(f"Move or rename {destination}, or use --e2e-clean to delete previous E2E results")
        print(f"Results: {destination}", flush=True)
        (scenario / "results").symlink_to(destination, target_is_directory=True)
        # Relative FASTA links must survive pytest's temporary directory cleanup.
        inputs = destination / ".input"
        (scenario / "input").symlink_to(inputs, target_is_directory=True)
    shutil.copytree(source / "input", inputs, ignore=ignore_reference_links)
    if mode == "dry-run":
        run("plan.log", "--dry-run")
        return
    run("pipeline.log")
    check_results(case, scenario)
    rerun = run("rerun.log", "--dry-run")
    assert "Nothing to be done" in rerun.read_text(), f"Unexpected rerun: {rerun}"
