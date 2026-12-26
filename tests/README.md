# Running BuscoClade tests

Run all commands from the **repository root** on Linux. For a fresh checkout,
start with the unit and integration suites. Full workflows are local and opt-in.

## 1. Set up the test environment

```bash
# Create once. Skip this command if the environment already exists.
conda env create -f tests/environment.yaml
conda activate buscoclade-tests
```

## 2. Run the standard suites

```bash
# Both suites, as in CI
python -m pytest -q -rs tests/unit tests/integration

# One suite at a time
python -m pytest -v -rs tests/unit
python -m pytest -v -rs tests/integration

# One integration test file
python -m pytest -v -rs tests/integration/test_sample_ids.py
```

[Unit tests](unit/README.md) exercise Python helpers. Integration tests run
selected Snakemake rules and external tools on small synthetic inputs. Neither
suite needs a BUSCO dataset or a cluster. `-rs` lists reasons for skipped tests;
check these before treating a run as complete.

## 3. Plan a local end-to-end run

Both scenarios include their input files and `config.yaml` in Git. No separate
fixture download is needed. The expected sample IDs are listed in
[test_pipeline.py](e2e/test_pipeline.py). The offline BUSCO dataset is not bundled.

| Scenario | Local files | Expected alignment |
| --- | --- | --- |
| [main](main/config.yaml) | `tests/main/input/` with `genomes/`, `reconstruct/` and `BUSCO.blacklist` | 5 genomes, 4 VCF reconstructions and 2 consensus reconstructions |
| [vcf2phylip](vcf2phylip/config.yaml) | `tests/vcf2phylip/input/vcf2phylip/multisample.vcf.gz` | 5 VCF samples |

These are the project's original manual test fixtures. `main` exercises two
references, each with two single-sample VCFs. The first reference also has two
consensus FASTAs. The direct VCF scenario bypasses BUSCO. Snakemake creates
missing indexes and reference links in an isolated working copy.

```bash
# Plan both scenarios, or select just one with -k
python -m pytest tests/e2e -vs --e2e=dry-run
python -m pytest tests/e2e -vs --e2e=dry-run -k vcf2phylip
```

A dry run checks the initial Snakemake job graph. It does not execute tools,
validate results or resolve all jobs downstream of checkpoints. Without an
explicit `--e2e` mode, pytest skips these tests. They do not run in CI.

## 4. Run complete workflows locally

Both scenarios use `use_existing_envs: true`. Create the named workflow
environment once if missing, but keep `buscoclade-tests` active for pytest.
Snakemake activates `buscoclade_main` for the rules that need it.

```bash
conda env create -f workflow/envs/buscoclade_main.yaml
conda env list
```

Start with the direct VCF route. It needs no BUSCO dataset:

```bash
python -m pytest tests/e2e -vs --e2e=run -k vcf2phylip
```

For `main`, point to the unpacked offline dataset directory containing
`dataset.cfg`. If `BUSCO_DATASET_PATH` is unset, the test looks under
`$TOOLS/tools/busco_datasets/saccharomycetes_odb12`.

```bash
export BUSCO_DATASET_PATH=/path/to/saccharomycetes_odb12
python -m pytest tests/e2e -vs --e2e=run -k main

# Alternatively, run both with a local limit of four cores (default: eight)
python -m pytest tests/e2e -vs --e2e=run --e2e-cores=4
```

Each run starts with a fresh copy of the inputs, not previous `results/`.
The tests check alignment length and sample IDs, Newick tree leaves and SVGs.
`main` also checks BUSCO summaries and filtered gene IDs against the blacklist.
A final dry run checks that Snakemake would not repeat completed jobs.

Full runs write directly to `tests/main/results/` or `tests/vcf2phylip/results/`
from the start. Partial results remain there if a run fails. Keep the hidden
`.input/` working copy inside `results/` so relative FASTA links stay valid.
Existing results are protected by default. Move them aside to keep them, or
use `--e2e-clean` to permanently delete the selected scenario's entire `results/`
before starting from scratch:

```bash
python -m pytest tests/e2e -vs --e2e=run --e2e-clean -k main
python -m pytest tests/e2e -vs --e2e=run --e2e-clean -k vcf2phylip
```

Without `-k`, both scenarios are selected. Cleanup requires the `.input/` working
copy and refuses symlinked results. Dry runs never clean `results/`.

## 5. Inspect a failure

Snakemake writes logs next to `results/` in `tests/main/` or `tests/vcf2phylip/`.
`-s` prints the absolute path as each step starts:

- `plan.log` — the initial dry run, if selected.
- `pipeline.log` — full execution, including shell commands.
- `rerun.log` — the final dry run after output checks pass.

Each step replaces its own log when it starts.
Individual tool logs persist in `tests/<scenario>/results/logs/` in the repository.
To stop at the first failure, add `-x`.
