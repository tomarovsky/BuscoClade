# Usage

BuscoClade can be run either directly with Snakemake or via a pre-built
Apptainer container — see [[Apptainer]] for instructions.

---

## Step 1. Deploy workflow

### Option A: Clone repository

```bash
git clone https://github.com/tomarovsky/BuscoClade.git
```

### Option B: Apptainer container

Pull the latest image and run immediately:

```bash
apptainer pull buscoclade.sif oras://ghcr.io/tomarovsky/buscoclade:latest
```

See [[Apptainer]] for full usage instructions.

---

## Step 2. Prepare input data

### FASTA assemblies

Place genome assemblies into `input/genomes/`. The file prefix is used as the
sample name in the output phylogeny. Supported extensions: `.fasta`, `.fna`,
`.fa`, and their gzipped versions (`.fasta.gz`, `.fna.gz`, `.fa.gz`).

Use ASCII letters, digits, underscores, dots and hyphens for sample and reference
IDs. Start with a letter, digit or underscore. This applies to filename stems,
`species_list` entries and sample IDs in the multi-sample VCF header. Directory
names can contain spaces.

### Reconstructed samples against a reference genome

If you have per-sample VCFs and/or already-reconstructed consensus genomes,
BuscoClade reconstructs their BUSCO ortholog sequences from a reference
genome's BUSCO output — running BUSCO **once** on the reference instead of
once per sample. Two sources share the same reference and the same
substitution-only invariant (which is what makes gap-aware insertion valid):

- **VCF source** (`apply_vcf_to_busco.py`): SNPs from a single-sample VCF are
  applied to the reference BUSCO sequences exon-by-exon. Indels are ignored.
  Samples are named `{sample}.{ref_prefix}.AltRef`.
- **Consensus-FASTA source** (`apply_consensus_to_busco.py`): for an
  already-reconstructed genome that is **coordinate-identical** to the
  reference (identical chromosome names and coordinates, substitutions only —
  no indels, no renaming), the reference's CDS exon regions are sliced
  directly out of the consensus genome. Samples are named
  `{sample}.{ref_prefix}.Consensus`.

Place, per subdirectory under `input/reconstruct/`, one reference FASTA at the
subdirectory top level, plus an optional `vcf/` directory (per-sample
`.vcf.gz`) and/or an optional `fasta/` directory (per-sample consensus
genomes). Each subdirectory is processed independently, which allows
reconstructing against different references in a single run:

```
input/
    genomes/
        Species1.fasta
        Species2.fasta.gz
    reconstruct/
        subdir1/                    # one reference per directory
            reference1.fasta        # reference (BUSCO runs once on it)
            vcf/
                SampleA.vcf.gz      # -> SampleA.reference1.AltRef
                SampleB.vcf.gz
            fasta/
                SampleC.fasta       # -> SampleC.reference1.Consensus
        subdir2/                    # another reference
            reference2.fasta
            fasta/
                SampleD.fasta
```

The subdirectory name is used only for organization — the VCF / FASTA file
prefix determines the sample name in the output phylogeny. No additional
config changes are needed; the pipeline detects subdirectories automatically.
Both `vcf/` and `fasta/` are optional, so a subdirectory can use either source
or both. Because the reference file name becomes `{ref_prefix}` in every
sample name, name it deliberately (e.g. `species_1.fasta` rather than
`reference.species_1.fasta`) for concise tree labels.

Only the `.vcf.gz` suffix is removed. For example, `Sample.1.vcf.gz` and
`Sample.2.vcf.gz` remain distinct. The sample name must match the VCF header.
Each directory containing samples must have exactly one reference FASTA.
Reference prefixes, assembly names and final reconstructed IDs must be unique
across the run. A matching reference symlink from an earlier run is reused.

BUSCO is run once on the reference genome in each subdirectory. The resulting
`single_copy_busco_sequences/` and `metaeuk_output/` are then reused to produce
per-sample ortholog sequences for both sources.

### Multi-sample VCF via vcf2phylip (optional)

With `vcf2phylip: True`, the workflow builds a FASTA alignment directly from a
multi-sample VCF, bypassing BUSCO and sequence alignment. The converter requires
called genotypes in at least four samples per site, or in all samples if the VCF
contains fewer than four. The default output is `results/concat_alignments/concat_alignment.fna`.

This route uses every sample in the VCF header. Do not set `species_list` with
`vcf2phylip: True`; the workflow rejects this combination. To analyze a subset,
provide a VCF containing only the desired samples.

Place exactly one multi-sample `.vcf.gz` file into `input/vcf2phylip/` and
enable the option in the config:

```
input/
    vcf2phylip/
        all_samples.vcf.gz    # exactly one multi-sample VCF
```

```yaml
vcf2phylip: True
```

---

## Step 3. Configure workflow

Modify `config/default.yaml` (recommended: copy it and pass with
`--configfile`). See [[Configuration]] for a full parameter reference.

### Directory structure

Input and output paths are defined in the config. The defaults are:

```yaml
# Input
genome_dir:          "input/genomes/"
reconstruct_dir:     "input/reconstruct/"
vcf2phylip_dir:      "input/vcf2phylip/"

# Output (all under results/)
output_dir:          "results/"
```

It is recommended to leave the directory structure unchanged.

### Resources

Per-tool Slurm/PBS settings: partition (`*_queue`), threads (`*_threads`), memory
in MB (`*_mem_mb`), and runtime (`*_time`). Adjust these to match your cluster
configuration. Note that BUSCO and PRANK are the most time-consuming steps and
may require generous time limits (default: `150h` and `100h` respectively).

---

## Step 4. Execute workflow

Install Snakemake:

```bash
mamba create -c conda-forge -c bioconda -c nodefaults -n snakemake snakemake snakemake-executor-plugin-cluster-generic
mamba activate snakemake
```

Dry run to preview all steps:

```bash
snakemake --configfile config/default.yaml --dry-run
```

To start a local run, set the number of cores and enable Conda:

```bash
snakemake --configfile config/default.yaml --cores 8 --use-conda
```

Snakemake creates the environment automatically. If you set `use_existing_envs: True`,
create `buscoclade_main` in advance. If you already have an environment with MUSCLE 5,
use the YAML below to create a fresh environment with MUSCLE 3 instead:

```bash
conda env create -f workflow/envs/buscoclade_main.yaml
```

### Running on a cluster
 
BuscoClade includes ready-made profiles for Slurm and PBS. Pass `--profile`
instead of `--cores` to submit jobs to the scheduler:
 
```bash
# Slurm
snakemake --profile profile/slurm/ --configfile config/default.yaml
 
# PBS
snakemake --profile profile/pbs/ --configfile config/default.yaml
```
 
Resource allocation (partition, threads, memory, runtime) is configured
per-tool in the config file — see [[Configuration#cluster-resources]].

---

## Step 5. Inspect output

All results are written under `results/` (configurable via `output_dir`):

```
results/
    assembly_stats/
        assembly_stats.csv                         # QuastCore assembly statistics (if quastcore: True)
    busco/
        <Species>/                                 # Per-species BUSCO output
        busco_summaries.tsv                        # BUSCO completeness statistics across all species
        busco_summaries.svg                        # BUSCO summary histogram
    ids/
        species_ids/
            single_copy/<Species>.ids              # Single-copy BUSCO IDs per species
            multi_copy/<Species>.ids               # Multi-copy BUSCO IDs per species
            unique_species_ids.svg                 # Venn diagram of BUSCO ID overlap
        common_ids/
            common.ids                             # BUSCO IDs shared across all species
        merged_sequences/
            <busco_id>.merged.fna                  # Nucleotide sequences merged across species
            <busco_id>.merged.faa                  # Protein sequences merged across species
    alignments/
        raw/fna/
            <busco_id>.merged.fna                  # Per-gene multiple alignments
        filtered/fna/
            <busco_id>.merged.fna                  # Trimmed alignments
        pre_altref/                                # Only if altref_gapaware_insertion: True
    concat_alignments/
        concat_alignment.fna                       # Concatenated supermatrix (FASTA)
        concat_alignment.fna.phy                   # PHYLIP format
        concat_alignment.fna.sth                   # Stockholm format
        concat_alignment.fna.nex                   # NEXUS format
    phylogeny/
        iqtree/
            concat_alignment.fna.treefile          # Maximum-likelihood tree
            concat_alignment.fna.contree           # Consensus tree
            concat_alignment.fna.only_tree.svg             # Tree only
            concat_alignment.fna.only_support_tree.svg     # Tree with bootstrap support values
            concat_alignment.fna.length_and_support_tree.svg  # Tree with branch lengths + support
        astral/
            iqtree_per_fna/
                <busco_id>.merged.fna.treefile     # Per-gene IQ-TREE trees (ASTRAL input)
            concat_alignment.<N>.fna.astral.treefile        # Species tree (N = support threshold)
            concat_alignment.<N>.fna.astral.treefile.svg    # Tree topology
            concat_alignment.<N>.fna.astral.treefile.pp.svg # Posterior probabilities
            concat_alignment.<N>.fna.astral.treefile.q.svg  # Quartet scores
            concat_alignment.<N>.fna.astral.treefile.tsv    # ASTRAL summary table
        rapidnj/
            concat_alignment.fna.rapidnj.treefile  # NJ tree
            concat_alignment.fna.rapidnj.matrix    # Distance matrix
            concat_alignment.fna.only_tree.svg
            concat_alignment.fna.only_support_tree.svg
            concat_alignment.fna.length_and_support_tree.svg
        phylip/
            concat_alignment.fna.phy.treefile      # Raw NJ tree
            concat_alignment.fna.phy.namefix.treefile  # NJ tree with fixed species names
            concat_alignment.fna.only_tree.svg
            concat_alignment.fna.only_support_tree.svg
            concat_alignment.fna.length_and_support_tree.svg
        raxml/
            concat_alignment.fna.raxml.bestTree    # Best-scoring ML tree
            concat_alignment.fna.raxml.treefile    # Best tree with bootstrap support
            concat_alignment.fna.raxml.bestModel   # Substitution model
            concat_alignment.fna.only_tree.svg
            concat_alignment.fna.only_support_tree.svg
            concat_alignment.fna.length_and_support_tree.svg
        mrbayes/                                   # Bayesian inference
    logs/                                          # Per-rule log files
    cluster_logs/                                  # Per-rule cluster log files
    benchmarks/                                    # Runtime and memory benchmarks per rule
```

The primary outputs are the tree files in `results/phylogeny/`. All `.treefile` files are in Newick format and can be opened with [FigTree](https://tree.bio.ed.ac.uk/software/figtree/), [iTOL](https://itol.embl.de/), or any standard tree viewer. Each method also produces three SVG visualizations: tree only (`.only_tree.svg`), tree with support values (`.only_support_tree.svg`), and tree with branch lengths and support (`.length_and_support_tree.svg`).
