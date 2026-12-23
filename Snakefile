from pathlib import Path
import gzip
import os
import re
import shlex

from snakemake.utils import validate


configfile: "config/default.yaml"


# ---- Validate config (types + typo-catching against the schema) ----
validate(config, "workflow/schemas/config.schema.yaml")


# ---- Constants ----
FASTA_EXTENSIONS = [".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa"]
FASTA_PATTERNS = [f"*{ext}" for ext in FASTA_EXTENSIONS]

# ---- Conda environment ----
main_env = (
    config["conda"]["buscoclade_main"]["name"]
    if config["use_existing_envs"]
    else "../../%s" % config["conda"]["buscoclade_main"]["yaml"]
)

# ---- Setup paths ----
# -- Input --
genome_dir_path = Path(config["genome_dir"]).resolve()
reconstruct_dir_path = Path(config["reconstruct_dir"]).resolve()
vcf2phylip_dir_path = Path(config["vcf2phylip_dir"]).resolve()

# -- Output --
output_dir_path = Path(config["output_dir"])

# -- Logs and benchmarks --
log_dir_path = output_dir_path / config["log_dir"]
cluster_log_dir_path = output_dir_path / config["cluster_log_dir"]
benchmark_dir_path = output_dir_path / config["benchmark_dir"]

# ---- Create directories ----
onstart:
    os.makedirs(output_dir_path, exist_ok=True)
    os.makedirs(log_dir_path, exist_ok=True)
    os.makedirs(cluster_log_dir_path, exist_ok=True)
    os.makedirs(benchmark_dir_path, exist_ok=True)

# -- Results --
quastcore_dir_path = output_dir_path / config["quastcore_dir"]
busco_dir_path = output_dir_path / config["busco_dir"]
main_ids_dir_path = output_dir_path / config["main_ids_dir"]
species_ids_dir_path = output_dir_path / config["species_ids_dir"]
common_ids_dir_path = output_dir_path / config["common_ids_dir"]
merged_sequences_dir_path = output_dir_path / config["merged_sequences_dir"]
alignments_dir_path = output_dir_path / config["alignments_dir"]
pre_altref_alignments_dir_path = output_dir_path / config["pre_altref_alignments_dir"]
reconstruct_consensus_dir_path = output_dir_path / config["reconstruct_consensus_dir"]
filtered_alignments_dir_path = output_dir_path / config["filtered_alignments_dir"]
concat_alignments_dir_path = output_dir_path / config["concat_alignments_dir"]
iqtree_dir_path = output_dir_path / config["iqtree_dir"]
mrbayes_dir_path = output_dir_path / config["mrbayes_dir"]
astral_dir_path = output_dir_path / config["astral_dir"]
rapidnj_dir_path = output_dir_path / config["rapidnj_dir"]
phylip_dir_path = output_dir_path / config["phylip_dir"]
raxml_dir_path = output_dir_path / config["raxml_dir"]


# ---- Setup filenames ----
pfx = config["alignment_file_prefix"]
sup = config["nodes_filtration_by_support"]

fasta_filename        = f"{pfx}.fna"
nexus_filename        = f"{pfx}.fna.nex"
phylip_filename       = f"{pfx}.fna.phy"
stockholm_filename    = f"{pfx}.fna.sth"
astral_input_trees    = f"{pfx}.iqtree_per_fna.concat.treefile"
astral_filtered_trees = f"{pfx}.iqtree_per_fna.concat.{sup}.treefile"
astral_tree           = f"{pfx}.{sup}.fna.astral.treefile"
rapidnj_tree          = f"{pfx}.fna.rapidnj.treefile"
rapidnj_matrix        = f"{pfx}.fna.rapidnj.matrix"
phylip_tree           = f"{pfx}.fna.phy.namefix.treefile"
raxml_tree            = f"{pfx}.fna.raxml.treefile"


# ---- Necessary functions ----
def get_fasta_stem(path: Path) -> str:
    """Returns filename stem, correctly handling multi-part extensions like .fna.gz."""
    name = path.name
    for ext in FASTA_EXTENSIONS:
        if name.endswith(ext):
            return name[: -len(ext)]
    return path.stem


def get_fasta_files(directory: Path) -> list[Path]:
    """Returns all FASTA files in a directory, matching all known extensions."""
    seen = set()
    files = []
    for pattern in FASTA_PATTERNS:
        for f in sorted(directory.rglob(pattern)):
            if f.is_file() and f not in seen:
                seen.add(f)
                files.append(f)
    return files


def get_toplevel_fasta_files(directory: Path) -> list[Path]:
    """Returns FASTA files directly inside a directory (non-recursive), matching
    all known extensions. Used to find the reference FASTA at a reconstruct
    subdir's top level without descending into vcf/ or fasta/."""
    seen = set()
    files = []
    for pattern in FASTA_PATTERNS:
        for f in sorted(directory.glob(pattern)):
            if f.is_file() and f not in seen:
                seen.add(f)
                files.append(f)
    return files


def validate_sample_id(name: str, source):
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", name):
        raise ValueError(
            f"Invalid sample ID {name!r} in {source}. Use letters, digits, underscores, "
            "dots or hyphens; start with a letter, digit or underscore."
        )


def discover_busco_inputs(root: Path, genome_dir: Path):
    """
    Index assemblies, references and reconstructed samples by their output IDs.
    Each reconstruction directory holds one reference plus optional samples:

        <subdir>/reference.fasta          -> reference (BUSCO run once on it)
        <subdir>/vcf/<sample>.vcf.gz      -> "{sample}.{ref_prefix}.AltRef"    (source: vcf)
        <subdir>/fasta/<sample>.fasta     -> "{sample}.{ref_prefix}.Consensus" (source: consensus)
    """
    mapping, references, genomes = {}, {}, {}
    sources = {}

    def register(name, path):
        validate_sample_id(name, path)
        if name in sources:
            raise ValueError(f"Conflicting ID '{name}': {sources[name]} and {path}")
        sources[name] = path

    for subdir in sorted(root.glob("*")):
        if not subdir.is_dir():
            continue

        vcfs = sorted((subdir / "vcf").glob("*.vcf.gz"))
        consensus = get_fasta_files(subdir / "fasta")
        if not vcfs and not consensus:
            continue
        refs = get_toplevel_fasta_files(subdir)
        if len(refs) != 1:
            raise ValueError(
                f"Expected one reference FASTA in {subdir} for {(vcfs or consensus)[0]}, "
                f"found {len(refs)}: {', '.join(map(str, refs))}"
            )
        ref = refs[0]
        prefix = get_fasta_stem(ref)
        register(prefix, ref)
        references[prefix] = ref

        for path in vcfs:
            sample = path.name.removesuffix(".vcf.gz")
            name = f"{sample}.{prefix}.AltRef"
            register(name, path)
            mapping[name] = {"source": "vcf", "sample": sample, "ref_prefix": prefix, "vcf": path}

        for path in consensus:
            name = f"{get_fasta_stem(path)}.{prefix}.Consensus"
            register(name, path)
            mapping[name] = {"source": "consensus", "ref_prefix": prefix, "consensus_fasta": path}

    for path in get_fasta_files(genome_dir):
        name = get_fasta_stem(path)
        ref = references.get(name)
        # A previous run may already have linked this exact reference.
        if ref and path == genome_dir / ref.name and path.is_symlink() and path.samefile(ref):
            continue
        register(name, path)
        genomes[name] = path

    return mapping, references, genomes


def species_pattern(names):
    """Match literal sample IDs in Snakemake wildcard constraints."""
    return "|".join(map(re.escape, names)) or "^$"


def get_species_list(reconstructed: list, genome_species: list, refs: list) -> list:
    """
    Merges genome and reconstructed species into a single sorted list.
    Reference genomes are included only if reconstruct_refs_as_species is True.
    """
    all_species = set(reconstructed + genome_species)
    if config.get("reconstruct_refs_as_species"):
        all_species.update(refs)
    return sorted(all_species)


def extract_samples_from_vcf(vcf_file: Path) -> list:
    """Extract sample names from VCF file header."""
    try:
        with gzip.open(vcf_file, "rt") as file:
            for line in file:
                if line.startswith("#CHROM"):
                    parts = line.strip().split("\t")
                    return parts[9:]  # Sample names start at column 10
    except Exception as e:
        raise ValueError(f"Failed to read VCF file {vcf_file}: {e}")

    raise ValueError(f"No header line found in VCF file {vcf_file}")


def load_busco_blacklist(blacklist_path: Path) -> set[str]:
    """Read one BUSCO ID per line, ignoring blanks and comments."""
    try:
        lines = blacklist_path.read_text(encoding="utf-8-sig").splitlines()
    except FileNotFoundError:
        if blacklist_path == Path("input/BUSCO.blacklist"):
            return set()
        raise
    ids = {line.partition("#")[0].strip() for line in lines}
    ids.discard("")
    return ids


def expand_fna_from_merged_sequences(wildcards, template, busco_blacklist=None):
    """Expand fna files from merged sequences."""
    checkpoint_output = checkpoints.merged_sequences.get(**wildcards).output[0]
    N = glob_wildcards(os.path.join(checkpoint_output, "{N}.fna")).N
    print(f"Initial BUSCO count: {len(N)}")
    if busco_blacklist:
        blacklist_set = {f"{s}.merged" for s in busco_blacklist}
        N = [n for n in N if n not in blacklist_set]
    print(f"Final BUSCO count after filtering: {len(N)}")
    return expand(str(template), N=N)


def get_genome_file(species: str) -> Path:
    """
    Returns the genome FASTA path for a given species wildcard.
    - Reconstructed species (VCF- or consensus-derived) are not allowed here —
      BUSCO is not run on them directly.
    - Reference genomes from reconstruct/ are expected as symlinks in genomes/.
    - Regular genome assemblies are looked up directly in genomes/.
    """
    if species in reconstruct_map:
        raise ValueError(f"BUSCO cannot run directly on reconstructed species '{species}'")
    if species in ref_link_source:
        return genome_dir_path / ref_link_source[species].name
    if species in genome_files:
        return genome_files[species]
    raise ValueError(f"No genome file found for species '{species}' in {genome_dir_path}")


def get_all_genome_files() -> list[Path]:
    """Returns genome files for all non-reconstructed species in species_list."""
    return [
        get_genome_file(s)
        for s in config["species_list"]
        if s not in reconstruct_map
    ]


def get_vcf2phylip_outputs() -> list:
    """Returns output files for the vcf2phylip route."""
    files = [concat_alignments_dir_path / fasta_filename]
    if config.get("iqtree"):
        files.append(iqtree_dir_path / f"{fasta_filename}.treefile")
        if config.get("draw_phylotrees"):
            files.append(iqtree_dir_path / f"{fasta_filename}.length_and_support_tree.svg")
    if config.get("rapidnj"):
        files.append(concat_alignments_dir_path / stockholm_filename)
        files.append(rapidnj_dir_path / rapidnj_tree)
        if config.get("draw_phylotrees"):
            files.append(rapidnj_dir_path / f"{fasta_filename}.only_tree.svg")
    if config.get("phylip"):
        files.append(concat_alignments_dir_path / phylip_filename)
        files.append(phylip_dir_path / phylip_tree)
        if config.get("draw_phylotrees"):
            files.append(phylip_dir_path / f"{fasta_filename}.only_tree.svg")
    if config.get("raxml"):
        files.append(raxml_dir_path / raxml_tree)
        if config.get("draw_phylotrees"):
            files.append(raxml_dir_path / f"{fasta_filename}.only_tree.svg")
    return files


def get_busco_outputs() -> list:
    """Returns output files for the main BUSCO-based pipeline route."""
    files = []

    # Ensure BUSCO runs on reference genomes used for reconstruction
    if reconstructed_species:
        files.append(expand(busco_dir_path / "{species}/short_summary_{species}.txt", species=reconstructed_refs))

    files += [
        expand(busco_dir_path / "{species}/short_summary_{species}.txt", species=config["species_list"]),
        lambda w: expand_fna_from_merged_sequences(w, merged_sequences_dir_path / "{N}.fna", busco_blacklist=busco_blacklist),
        species_ids_dir_path / "unique_species_ids.svg",
        main_ids_dir_path / "gene_counts.tsv",
        busco_dir_path / "busco_summaries.svg",
    ]

    if config.get("quastcore") and get_all_genome_files():
        files.append(quastcore_dir_path / "assembly_stats.csv")

    if config.get("alignment"):
        if config["alignment"] == "prank":
            files.append(log_dir_path / "prank_timeouts.txt")
        else:
            files.append(lambda w: expand_fna_from_merged_sequences(
                w, alignments_dir_path / "fna" / "{N}.fna", busco_blacklist=busco_blacklist
            ))
        if config.get("filtration"):
            files += [
                lambda w: expand_fna_from_merged_sequences(
                    w, filtered_alignments_dir_path / "fna" / "{N}.fna", busco_blacklist=busco_blacklist
                ),
                concat_alignments_dir_path / fasta_filename,
            ]
            if config.get("iqtree"):
                files.append(iqtree_dir_path / f"{fasta_filename}.treefile")
                if config.get("draw_phylotrees"):
                    files.append(iqtree_dir_path / f"{fasta_filename}.length_and_support_tree.svg")
            if config.get("astral"):
                files.append(astral_dir_path / astral_tree)
                if config.get("draw_phylotrees"):
                    files.append(astral_dir_path / f"{astral_tree}.svg")
            if config.get("rapidnj"):
                files.append(concat_alignments_dir_path / stockholm_filename)
                files.append(rapidnj_dir_path / rapidnj_tree)
                if config.get("draw_phylotrees"):
                    files.append(rapidnj_dir_path / f"{fasta_filename}.only_tree.svg")
            if config.get("phylip"):
                files.append(concat_alignments_dir_path / phylip_filename)
                files.append(phylip_dir_path / phylip_tree)
                if config.get("draw_phylotrees"):
                    files.append(phylip_dir_path / f"{fasta_filename}.only_tree.svg")
            if config.get("raxml"):
                files.append(raxml_dir_path / raxml_tree)
                if config.get("draw_phylotrees"):
                    files.append(raxml_dir_path / f"{fasta_filename}.only_tree.svg")
            if config.get("mrbayes"):
                files.append(concat_alignments_dir_path / nexus_filename)
                files.append(mrbayes_dir_path / f"{fasta_filename}.nex.con.tre.nwk")

    return files


# ---- Input data ----
# reconstruct_map holds both reconstruction sources under one reference:
#   source == "vcf"       -> reconstructed via apply_vcf_to_busco (SNPs from a VCF)
#   source == "consensus" -> reconstructed via apply_consensus_to_busco (already-built FASTA)
if config.get("vcf2phylip"):
    reconstruct_map, ref_link_source, genome_files = {}, {}, {}
else:
    reconstruct_map, ref_link_source, genome_files = discover_busco_inputs(reconstruct_dir_path, genome_dir_path)
    if "species_list" in config:
        selected = set(config["species_list"])
        reconstruct_map = {s: info for s, info in reconstruct_map.items() if s in selected}
        templates = {info["ref_prefix"] for info in reconstruct_map.values()}
        ref_link_source = {r: path for r, path in ref_link_source.items() if r in selected or r in templates}

reconstructed_species = list(reconstruct_map)
reconstructed_refs   = sorted(ref_link_source)
vcf_species          = [s for s, v in reconstruct_map.items() if v["source"] == "vcf"]
consensus_species    = [s for s, v in reconstruct_map.items() if v["source"] == "consensus"]

# ---- Gap-aware reconstructed-sequence insertion ----
reconstruct_gapaware = config.get("altref_gapaware_insertion", False)

# ref_prefix → [reconstructed_sp1, ...]  (used in alignment.smk; both sources)
ref_to_reconstructed = {}
for _sp, _info in reconstruct_map.items():
    ref_to_reconstructed.setdefault(_info["ref_prefix"], []).append(_sp)

# The reference is symlinked into genomes/ under its ORIGINAL basename (keeping the
# extension, including .gz) so BUSCO treats it exactly like a native genome assembly.
# Naming the link "{ref_prefix}.fasta" for a gzipped reference would hand BUSCO gzip
# bytes under a .fasta name and crash it.
ref_link_source_by_basename = {src.name: src for src in ref_link_source.values()}
ref_link_basenames = sorted(ref_link_source_by_basename)

genome_species = sorted(genome_files)

# ---- Species list ----
if config.get("vcf2phylip"):
    vcf_files = sorted(p for p in vcf2phylip_dir_path.rglob("*.vcf.gz") if p.is_file())
    if len(vcf_files) != 1:
        raise ValueError(
            f"vcf2phylip requires exactly one VCF in {vcf2phylip_dir_path}, "
            f"found {len(vcf_files)}: {vcf_files}"
        )
    if "species_list" in config:
        raise ValueError(
            "vcf2phylip does not support species_list. Remove species_list and "
            "provide a VCF containing only the samples to analyze."
        )
    vcf_file = vcf_files[0]
    prefix = vcf_file.name.removesuffix(".vcf.gz")
    config["species_list"] = extract_samples_from_vcf(vcf_file)
elif "species_list" not in config:
    config["species_list"] = get_species_list(reconstructed_species, genome_species, reconstructed_refs)

for _species in config["species_list"]:
    validate_sample_id(_species, vcf_file if config.get("vcf2phylip") else "species_list")
print("Species list:", config["species_list"])


# Species without reconstructed samples for raw alignment (refs stay — gaps are
# projected onto them). In gap-aware mode reconstructed samples are inserted after
# alignment, so only refs + non-reconstructed species go into the aligner input.
species_list_for_raw_alignment = (
    sorted(
        {s for s in config["species_list"] if s not in reconstruct_map}
        | set(reconstructed_refs)  # refs are always needed as gap templates
    )
    if reconstruct_gapaware and reconstruct_map
    else config["species_list"]
)

# ---- BUSCO blacklist ----
busco_blacklist = None
if not config.get("vcf2phylip") and config.get("busco_blacklist"):
    busco_blacklist = load_busco_blacklist(Path(config["busco_blacklist"]))


# ---- "All" rule ----
localrules:
    all,


rule all:
    input:
        get_vcf2phylip_outputs() if config.get("vcf2phylip") else get_busco_outputs(),


# ---- Load rules ----
include: "workflow/rules/reconstruct.smk"
include: "workflow/rules/quastcore.smk"
include: "workflow/rules/busco.smk"
include: "workflow/rules/common_ids.smk"
include: "workflow/rules/alignment.smk"
include: "workflow/rules/filtration.smk"
include: "workflow/rules/concat_alignments.smk"
include: "workflow/rules/iqtree.smk"
include: "workflow/rules/mrbayes.smk"
include: "workflow/rules/visualization.smk"
include: "workflow/rules/astral.smk"
include: "workflow/rules/rapidnj.smk"
include: "workflow/rules/phylip.smk"
include: "workflow/rules/raxml.smk"
include: "workflow/rules/vcf2phylip.smk"
