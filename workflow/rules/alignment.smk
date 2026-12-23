# ---- Gap-aware reconstructed-sequence insertion setup ----
# reconstruct_gapaware and ref_to_reconstructed are expected to be defined in Snakefile:
#   reconstruct_gapaware = config.get("altref_gapaware_insertion", False)
#   ref_to_reconstructed = {ref_prefix: [reconstructed_sp, ...], ...}  (built from reconstruct_map)
#
# In gap-aware mode, merged_sequences/ contains only non-reconstructed species (refs + FASTA
# assemblies). Reconstructed sequences (VCF- or consensus-derived) are inserted into the
# finished alignment afterwards by add_altref_to_alignment.py. In standard mode,
# merged_sequences/ contains all species.
#
# IMPORTANT: input must be a lambda so Snakemake defers file-existence checks
# until after the checkpoint has run. A static Path is evaluated at DAG-build
# time — before merged_sequences/ exists — causing MissingInputException.
def _aligner_input(wildcards):
    checkpoints.merged_sequences.get(**wildcards)
    return str(merged_sequences_dir_path / f"{wildcards.N}.fna")

_aligner_output_dir = (
    pre_altref_alignments_dir_path
    if reconstruct_gapaware and reconstruct_map
    else alignments_dir_path / "fna"
)

# ---- Aligners ----

if config.get("alignment") == "prank":

    def parse_time_to_minutes(time_str):
        return sum(
            int(v) * {"h": 60, "m": 1}.get(u, 1)
            for v, u in re.findall(r"(\d+)([hm]?)", str(time_str))
            if v
        )

    prank_minutes = parse_time_to_minutes(config["prank_time"]) - 15
    if prank_minutes <= 0:
        raise ValueError("prank_time must exceed the 15-minute timeout margin")

    rule prank:
        input:
            _aligner_input,
        output:
            _aligner_output_dir / "{N}.fna",
        params:
            prefix=lambda wildcards, output: output[0][:-4],
            options=shlex.split(config["prank_params"]),
            timeout=f"{prank_minutes}m",
        log:
            std=log_dir_path / "prank.{N}.log",
            cluster_log=cluster_log_dir_path / "prank.{N}.cluster.log",
            cluster_err=cluster_log_dir_path / "prank.{N}.cluster.err",
        benchmark:
            benchmark_dir_path / "prank.{N}.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["alignment_queue"],
            runtime=config["prank_time"],
            mem_mb=config["prank_mem_mb"],
        threads: config["prank_threads"]
        shell:
            r"""
            # PRANK can exit zero on invalid options without writing a new alignment.
            rm -f -- {params.prefix:q}.best.fas
            if timeout --kill-after=5m {params.timeout:q} prank -d={input:q} -o={params.prefix:q} {params.options:q} > {log.std:q} 2>&1; then
                if [ ! -s {params.prefix:q}.best.fas ]; then
                    echo 'PRANK produced no alignment for' {wildcards.N:q} | tee -a {log.std:q} >&2
                    exit 1
                fi
                mv {params.prefix:q}.best.fas {output:q}
            else
                status=$?
                if [ "$status" -ne 124 ]; then
                    echo "PRANK failed (exit $status) for" {wildcards.N:q} | tee -a {log.std:q} >&2
                    exit "$status"
                fi
                echo 'PRANK timed out; skipping' {wildcards.N:q} | tee -a {log.std:q} >&2
                : > {output:q}
            fi
            """

    rule prank_summary:
        input:
            lambda w: expand_fna_from_merged_sequences(w, alignments_dir_path / "fna" / "{N}.fna", busco_blacklist),
        output:
            log_dir_path / "prank_timeouts.txt",
        localrule: True
        run:
            skipped = [Path(path).stem for path in input if Path(path).stat().st_size == 0]
            Path(output[0]).write_text("".join(f"{gene}\n" for gene in skipped))
            print(f"PRANK timeouts: {len(skipped)} of {len(input)} genes. See {output[0]}")


if config["alignment"] == "mafft":

    rule mafft:
        input:
            _aligner_input,
        output:
            _aligner_output_dir / "{N}.fna",
        params:
            options=shlex.split(config["mafft_params"]),
        log:
            std=log_dir_path / "mafft.{N}.log",
            cluster_log=cluster_log_dir_path / "mafft.{N}.cluster.log",
            cluster_err=cluster_log_dir_path / "mafft.{N}.cluster.err",
        benchmark:
            benchmark_dir_path / "mafft.{N}.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["alignment_queue"],
            runtime=config["mafft_time"],
            mem_mb=config["mafft_mem_mb"],
        threads: config["mafft_threads"]
        shell:
            " mafft --thread {threads} {params.options:q} {input:q} > {output:q} 2> {log.std:q}; "


if config["alignment"] == "muscle":

    rule muscle:
        input:
            _aligner_input,
        output:
            _aligner_output_dir / "{N}.fna",
        params:
            options=shlex.split(config["muscle_params"]),
        log:
            std=log_dir_path / "muscle.{N}.log",
            cluster_log=cluster_log_dir_path / "muscle.{N}.cluster.log",
            cluster_err=cluster_log_dir_path / "muscle.{N}.cluster.err",
        benchmark:
            benchmark_dir_path / "muscle.{N}.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["alignment_queue"],
            runtime=config["muscle_time"],
            mem_mb=config["muscle_mem_mb"],
        threads: config["muscle_threads"]
        shell:
            "muscle -align {input:q} -output {output:q} -threads {threads} {params.options:q} > {log.std:q} 2>&1"


# ---- Gap-aware reconstructed-sequence insertion ----
# Active only when altref_gapaware_insertion: True and there are reconstructed species.
# Reads raw alignment (refs + non-reconstructed species), inserts each reconstructed
# sequence by copying gap positions from its corresponding ref, then removes
# references used only as gap templates.

if reconstruct_gapaware and reconstruct_map:

    import json as _json

    _keep_refs = sorted(ref_to_reconstructed.keys() & set(config["species_list"]))

    rule add_altref_to_alignment:
        input:
            raw_aln=pre_altref_alignments_dir_path / "{N}.fna",
            # Declare dependency on all reconstructed busco dirs so Snakemake knows
            # to wait for apply_vcf_to_busco / apply_consensus_to_busco to finish.
            altref_seqs=expand(
                str(busco_dir_path / "{species}/busco_sequences/single_copy_busco_sequences"),
                species=reconstructed_species,
            ),
        output:
            alignments_dir_path / "fna" / "{N}.fna",
        params:
            aligner=config["alignment"],
            busco_dir=str(busco_dir_path),
            ref_to_altrefs=_json.dumps(ref_to_reconstructed),
            keep_refs=["--keep_refs", *_keep_refs] if _keep_refs else [],
        log:
            std=log_dir_path / "add_altref_to_alignment.{N}.log",
            cluster_log=cluster_log_dir_path / "add_altref_to_alignment.{N}.cluster.log",
            cluster_err=cluster_log_dir_path / "add_altref_to_alignment.{N}.cluster.err",
        benchmark:
            benchmark_dir_path / "add_altref_to_alignment.{N}.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["processing_queue"],
            runtime=config["processing_time"],
            mem_mb=config["processing_mem_mb"],
        threads: config["processing_threads"]
        shell:
            " if [ {params.aligner:q} = prank ] && [ ! -s {input.raw_aln:q} ]; then "
            "     cp {input.raw_aln:q} {output:q}; "
            "     exit 0; "
            " fi; "
            " workflow/scripts/add_altref_to_alignment.py "
            " --raw_aln {input.raw_aln:q} "
            " --busco_dir {params.busco_dir:q} "
            " --ref_to_altrefs {params.ref_to_altrefs:q} "
            " --gene_id {wildcards.N:q} "
            " {params.keep_refs:q} "
            " --output {output:q} "
            " 1> {log.std:q} 2>&1; "
