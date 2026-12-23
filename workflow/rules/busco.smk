rule busco_metaeuk:
    wildcard_constraints:
        species=species_pattern(
            [s for s in config["species_list"] if s not in reconstruct_map]
            + reconstructed_refs
        )
    input:
        lambda wc: get_genome_file(wc.species),
    output:
        busco_outdir=directory(busco_dir_path / "{species}"),
        metaeuk_output=directory(busco_dir_path / "{species}/metaeuk_output"),
        single_copy_busco_sequences=directory(busco_dir_path / "{species}/busco_sequences/single_copy_busco_sequences"),
        multi_copy_busco_sequences=directory(busco_dir_path / "{species}/busco_sequences/multi_copy_busco_sequences"),
        summary=busco_dir_path / "{species}/short_summary_{species}.txt",
    params:
        mode=config["busco_mode"],
        busco_dataset_path=config["busco_dataset_path"],
        busco_options=shlex.split(config["busco_options"]),
        output_prefix="{species}",
    log:
        std=(log_dir_path / "busco.{species}.log").resolve(),
        busco_log=(log_dir_path / "busco_log.{species}.log").resolve(),
        cluster_log=cluster_log_dir_path / "busco.{species}.cluster.log",
        cluster_err=cluster_log_dir_path / "busco.{species}.cluster.err",
    benchmark:
        benchmark_dir_path / "busco.{species}.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["busco_queue"],
        runtime=config["busco_time"],
        mem_mb=config["busco_mem_mb"],
    threads: config["busco_threads"]
    shell:
        " mkdir -p {output.busco_outdir:q}; cd {output.busco_outdir:q}; "
        " busco --metaeuk -m {params.mode:q} -i {input:q} -c {threads} -l {params.busco_dataset_path:q} "
        " -o {params.output_prefix:q} {params.busco_options:q} 1> {log.busco_log:q} 2>&1; "
        " mv {params.output_prefix:q}/* ./; "
        " rm -r {params.output_prefix:q}/; "
        " rm -r busco_sequences/; "
        " mv run*/* ./; "
        " rm -r run*; "
        " mv full_table.tsv full_table_{params.output_prefix:q}.tsv; "
        " mv missing_busco_list.tsv missing_busco_list_{params.output_prefix:q}.tsv; "
        " mv short_summary.txt short_summary_{params.output_prefix:q}.txt; "
