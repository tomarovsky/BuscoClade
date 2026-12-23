localrules:
    species_single_copy_ids,
    species_multi_copy_ids,
    common_ids,
    gene_count_report,


rule species_single_copy_ids:  # get single copy ids for each species
    input:
        busco_dir_path / "{species}/busco_sequences/single_copy_busco_sequences",
    output:
        species_ids_dir_path / "single_copy/{species}.ids",
    log:
        std=log_dir_path / "species_ids.{species}.log",
        cluster_log=cluster_log_dir_path / "species_ids.{species}.cluster.log",
        cluster_err=cluster_log_dir_path / "species_ids.{species}.cluster.err",
    benchmark:
        benchmark_dir_path / "species_ids.{species}.benchmark.txt"
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        r"ls -1 -- {input:q} 2> {log.std:q} | grep '\.fna$' | sed 's/\.fna$//' > {output:q}"


rule species_multi_copy_ids:  # get multi copy ids for each species
    input:
        busco_dir_path / "{species}/busco_sequences/multi_copy_busco_sequences",
    output:
        species_ids_dir_path / "multi_copy/{species}.ids",
    log:
        std=log_dir_path / "species_ids.{species}.log",
        cluster_log=cluster_log_dir_path / "species_ids.{species}.cluster.log",
        cluster_err=cluster_log_dir_path / "species_ids.{species}.cluster.err",
    benchmark:
        benchmark_dir_path / "species_ids.{species}.benchmark.txt"
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        r"ls -1 -- {input:q} 2> {log.std:q} | sed -n 's/\.fna$//p' > {output:q}"

rule common_ids:  # get common IDs for all species given config["gene_blacklist"] and split them into files
    input:
        expand(species_ids_dir_path / "single_copy/{species}.ids", species=config["species_list"]),
    output:
        common_ids_dir_path / "common.ids",
    params:
        nfiles=len(config["species_list"]),
    log:
        std=log_dir_path / "common_ids.log",
        cluster_log=cluster_log_dir_path / "common_ids.cluster.log",
        cluster_err=cluster_log_dir_path / "common_ids.cluster.err",
    benchmark:
        benchmark_dir_path / "common_ids.benchmark.txt"
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " cat {input:q} | sort | uniq -c | awk '{{if($1=={params.nfiles}){{print $2}}}}' > {output:q} 2> {log.std:q}; "


rule gene_count_report:  # per-species single-copy counts vs the common set (surfaces gene loss)
    input:
        single_copy=expand(species_ids_dir_path / "single_copy/{species}.ids", species=config["species_list"]),
        multi_copy=expand(species_ids_dir_path / "multi_copy/{species}.ids", species=config["species_list"]),
        common=common_ids_dir_path / "common.ids",
    output:
        main_ids_dir_path / "gene_counts.tsv",
    params:
        single_copy_dir=species_ids_dir_path / "single_copy",
        multi_copy_dir=species_ids_dir_path / "multi_copy",
    log:
        std=log_dir_path / "gene_count_report.log",
        cluster_log=cluster_log_dir_path / "gene_count_report.cluster.log",
        cluster_err=cluster_log_dir_path / "gene_count_report.cluster.err",
    benchmark:
        benchmark_dir_path / "gene_count_report.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " workflow/scripts/gene_count_report.py "
        " --single_copy_dir {params.single_copy_dir:q} "
        " --multi_copy_dir {params.multi_copy_dir:q} "
        " --common {input.common:q} "
        " --output {output:q} "
        " 1> {log.std:q} 2>&1; "


checkpoint merged_sequences:  # get merged sequences by common IDs
    input:
        rules.common_ids.output,
    output:
        directory(merged_sequences_dir_path),
    params:
        single_copy_files=expand(
            busco_dir_path / "{species}/busco_sequences/single_copy_busco_sequences",
            species=species_list_for_raw_alignment if reconstruct_gapaware and reconstruct_map else config["species_list"],
        ),
    log:
        std=log_dir_path / "merged_sequences.log",
        cluster_log=cluster_log_dir_path / "merged_sequences.cluster.log",
        cluster_err=cluster_log_dir_path / "merged_sequences.cluster.err",
    benchmark:
        benchmark_dir_path / "merged_sequences.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " workflow/scripts/merge_common_ids.py -c {input:q} -s {params.single_copy_files:q} -o {output:q} > {log.std:q} 2>&1; "
