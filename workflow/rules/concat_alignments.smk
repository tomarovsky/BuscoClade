if config.get("vcf2phylip") != True:

    rule concat_fasta:
        input:
            lambda w: expand_fna_from_merged_sequences(w, filtered_alignments_dir_path / "fna" / "{N}.fna", busco_blacklist=busco_blacklist),
        output:
            concat_alignments_dir_path / fasta_filename,
        params:
            species=config["species_list"],
        log:
            std=log_dir_path / "concat_fasta.log",
            cluster_log=cluster_log_dir_path / "concat_fasta.cluster.log",
            cluster_err=cluster_log_dir_path / "concat_fasta.cluster.err",
        benchmark:
            benchmark_dir_path / "concat_fasta.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["processing_queue"],
            runtime=config["processing_time"],
            mem_mb=config["processing_mem_mb"],
        threads: config["processing_threads"]
        shell:
            """
            workflow/scripts/concat_fasta.py -i {input:q} -o {output:q} --species {params.species:q} 1> {log.std:q} 2>&1
            """


rule concat_nexus:
    input:
        concat_alignments_dir_path / fasta_filename,
    output:
        concat_alignments_dir_path / nexus_filename,
    params:
        block=config["mrbayes_block"],
    log:
        std=log_dir_path / "concat_nexus.log",
        cluster_log=cluster_log_dir_path / "concat_nexus.cluster.log",
        cluster_err=cluster_log_dir_path / "concat_nexus.cluster.err",
    benchmark:
        benchmark_dir_path / "concat_nexus.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " workflow/scripts/fasta_convert.py -i {input:q} -o {output:q} -f nexus --block {params.block:q} 1> {log.std:q} 2>&1; "


rule concat_stockholm:
    input:
        concat_alignments_dir_path / fasta_filename,
    output:
        concat_alignments_dir_path / stockholm_filename,
    log:
        std=log_dir_path / "concat_stockholm.log",
        cluster_log=cluster_log_dir_path / "concat_stockholm.cluster.log",
        cluster_err=cluster_log_dir_path / "concat_stockholm.cluster.err",
    benchmark:
        benchmark_dir_path / "concat_stockholm.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " workflow/scripts/fasta_convert.py -i {input:q} -o {output:q} -f stockholm 1> {log.std:q} 2>&1 "


rule concat_phylip:
    input:
        concat_alignments_dir_path / fasta_filename,
    output:
        phy=concat_alignments_dir_path / phylip_filename,
        map=concat_alignments_dir_path / f"{phylip_filename}.map",
    log:
        std=log_dir_path / "concat_phylip.log",
        cluster_log=cluster_log_dir_path / "concat_phylip.cluster.log",
        cluster_err=cluster_log_dir_path / "concat_phylip.cluster.err",
    benchmark:
        benchmark_dir_path / "concat_phylip.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " workflow/scripts/fasta_convert.py -i {input:q} -o {output.phy:q} -f phylip 1> {log.std:q} 2>&1; "
