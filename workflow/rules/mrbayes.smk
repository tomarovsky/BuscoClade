rule mrbayes:
    input:
        concat_alignments_dir_path / nexus_filename,
    output:
        mrbayes_dir_path / f"{fasta_filename}.nex.con.tre",
    params:
        mrbayes_path=config["mrbayes_path"],
        output_dir=mrbayes_dir_path,
        options=shlex.split(config["mrbayes_params"]),
    log:
        std=log_dir_path / "mrbayes.log",
        cluster_log=cluster_log_dir_path / "mrbayes.cluster.log",
        cluster_err=cluster_log_dir_path / "mrbayes.cluster.err",
    benchmark:
        benchmark_dir_path / "mrbayes.benchmark.txt"
    resources:
        slurm_partition=config["mrbayes_queue"],
        runtime=config["mrbayes_time"],
        mem_mb=config["mrbayes_mem_mb"],
    threads: config["mrbayes_threads"]
    shell:
        r"""
        mkdir -p {params.output_dir:q}
        ln -srf {input:q} {params.output_dir:q}/
        (
            cd {params.output_dir:q}
            mpirun -np {threads} {params.mrbayes_path:q}/mb-mpi "$(basename {input:q})" {params.options:q}
        ) > {log.std:q} 2>&1
        """


rule mrbayes_convert:
    input:
        mrbayes_dir_path / f"{fasta_filename}.nex.con.tre",
    output:
        mrbayes_dir_path / f"{fasta_filename}.nex.con.tre.nwk",
    log:
        std=log_dir_path / "mrbayes_convert.log",
        cluster_log=cluster_log_dir_path / "mrbayes_convert.cluster.log",
        cluster_err=cluster_log_dir_path / "mrbayes_convert.cluster.err",
    benchmark:
        benchmark_dir_path / "mrbayes_convert.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " gotree reformat newick -i {input:q} -f nexus -o {output:q} > {log.std:q} 2>&1; "
