rule rapidnj:
    input:
        concat_alignments_dir_path / stockholm_filename,
    output:
        tree=rapidnj_dir_path / rapidnj_tree,
        matrix=rapidnj_dir_path / rapidnj_matrix,
    params:
        rapidnj_params=shlex.split(config["rapidnj_params"]),
    log:
        std=log_dir_path / "rapidnj_tree.log",
        cluster_log=cluster_log_dir_path / "rapidnj_tree.cluster.log",
        cluster_err=cluster_log_dir_path / "rapidnj_tree.cluster.err",
    benchmark:
        benchmark_dir_path / "rapidnj_tree.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["rapidnj_queue"],
        runtime=config["rapidnj_time"],
        mem_mb=config["rapidnj_mem_mb"],
    threads: config["rapidnj_threads"]
    shell:
        " rapidnj -i sth -c {threads} {params.rapidnj_params:q} -o m {input:q} > {output.matrix:q} 2> {log.std:q}; "
        " rapidnj -i sth -c {threads} {params.rapidnj_params:q} -o t {input:q} > {output.tree:q} 2>> {log.std:q}; "
        " sed -i \"s/'//g\" {output.tree:q} "
