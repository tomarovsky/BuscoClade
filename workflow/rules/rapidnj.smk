rule rapidnj:
    input:
        concat_alignments_dir_path / stockholm_filename,
    output:
        tree=rapidnj_dir_path / rapidnj_tree,
        matrix=rapidnj_dir_path / rapidnj_matrix,
    params:
        rapidnj_params=config["rapidnj_params"],
        outdir=rapidnj_dir_path,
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
        " if [ -d {params.outdir} ]; then "
        "   rm -rf {params.outdir}/*; "
        " fi; "
        " mkdir -p {params.outdir}; "
        " rapidnj -i sth -c {threads} {params.rapidnj_params} -o m {input} > {output.matrix} 2> {log.std}; "
        " rapidnj -i sth -c {threads} {params.rapidnj_params} -o t {input} > {output.tree} 2>> {log.std}; "
        " sed -i \"s/'//g\" {output.tree} "
