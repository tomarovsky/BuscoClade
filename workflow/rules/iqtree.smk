rule iqtree:
    input:
        concat_alignments_dir_path / fasta_filename,
    output:
        iqtree_dir_path / f"{fasta_filename}.bionj",
        iqtree_dir_path / f"{fasta_filename}.ckp.gz",
        iqtree_dir_path / f"{fasta_filename}.iqtree",
        iqtree_dir_path / f"{fasta_filename}.log",
        iqtree_dir_path / f"{fasta_filename}.mldist",
        iqtree_dir_path / f"{fasta_filename}.model.gz",
        iqtree_dir_path / f"{fasta_filename}.treefile",
    params:
        options=shlex.split(config["iqtree_params"]),
        outdir=iqtree_dir_path,
        prefix=fasta_filename,
    log:
        std=log_dir_path / "iqtree.log",
        cluster_log=cluster_log_dir_path / "iqtree.cluster.log",
        cluster_err=cluster_log_dir_path / "iqtree.cluster.err",
    benchmark:
        benchmark_dir_path / "iqtree.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["iqtree_queue"],
        runtime=config["iqtree_time"],
        mem_mb=config["iqtree_mem_mb"],
    threads: config["iqtree_threads"]
    shell:
        " mkdir -p {params.outdir:q}; "
        " iqtree -nt {threads} -s {input:q} --prefix {params.outdir:q}/{params.prefix:q} {params.options:q} 1> {log.std:q} 2>&1; "
