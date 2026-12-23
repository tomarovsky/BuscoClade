rule raxml:
    input:
        concat_alignments_dir_path / fasta_filename
    output:
        bestTree=raxml_dir_path / f"{fasta_filename}.raxml.bestTree",
        log=raxml_dir_path / f"{fasta_filename}.raxml.log",
        rba=raxml_dir_path / f"{fasta_filename}.raxml.rba",
        treefile=raxml_dir_path / f"{fasta_filename}.raxml.treefile",
    params:
        support=raxml_dir_path / f"{fasta_filename}.raxml.support",
        options=shlex.split(config["raxml_params"]),
        prefix=raxml_dir_path / fasta_filename,
    log:
        std=log_dir_path / "raxml.log",
        cluster_log=cluster_log_dir_path / "raxml.cluster.log",
        cluster_err=cluster_log_dir_path / "raxml.cluster.err",
    benchmark:
        benchmark_dir_path / "raxml.benchmark.txt",
    conda:
        main_env
    resources:
        slurm_partition=config["raxml_queue"],
        runtime=config["raxml_time"],
        mem_mb=config["raxml_mem_mb"],
    threads: config["raxml_threads"],
    shell:
        """
        raxml-ng --redo --threads {threads} --all --msa {input:q} --prefix {params.prefix:q} {params.options:q} > {log.std:q} 2>&1
        mv {params.support:q} {output.treefile:q}
        """
