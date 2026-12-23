rule iqtree_per_fna:
    input:
        filtered_alignments_dir_path / "fna" / "{N}.fna",
    output:
        astral_dir_path / "iqtree_per_fna" / "{N}.fna.bionj",
        astral_dir_path / "iqtree_per_fna" / "{N}.fna.ckp.gz",
        astral_dir_path / "iqtree_per_fna" / "{N}.fna.iqtree",
        astral_dir_path / "iqtree_per_fna" / "{N}.fna.log",
        astral_dir_path / "iqtree_per_fna" / "{N}.fna.mldist",
        astral_dir_path / "iqtree_per_fna" / "{N}.fna.model.gz",
        astral_dir_path / "iqtree_per_fna" / "{N}.fna.treefile",
    params:
        options=shlex.split(config["iqtree_per_fna_params"]),
        outdir=astral_dir_path / "iqtree_per_fna",
        prefix=lambda wildcards, output: output[0][:-6],
    log:
        std=log_dir_path / "iqtree_per_fna.{N}.log",
        cluster_log=cluster_log_dir_path / "iqtree_per_fna.{N}.cluster.log",
        cluster_err=cluster_log_dir_path / "iqtree_per_fna.{N}.cluster.err",
    benchmark:
        benchmark_dir_path / "iqtree_per_fna.{N}.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["astral_queue"],
        runtime=config["iqtree_per_fna_time"],
        mem_mb=config["iqtree_per_fna_mem_mb"],
    threads: config["iqtree_per_fna_threads"]
    shell:
        " mkdir -p {params.outdir:q}; "
        " if [ -s {input:q} ]; then "
        "     iqtree -nt {threads} -s {input:q} --prefix {params.prefix:q} {params.options:q} > {log.std:q} 2>&1; "
        " else "
        "     echo 'Skipping iqtree for' {wildcards.N:q}': empty input' > {log.std:q}; "
        "     touch {output:q}; "
        " fi "


rule concat_newick_files:
    input:
        lambda w: expand_fna_from_merged_sequences(w, astral_dir_path / "iqtree_per_fna" / "{N}.fna.treefile", busco_blacklist=busco_blacklist),
    output:
        astral_dir_path / astral_input_trees,
    log:
        std=log_dir_path / "concat_newick_files.log",
        cluster_log=cluster_log_dir_path / "concat_newick_files.cluster.log",
        cluster_err=cluster_log_dir_path / "concat_newick_files.cluster.err",
    benchmark:
        benchmark_dir_path / "concat_newick_files.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " cat {input:q} > {output:q} 2> {log.std:q}; "


rule nodes_filtration_by_support:
    input:
        astral_dir_path / astral_input_trees,
    output:
        astral_dir_path / astral_filtered_trees,
    params:
        support=config["nodes_filtration_by_support"],
    log:
        std=log_dir_path / "nodes_filtration_by_support.log",
        cluster_log=cluster_log_dir_path / "nodes_filtration_by_support.cluster.log",
        cluster_err=cluster_log_dir_path / "nodes_filtration_by_support.cluster.err",
    benchmark:
        benchmark_dir_path / "nodes_filtration_by_support.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " nw_ed {input:q} 'i & b<{params.support}' o > {output:q} 2> {log.std:q}; "


rule astral_tree:
    input:
        astral_dir_path / astral_filtered_trees,
    output:
        astral_dir_path / astral_tree,
    params:
        options=shlex.split(config["astral_params"]),
    log:
        std=log_dir_path / "astral_tree.log",
        cluster_log=cluster_log_dir_path / "astral_tree.cluster.log",
        cluster_err=cluster_log_dir_path / "astral_tree.cluster.err",
    benchmark:
        benchmark_dir_path / "astral_tree.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["astral_queue"],
        runtime=config["astral_time"],
        mem_mb=config["astral_mem_mb"],
    threads: config["astral_threads"]
    shell:
        " astral4 -t {threads} -o {output:q} {params.options:q} {input:q} 1> {log.std:q} 2>&1"
