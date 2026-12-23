localrules:
    phylip_tree_namefix,


rule phylip_dnadist:
    input:
        concat_alignments_dir_path / phylip_filename,
    output:
        dnadist=phylip_dir_path / f"{phylip_filename}.dnadist",
    params:
        dnadist_params=config["phylip_dnadist_params"],
    log:
        std=log_dir_path / "phylip_dnadist.log",
        cluster_log=cluster_log_dir_path / "phylip_dnadist.cluster.log",
        cluster_err=cluster_log_dir_path / "phylip_dnadist.cluster.err",
    benchmark:
        benchmark_dir_path / "phylip_dnadist.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["phylip_queue"],
        runtime=config["phylip_time"],
        mem_mb=config["phylip_mem_mb"],
    threads: config["phylip_threads"]
    shell:
        r"""
        work=$(mktemp -d)
        trap 'rm -rf -- "$work"' EXIT
        ln -s "$(realpath {input:q})" "$work/infile"
        (cd "$work" && printf '%bY\n' {params.dnadist_params:q} | dnadist) > {log.std:q} 2>&1
        mv "$work/outfile" {output.dnadist:q}
        """


rule phylip_neighbor:
    input:
        phylip_dir_path / f"{phylip_filename}.dnadist",
    output:
        treefile=phylip_dir_path / f"{phylip_filename}.treefile",
        outfile=phylip_dir_path / f"{phylip_filename}.outfile",
    params:
        neighbor_params=config["phylip_neighbor_params"],
    log:
        std=log_dir_path / "phylip_neighbor.log",
        cluster_log=cluster_log_dir_path / "phylip_neighbor.cluster.log",
        cluster_err=cluster_log_dir_path / "phylip_neighbor.cluster.err",
    benchmark:
        benchmark_dir_path / "phylip_neighbor.benchmark.txt"
    conda:
        main_env
    resources:
        slurm_partition=config["phylip_queue"],
        runtime=config["phylip_time"],
        mem_mb=config["phylip_mem_mb"],
    threads: config["phylip_threads"]
    shell:
        r"""
        work=$(mktemp -d)
        trap 'rm -rf -- "$work"' EXIT
        ln -s "$(realpath {input:q})" "$work/infile"
        (cd "$work" && printf '%bY\n' {params.neighbor_params:q} | neighbor) > {log.std:q} 2>&1
        mv "$work/outfile" {output.outfile:q}
        mv "$work/outtree" {output.treefile:q}
        """


rule phylip_tree_namefix:
    input:
        phy=phylip_dir_path / f"{phylip_filename}.treefile",
        map=concat_alignments_dir_path / f"{phylip_filename}.map",
    output:
        phylip_dir_path / phylip_tree,
    log:
        std=log_dir_path / "phylip_tree_namefix.log",
        cluster_log=cluster_log_dir_path / "phylip_tree_namefix.cluster.log",
        cluster_err=cluster_log_dir_path / "phylip_tree_namefix.cluster.err",
    benchmark:
        benchmark_dir_path / "phylip_tree_namefix.benchmark.txt"
    resources:
        slurm_partition=config["processing_queue"],
        runtime=config["processing_time"],
        mem_mb=config["processing_mem_mb"],
    threads: config["processing_threads"]
    shell:
        " workflow/scripts/phylip_tree_namefix.py -i {input.phy:q} -m {input.map:q} -o {output:q} > {log.std:q} 2>&1; "
