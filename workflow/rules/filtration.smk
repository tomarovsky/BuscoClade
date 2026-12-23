if config.get("filtration") == "gblocks":

    rule gblocks:
        input:
            alignments_dir_path / "fna" / "{N}.fna",
        output:
            filtered_alignments_dir_path / "fna" / "{N}.fna",
        params:
            outdir=filtered_alignments_dir_path / "fna",
            options=shlex.split(config["gblocks_params"]),
        log:
            std=log_dir_path / "gblocks.{N}.log",
            cluster_log=cluster_log_dir_path / "gblocks.{N}.cluster.log",
            cluster_err=cluster_log_dir_path / "gblocks.{N}.cluster.err",
        benchmark:
            benchmark_dir_path / "gblocks.{N}.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["filtration_queue"],
            runtime=config["gblocks_time"],
            mem_mb=config["gblocks_mem_mb"],
        threads: config["gblocks_threads"]
        shell:
            " if [ -s {input:q} ]; then "
            "     mkdir -p {params.outdir:q}; set +e; "
            "     Gblocks {input:q} {params.options:q} 1> {log.std:q} 2>&1; "
            "     rm -f {input:q}-gb.htm; mv {input:q}-gb {output:q}; "
            " else "
            "     echo 'Skipping Gblocks for' {wildcards.N:q}': empty input' > {log.std:q}; "
            "     cp {input:q} {output:q}; "
            " fi "


if config.get("filtration") == "trimal":

    rule trimal:
        input:
            alignments_dir_path / "fna" / "{N}.fna",
        output:
            filtered_alignments_dir_path / "fna" / "{N}.fna",
        params:
            prefix=lambda wildcards, output: output[0][:-4],
            options=shlex.split(config["trimal_params"]),
        log:
            std=log_dir_path / "trimal.{N}.log",
            cluster_log=cluster_log_dir_path / "trimal.{N}.cluster.log",
            cluster_err=cluster_log_dir_path / "trimal.{N}.cluster.err",
        benchmark:
            benchmark_dir_path / "trimal.{N}.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["filtration_queue"],
            runtime=config["trimal_time"],
            mem_mb=config["trimal_mem_mb"],
        threads: config["trimal_threads"]
        shell:
            " if [ -s {input:q} ]; then "
            "     trimal -in {input:q} -out {params.prefix:q} {params.options:q} > {log.std:q} 2>&1; "
            "     trimal -in {params.prefix:q} -out {output:q} -nogaps >> {log.std:q} 2>&1; "
            "     rm {params.prefix:q} >> {log.std:q} 2>&1; "
            " else "
            "     echo 'Skipping trimal for' {wildcards.N:q}': empty input' > {log.std:q}; "
            "     cp {input:q} {output:q}; "
            " fi "


if config.get("filtration") == "clipkit":

    rule clipkit:
        input:
            alignments_dir_path / "fna" / "{N}.fna",
        output:
            filtered_alignments_dir_path / "fna" / "{N}.fna",
        params:
            options=shlex.split(config["clipkit_params"]),
        log:
            std=log_dir_path / "clipkit.{N}.log",
            cluster_log=cluster_log_dir_path / "clipkit.{N}.cluster.log",
            cluster_err=cluster_log_dir_path / "clipkit.{N}.cluster.err",
        benchmark:
            benchmark_dir_path / "clipkit.{N}.benchmark.txt"
        conda:
            main_env
        resources:
            slurm_partition=config["filtration_queue"],
            runtime=config["clipkit_time"],
            mem_mb=config["clipkit_mem_mb"],
        threads: config["clipkit_threads"]
        shell:
            " if [ -s {input:q} ]; then "
            "     clipkit {input:q} --output {output:q} --threads {threads} {params.options:q} > {log.std:q} 2>&1; "
            " else "
            "     echo 'Skipping clipkit for' {wildcards.N:q}': empty input' > {log.std:q}; "
            "     cp {input:q} {output:q}; "
            " fi "
