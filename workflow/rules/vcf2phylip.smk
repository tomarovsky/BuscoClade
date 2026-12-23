if config.get("vcf2phylip"):

    rule vcf2phylip:
        input:
            vcf_file,
        output:
            concat_alignments_dir_path / fasta_filename,
        params:
            min_samples=min(4, len(config["species_list"])),
        log:
            std=log_dir_path / f"vcf2phylip.{prefix}.log",
            cluster_log=cluster_log_dir_path / f"vcf2phylip.{prefix}.cluster.log",
            cluster_err=cluster_log_dir_path / f"vcf2phylip.{prefix}.cluster.err",
        benchmark:
            benchmark_dir_path / f"vcf2phylip.{prefix}.benchmark.txt",
        conda:
            config["conda"]["buscoclade_main"]["name"] if config["use_existing_envs"]
            else ("../../%s" % config["conda"]["buscoclade_main"]["yaml"]),
        resources:
            slurm_partition=config["processing_queue"],
            runtime=config["processing_time"],
            mem_mb=config["processing_mem_mb"],
        threads: config["processing_threads"],
        shell:
            "python workflow/scripts/vcf2phylip.py -i {input:q} --phylip-disable --fasta "
            "--output-prefix {output:q} --min-samples-locus {params.min_samples} > {log.std:q} 2>&1; "
            "mv -- {output:q}.min{params.min_samples}.fasta {output:q}"
