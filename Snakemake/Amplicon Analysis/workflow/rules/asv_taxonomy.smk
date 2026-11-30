# Step 5: ASVs (vsearch clustering + consensus). Taxonomy (step 6) is in taxonomy.smk
#
# Nanopore reads are too error-prone for exact-sequence denoising (UNOISE/DADA2-style),
# because almost no two reads are identical. Instead: cluster reads, build a consensus
# per cluster, remove chimeras, then map reads back to the consensus sequences.


rule sample_fasta:
    """FASTQ -> FASTA (vsearch is strict about FASTQ quality ranges; ONT can exceed them)."""
    input:
        "results/04_qfilter/{sample}.fastq.gz",
    output:
        temp("results/05_asv/fasta/{sample}.fasta"),
    params:
        px=pixi("asv"),
    threads: 2
    shell:
        "{params.px} seqkit fq2fa -j {threads} {input} -o {output}"


rule pool_fasta:
    input:
        expand("results/05_asv/fasta/{sample}.fasta", sample=SAMPLES),
    output:
        temp("results/05_asv/pooled.fasta"),
    shell:
        "cat {input} > {output}"


rule cluster_reads:
    """Cluster pooled reads and write one consensus sequence per cluster."""
    input:
        "results/05_asv/pooled.fasta",
    output:
        consensus=temp("results/05_asv/cluster_consensus.fasta"),
        uc=temp("results/05_asv/clusters.uc"),
    params:
        id=config["cluster_id"],
        px=pixi("asv"),
    threads: 8
    log:
        "logs/asv/cluster_reads.log",
    shell:
        "{params.px} vsearch --cluster_fast {input} --id {params.id} --strand both "
        "--consout {output.consensus} --uc {output.uc} "
        "--centroids /dev/null --threads {threads} > {log} 2>&1"


rule finalize_asvs:
    """Merge near-identical consensus sequences, size-filter, remove chimeras, name ASV_1, ASV_2, ..."""
    input:
        "results/05_asv/cluster_consensus.fasta",
    output:
        fasta="results/05_asv/asv_sequences_all.fasta",
        sized=temp("results/05_asv/consensus_sized.fasta"),
        merged=temp("results/05_asv/consensus_merged.fasta"),
        sorted=temp("results/05_asv/consensus_sorted.fasta"),
        nochim=temp("results/05_asv/consensus_nochim.fasta"),
    params:
        merge_id=config["merge_id"],
        min_size=config["min_cluster_size"],
        px_asv=pixi("asv"),
        px_py=pixi("analysis"),
        script=SCRIPTS / "consensus_to_sized_fasta.py",
    threads: 4
    log:
        "logs/asv/finalize_asvs.log",
    shell:
        r"""
        {params.px_py} python {params.script} --in {input} --out {output.sized} > {log} 2>&1
        {params.px_asv} vsearch --cluster_size {output.sized} --id {params.merge_id} --strand both \
            --sizein --sizeout --centroids {output.merged} --threads {threads} >> {log} 2>&1
        {params.px_asv} vsearch --sortbysize {output.merged} --output {output.sorted} \
            --sizein --sizeout --minsize {params.min_size} >> {log} 2>&1
        {params.px_asv} vsearch --uchime3_denovo {output.sorted} --nonchimeras {output.nochim} \
            --sizein --sizeout >> {log} 2>&1
        {params.px_asv} vsearch --fastx_filter {output.nochim} --relabel ASV_ \
            --sizein --sizeout --fastaout {output.fasta} >> {log} 2>&1
        """


rule asv_filter:
    """Open-reading-frame check for protein-coding markers (COI); optionally drops ASVs without one.
    For other markers it passes everything through and reports `not_applicable`."""
    input:
        "results/05_asv/asv_sequences_all.fasta",
    output:
        fasta="results/05_asv/asv_sequences.fasta",
        report="results/05_asv/asv_orf.tsv",
    params:
        code=int(config["genetic_code"] or 0),
        mode=str(config["coding_filter"]).lower(),
        px=pixi("analysis"),
        script=SCRIPTS / "orf_filter.py",
    log:
        "logs/asv/asv_filter.log",
    shell:
        "{params.px} python {params.script} --in {input} --out {output.fasta} --report {output.report} "
        "--genetic-code {params.code} --mode {params.mode} > {log} 2>&1"


rule map_reads_to_asvs:
    """Assign each read of a sample to its best-matching ASV (one hit per read)."""
    input:
        reads="results/05_asv/fasta/{sample}.fasta",
        asvs="results/05_asv/asv_sequences.fasta",
    output:
        temp("results/05_asv/hits/{sample}.tsv"),
    params:
        id=config["map_id"],
        px=pixi("asv"),
    threads: 4
    log:
        "logs/asv/map_{sample}.log",
    shell:
        "{params.px} vsearch --usearch_global {input.reads} --db {input.asvs} "
        "--id {params.id} --strand both --top_hits_only --maxaccepts 4 --maxrejects 64 "
        "--userout {output} --userfields query+target+id --threads {threads} > {log} 2>&1"


rule asv_table:
    """ASV x sample read-count table."""
    input:
        asvs="results/05_asv/asv_sequences.fasta",
        hits=expand("results/05_asv/hits/{sample}.tsv", sample=SAMPLES),
    output:
        "results/05_asv/asv_table.tsv",
    params:
        samples=SAMPLES,
        # ASVs that end up with almost no reads once reads are mapped to their best match (e.g. mixed clusters)
        min_reads=int(config.get("min_asv_reads") if config.get("min_asv_reads") not in (None, "") else config["min_cluster_size"]),
        px=pixi("analysis"),
        script=SCRIPTS / "build_asv_table.py",
    shell:
        "{params.px} python {params.script} --asvs {input.asvs} "
        "--samples {params.samples} --hits {input.hits} --min-reads {params.min_reads} --out {output}"
