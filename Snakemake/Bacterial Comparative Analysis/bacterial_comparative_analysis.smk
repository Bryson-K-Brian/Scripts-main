import os
from pathlib import Path

configfile: "config.yaml"

annotation_dir = config["annotation_dir"]
threads = config["threads"]
lineage = config["busco_lineage"]

SAMPLES = [f.stem for f in Path(annotation_dir).glob("*.fna")]

def fna(sample):
    return f"{annotation_dir}/{sample}.fna"

def gff(sample):
    return f"{annotation_dir}/{sample}.gff"

rule all:
    input:
        "workflow_report.html",
        "dag.svg",
        "plots/snp_distance_matrix.png",
        expand("mlst/{sample}_mlst.tsv", sample=SAMPLES),
        expand("busco/{sample}/short_summary.specific.{lineage}.txt", sample=SAMPLES),
        expand("checkm/{sample}_checkm2.tsv", sample=SAMPLES)

rule panaroo:
    input:
        gffs=expand("{annotation_dir}/{{sample}}.gff", sample=SAMPLES)
    output:
        alignment="pangenome/core_alignment.aln"
    threads: threads
    shell:
        "panaroo -i {input.gffs} -o pangenome --clean-mode strict -t {threads}"

rule snp_dists:
    input:
        "pangenome/core_alignment.aln"
    output:
        "snp/pairwise_snps.tsv"
    shell:
        "snp-dists {input} > {output}"

rule plot_snp_matrix:
    input:
        "snp/pairwise_snps.tsv"
    output:
        "plots/snp_distance_matrix.png"
    run:
        import pandas as pd
        import seaborn as sns
        import matplotlib.pyplot as plt

        df = pd.read_csv(input[0], sep="\t", index_col=0)
        sns.heatmap(df, cmap="Blues", annot=True, fmt="g")
        plt.title("Pairwise SNP Distances")
        plt.tight_layout()
        plt.savefig(output[0])

rule busco:
    input:
        lambda wildcards: fna(wildcards.sample)
    output:
        directory("busco/{sample}")
    threads: threads
    shell:
        "busco -i {input} -o {wildcards.sample} -m genome --out_path busco -l {lineage} --cpu {threads}"

rule checkm2:
    input:
        lambda wildcards: fna(wildcards.sample)
    output:
        "checkm/{sample}_checkm2.tsv"
    threads: threads
    shell:
        "checkm2 predict --input {input} --output {output} --threads {threads}"

rule mlst:
    input:
        lambda wildcards: fna(wildcards.sample)
    output:
        "mlst/{sample}_mlst.tsv"
    shell:
        "mlst {input} > {output}"

rule dag:
    output:
        "dag.svg"
    shell:
        "snakemake --dag | dot -Tsvg > {output}"

rule report:
    input:
        "plots/snp_distance_matrix.png",
        expand("mlst/{sample}_mlst.tsv", sample=SAMPLES),
        expand("busco/{sample}/short_summary.specific.{lineage}.txt", sample=SAMPLES),
        expand("checkm/{sample}_checkm2.tsv", sample=SAMPLES)
    output:
        "workflow_report.html"
    shell:
        "snakemake --report {output}"
