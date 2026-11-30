# Step 8: figures and a self-contained HTML report

FIG_STAGES = ["01_concat", "04_qfilter"]
FIGURES = [
    "read_length_distribution", "read_quality_distribution", "read_fate", "rarefaction_curves",
    "genus_heatmap", "sample_distance_heatmap",
]


rule read_hist:
    """Length and mean-quality histograms of a sample's reads (raw and final), for the QC plots."""
    input:
        "results/{stage}/{sample}.fastq.gz",
    output:
        "results/stats/readhist/{stage}/{sample}.tsv",
    wildcard_constraints:
        stage="|".join(FIG_STAGES),
    params:
        px_reads=pixi("reads"),
        px_py=pixi("analysis"),
        script=SCRIPTS / "read_hist.py",
    threads: 2
    log:
        "logs/readhist/{stage}.{sample}.log",
    shell:
        "{params.px_reads} seqkit fx2tab -n -l -q -j {threads} {input} 2> {log} "
        "| {params.px_py} python {params.script} --out {output}"


rule plots:
    input:
        tracking="results/stats/read_tracking.tsv",
        table="results/05_asv/asv_table.tsv",
        tax="results/06_taxonomy/asv_taxonomy.tsv",
        sheet=config["sample_sheet"],
        hist=expand("results/stats/readhist/{stage}/{sample}.tsv", stage=FIG_STAGES, sample=SAMPLES),
    output:
        expand("results/08_figures/{fig}.png", fig=FIGURES),
    params:
        group=cfg_str("group_column"),
        lo=config["min_length"],
        hi=config["max_length"],
        q=config["min_quality"],
        min_depth=config["min_sample_depth"],
        depth=config["rarefaction_depth"],
        outdir="results/08_figures",
        px=pixi("analysis"),
        script=SCRIPTS / "plots.py",
    log:
        "logs/plots/plots.log",
    shell:
        "{params.px} python {params.script} --sample-sheet {input.sheet} --group-column '{params.group}' "
        "--read-tracking {input.tracking} --asv-table {input.table} --taxonomy {input.tax} "
        "--hist-dir results/stats/readhist --min-length {params.lo} --max-length {params.hi} "
        "--min-quality {params.q} --min-depth {params.min_depth} --depth {params.depth} "
        "--outdir {params.outdir} > {log} 2>&1"


rule dump_config:
    """Record the effective configuration (including command-line overrides) next to the results."""
    output:
        "results/run_config.json",
    params:
        cfg=json.dumps(config, sort_keys=True, default=str),
    run:
        with open(output[0], "w") as fh:
            fh.write(params.cfg)


rule report:
    input:
        figures=expand("results/08_figures/{fig}.png", fig=FIGURES),
        div=expand("results/07_diversity/{f}", f=["alpha_diversity.tsv", "permanova.tsv", "rarefied_table.tsv",
                                                  "alpha_diversity.png", "beta_pcoa.png", "taxa_barplot.png"]),
        tracking="results/stats/read_tracking.tsv",
        table="results/05_asv/asv_table.tsv",
        tax="results/06_taxonomy/asv_taxonomy.tsv",
        cfg="results/run_config.json",
        sheet=config["sample_sheet"],
    output:
        "results/report.html",
    params:
        px=pixi("analysis"),
        script=SCRIPTS / "report.py",
    log:
        "logs/report/report.log",
    shell:
        "{params.px} python {params.script} --results results --config-json {input.cfg} "
        "--sample-sheet {input.sheet} --out {output} > {log} 2>&1"
