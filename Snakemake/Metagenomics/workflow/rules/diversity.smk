# Step 7: basic alpha and beta diversity


rule diversity:
    input:
        table="results/05_asv/asv_table.tsv",
        tax="results/06_taxonomy/asv_taxonomy.tsv",
        sheet=config["sample_sheet"],
    output:
        alpha="results/07_diversity/alpha_diversity.tsv",
        permanova="results/07_diversity/permanova.tsv",
        alpha_png="results/07_diversity/alpha_diversity.png",
        pcoa_png="results/07_diversity/beta_pcoa.png",
        taxa_png="results/07_diversity/taxa_barplot.png",
        bray="results/07_diversity/bray_curtis_distance.tsv",
        jaccard="results/07_diversity/jaccard_distance.tsv",
        rarefied="results/07_diversity/rarefied_table.tsv",
    params:
        outdir="results/07_diversity",
        group=cfg_str("group_column"),
        min_depth=config["min_sample_depth"],
        depth=config["rarefaction_depth"],
        px=pixi("analysis"),
        script=SCRIPTS / "diversity.py",
    log:
        "logs/diversity/diversity.log",
    shell:
        "{params.px} python {params.script} --table {input.table} --taxonomy {input.tax} "
        "--sample-sheet {input.sheet} --group-column '{params.group}' "
        "--min-depth {params.min_depth} --depth {params.depth} "
        "--outdir {params.outdir} > {log} 2>&1"
