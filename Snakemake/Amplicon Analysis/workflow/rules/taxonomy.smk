# Step 6: taxonomy. The reference database may be SINTAX FASTA, native SILVA FASTA, a QIIME-style
# FASTA + taxonomy TSV (or .qza pair), or a Kraken2 database directory; resolve_taxonomy() (common.smk)
# picks the method. All methods write the same table: results/06_taxonomy/asv_taxonomy.tsv

if TAX["method"] == "kraken2":

    rule taxonomy_kraken2:
        """Classify ASVs with Kraken2 and rebuild lineages from the database's taxonomy files."""
        input:
            asvs="results/05_asv/asv_sequences.fasta",
            hash=str(Path(TAX["db"]) / "hash.k2d"),
        output:
            raw="results/06_taxonomy/kraken2_raw.tsv",
            report="results/06_taxonomy/kraken2_report.txt",
            tax="results/06_taxonomy/asv_taxonomy.tsv",
        params:
            db=TAX["db"],
            taxdir=TAX["taxdir"],
            conf=config.get("kraken_confidence", 0.0),
            mem="--memory-mapping" if as_bool(config.get("kraken_memory_mapping", False), "kraken_memory_mapping") else "",
            px_k=pixi("kraken"),
            px_py=pixi("analysis"),
            script=SCRIPTS / "kraken_lineage.py",
            first=config["first_rank_name"],
        threads: 8
        log:
            "logs/taxonomy/kraken2.log",
        shell:
            r"""
            {params.px_k} kraken2 --db {params.db} --threads {threads} --confidence {params.conf} {params.mem} \
                --output {output.raw} --report {output.report} {input.asvs} > {log} 2>&1
            {params.px_py} python {params.script} --kraken {output.raw} --taxonomy-dir {params.taxdir} \
                --asvs {input.asvs} --out {output.tax} --first-rank-name {params.first}
            """

elif TAX["method"] == "sintax":

    if TAX["convert"]:

        rule prepare_taxonomy_db:
            """Convert a SILVA / QIIME-style database to SINTAX FASTA once; cached in resources/converted/."""
            input:
                db=TAX["db"],
                tmap=[TAX["map"]] if TAX["map"] else [],
            output:
                TAX["fasta"],
            params:
                fmt=TAX["format"],
                map_arg=f'--map "{TAX["map"]}"' if TAX["map"] else "",
                domains=TAX["domains"],
                script=SCRIPTS / "prepare_taxonomy_db.py",
            log:
                "logs/taxonomy/prepare_db.log",
            shell:
                'python {params.script} --format {params.fmt} --db "{input.db}" {params.map_arg} '
                '--domains "{params.domains}" --out {output} > {log} 2>&1'

    rule taxonomy_sintax:
        """Classify ASVs with SINTAX (vsearch) against a SINTAX-formatted 16S reference."""
        input:
            asvs="results/05_asv/asv_sequences.fasta",
            db=TAX["fasta"],
        output:
            raw="results/06_taxonomy/sintax_raw.tsv",
            tax="results/06_taxonomy/asv_taxonomy.tsv",
        params:
            cutoff=config["sintax_cutoff"],
            px_asv=pixi("asv"),
            px_py=pixi("analysis"),
            script=SCRIPTS / "parse_sintax.py",
            first=config["first_rank_name"],
        threads: 8
        log:
            "logs/taxonomy/sintax.log",
        shell:
            r"""
            {params.px_asv} vsearch --sintax {input.asvs} --db {input.db} --strand both \
                --tabbedout {output.raw} --threads {threads} > {log} 2>&1
            {params.px_py} python {params.script} --in {output.raw} --asvs {input.asvs} \
                --cutoff {params.cutoff} --first-rank-name {params.first} --out {output.tax}
            """

else:

    rule taxonomy_skipped:
        """No taxonomy_db configured: every ASV is written as Unclassified so the rest still runs."""
        input:
            asvs="results/05_asv/asv_sequences.fasta",
        output:
            raw="results/06_taxonomy/sintax_raw.tsv",
            tax="results/06_taxonomy/asv_taxonomy.tsv",
        params:
            px_py=pixi("analysis"),
            script=SCRIPTS / "parse_sintax.py",
            first=config["first_rank_name"],
        log:
            "logs/taxonomy/skipped.log",
        shell:
            r"""
            echo "WARNING: no taxonomy_db set - taxonomy SKIPPED, all ASVs are Unclassified" | tee {log} >&2
            touch {output.raw}
            {params.px_py} python {params.script} --asvs {input.asvs} --no-db --first-rank-name {params.first} --out {output.tax}
            """
