# Steps 1-4: concatenate per barcode (named by sample ID) -> trim adapters/barcodes
#            -> 16S length window -> quality filter


rule concat_reads:
    """Concatenate every FASTQ in a barcode directory into one file named by sample ID."""
    output:
        fq="results/01_concat/{sample}.fastq.gz",
        stats="results/stats/01_concat/{sample}.tsv",
    params:
        bdir=lambda wc: BARCODE_DIR[wc.sample],
        px=pixi("reads"),
        script=SCRIPTS / "concat_reads.py",
    threads: 2
    log:
        "logs/concat/{sample}.log",
    shell:
        r"""
        python {params.script} --dir {params.bdir} --out {output.fq} > {log} 2>&1
        {params.px} seqkit stats -T -j {threads} {output.fq} > {output.stats} 2>> {log}
        """


if as_bool(config["trim_adapters"], "trim_adapters"):

    rule trim_adapters:
        """Remove sequencing adapters and barcodes (porechop_abi)."""
        input:
            "results/01_concat/{sample}.fastq.gz",
        output:
            fq=temp("results/02a_adapters/{sample}.fastq.gz"),
        params:
            abi="-abi" if as_bool(config.get("adapter_ab_initio", False), "adapter_ab_initio") else "",
            # private scratch dir: porechop_abi's default ./tmp is shared by all jobs
            tmpdir="tmp/porechop/{sample}",
            extra=cfg_str("porechop_extra"),
            px_trim=pixi("trim"),
        threads: 8
        log:
            "logs/trim/{sample}.log",
        shell:
            r"""
            {params.px_trim} porechop_abi {params.abi} -tmp {params.tmpdir} -t {threads} {params.extra} \
                -i {input} -o {output.fq} > {log} 2>&1
            rm -rf {params.tmpdir}
            """

else:

    rule skip_trim_adapters:
        """trim_adapters is false: reads were already trimmed (e.g. by dorado); pass them through."""
        input:
            "results/01_concat/{sample}.fastq.gz",
        output:
            fq=temp("results/02a_adapters/{sample}.fastq.gz"),
        run:
            link_or_copy(input[0], output.fq)  # hard link: survives deletion of the temp() name


if MK["trim"]:

    rule trim_primers:
        """Find, orient and trim the amplicon primers (cutadapt linked adapter, both strands).

        With require_primers, reads lacking BOTH primers are discarded: off-target amplification and
        chimeric reads go with them. Reverse-strand reads are reverse-complemented to the forward strand."""
        input:
            "results/02a_adapters/{sample}.fastq.gz",
        output:
            fq=temp("results/02_trimmed/{sample}.fastq.gz"),
            stats="results/stats/02_trimmed/{sample}.tsv",
        params:
            err=config.get("primer_error_rate", 0.2),
            overlap=min(15, min(len(MK["fwd"]), len(MK["rev"])) - 3),
            optional="" if as_bool(config.get("require_primers", True), "require_primers") else ";optional",
            discard="--discard-untrimmed" if as_bool(config.get("require_primers", True), "require_primers") else "",
            fwd=MK["fwd"],
            rev_rc=MK["rev_rc"],
            px_primers=pixi("primers"),
            px_reads=pixi("reads"),
        threads: 4
        log:
            "logs/primers/{sample}.log",
        shell:
            r"""
            {params.px_primers} cutadapt -j {threads} -e {params.err} -O {params.overlap} --revcomp {params.discard} \
                -g "{params.fwd}{params.optional}...{params.rev_rc}{params.optional}" \
                -o {output.fq} {input} > {log} 2>&1
            {params.px_reads} seqkit stats -T -j {threads} {output.fq} > {output.stats} 2>> {log}
            """

else:

    rule skip_trim_primers:
        """No primers to trim (none configured for this marker, or trim_primers is false)."""
        input:
            "results/02a_adapters/{sample}.fastq.gz",
        output:
            fq=temp("results/02_trimmed/{sample}.fastq.gz"),
            stats="results/stats/02_trimmed/{sample}.tsv",
        params:
            px=pixi("reads"),
        threads: 2
        run:
            link_or_copy(input[0], output.fq)
            shell("{params.px} seqkit stats -T -j {threads} {output.fq} > {output.stats}")


rule length_filter:
    """Keep reads inside the expected 16S amplicon length window."""
    input:
        "results/02_trimmed/{sample}.fastq.gz",
    output:
        fq=temp("results/03_length/{sample}.fastq.gz"),
        stats="results/stats/03_length/{sample}.tsv",
    params:
        lo=config["min_length"],
        hi=config["max_length"],
        px=pixi("reads"),
    threads: 4
    log:
        "logs/length/{sample}.log",
    shell:
        r"""
        {params.px} seqkit seq -j {threads} -m {params.lo} -M {params.hi} \
            {input} -o {output.fq} 2> {log}
        {params.px} seqkit stats -T -j {threads} {output.fq} > {output.stats} 2>> {log}
        """


rule quality_filter:
    """Drop low-quality reads (mean read Q below threshold)."""
    input:
        "results/03_length/{sample}.fastq.gz",
    output:
        fq="results/04_qfilter/{sample}.fastq.gz",
        stats="results/stats/04_qfilter/{sample}.tsv",
    params:
        q=config["min_quality"],
        px=pixi("reads"),
    threads: 4
    log:
        "logs/qfilter/{sample}.log",
    shell:
        r"""
        gzip -dc {input} \
          | {params.px} chopper -q {params.q} -t {threads} 2> {log} \
          | {params.px} pigz -p {threads} -c > {output.fq}
        {params.px} seqkit stats -T -j {threads} {output.fq} > {output.stats} 2>> {log}
        """


rule read_tracking:
    """Reads and bases surviving each stage, per sample."""
    input:
        stats=expand(
            "results/stats/{stage}/{sample}.tsv",
            stage=["01_concat", "02_trimmed", "03_length", "04_qfilter"],
            sample=SAMPLES,
        ),
        table="results/05_asv/asv_table.tsv",
    output:
        "results/stats/read_tracking.tsv",
    params:
        px=pixi("analysis"),
        script=SCRIPTS / "read_tracking.py",
    shell:
        "{params.px} python {params.script} --stats {input.stats} "
        "--asv-table {input.table} --out {output}"
