# 16S metagenomics pipeline (Snakemake + pixi)

Barcode directories + sample sheet -> per-sample reads -> adapter/barcode trimming
-> 16S length window -> quality filter -> ASVs -> SINTAX taxonomy -> alpha/beta diversity.

## Setup
```bash
pixi install --all          # installs every environment from pixi.lock
# set taxonomy_db in config/config.yaml to your reference database (see Reference databases)
```

### Platforms
`pixi.lock` is solved for **linux-64, linux-aarch64, osx-64 and osx-arm64**; every tool (snakemake, porechop_abi,
chopper, seqkit, vsearch, scikit-bio, ...) resolves on all four, and the pipeline's own shell code avoids
GNU-only utilities (no `sort -z`, `zcat -f` or `ln -r`; concatenation is done in Python).
Windows: use WSL2 (bioconda has no win-64 builds). If you change dependencies, re-solve for all platforms
with `pixi lock` and commit the new `pixi.lock`. `.github/workflows/smoke-test.yml` runs the smoke test on
all four platforms (see the note in that file).

## Input
- `reads_dir/` with one subdirectory per barcode (`barcode01/`, `barcode02/`, ...) holding FASTQ(.gz) files
- `config/samples.csv` with columns `barcode,sample_id` (+ any metadata, e.g. `group`).
  Barcodes may be written `barcode01`, `BC01`, `NB01`, `01` or `1`.

## Run
```bash
pixi run dryrun
pixi run run
pixi run run --cores 16     # extra snakemake arguments are passed through
```

## Outputs (results/)
Open **`report.html`** first: one self-contained file (figures embedded, works offline and in email) with run summary
cards, read QC, ASVs and taxonomy, diversity, and the parameters used.

| Path | Content |
|---|---|
| `report.html` | the full report; figures and tables below, in one place |
| `08_figures/` | read length and quality distributions (before/after filtering), read-fate bars, rarefaction curves, genus heatmap with sample dendrogram, sample distance heatmap; each as PNG and SVG |
| `07_diversity/` | alpha metrics, distance matrices, PCoA coordinates, PERMANOVA, alpha/PCoA/taxa figures |
| `06_taxonomy/asv_taxonomy.tsv` | Domain..Species per ASV (+ SINTAX confidences, or Kraken2 taxid) |
| `05_asv/asv_sequences.fasta`, `asv_table.tsv` | ASVs and ASV x sample counts |
| `04_qfilter/` | final trimmed, length- and quality-filtered reads |
| `01_concat/` | reads concatenated per barcode, named by sample ID |
| `stats/read_tracking.tsv` | reads surviving each step, per sample |
| `run_config.json` | the effective configuration, including command-line overrides |

Figures are colored by `group_column` when set (and drive the PERMANOVA); otherwise by sample. SVGs are suitable for
publication figures. Per-sample length/quality histograms use 20 bp and 0.5 Q bins, so the QC plots stay cheap on very
large runs.

## Reference databases
Set `taxonomy_db` (and, where noted, `taxonomy_map`) in `config/config.yaml`. The format is detected automatically
(`taxonomy_format: auto`); set it explicitly if detection fails. Empty `taxonomy_db` skips taxonomy (all ASVs
`Unclassified`, with a warning).

| Form | `taxonomy_db` | How it is used |
|---|---|---|
| SINTAX FASTA (`>id;tax=d:Bacteria,p:...`), `.udb` | the FASTA | `vsearch --sintax` directly (RDP, LTP, ... from drive5) |
| Native SILVA FASTA (`>AB000001.1.1500 Bacteria;Proteobacteria;...`), optionally `.gz` | the FASTA | converted once to SINTAX, then `vsearch --sintax` |
| QIIME-style: sequences + taxonomy | FASTA or `.qza`, plus `taxonomy_map` = TSV or `.qza` | converted once to SINTAX, then `vsearch --sintax` |
| Kraken2 database | the database directory (contains `hash.k2d`) | `kraken2` on the ASVs; lineage rebuilt from `<db>/taxonomy/nodes.dmp` + `names.dmp` |

```yaml
taxonomy_db: "resources/silva_138.2_SSURef_NR99.fasta.gz"      # SILVA
taxonomy_db: "resources/gg_seqs.fasta"                          # QIIME / Greengenes
taxonomy_map: "resources/gg_taxonomy.tsv"
taxonomy_db: "resources/k2_silva_16s"                           # Kraken2
```

- **Conversion is cached** in `resources/converted/` (keyed on the database, taxonomy map and `taxonomy_domains`);
  it is redone only when an input changes. `taxonomy_domains` (default `Bacteria,Archaea`) drops other domains, which
  matters because SILVA SSU also contains 18S. Placeholder names (`uncultured`, `unidentified`, `metagenome`, ...)
  end a lineage at the last informative rank.
- **QIIME taxonomy strings** may use `k__/d__/p__...`, QIIME 1 `D_0__...`, or plain `Bacteria;Proteobacteria;...`
  (ranks then assigned by position). A trained QIIME 2 classifier `.qza` is *not* a reference database and is rejected
  with an explanation; supply the sequence and taxonomy artifacts instead. No QIIME 2 installation is needed.
- **SILVA ranks are assigned by position** (domain, phylum, class, order, family, genus, species), because native
  SILVA FASTA headers carry no rank labels. Lineages that skip a rank can therefore be mislabelled; if that matters,
  use a SILVA release that ships rank-labelled taxonomy (the QIIME form) instead.
- **Kraken2** reports the lowest common ancestor of an ASV's k-mer hits, so there are no per-rank confidences
  (`*_conf` columns are empty); ranks below the assignment are `Unclassified`. `kraken_confidence` sets
  `--confidence`, and `kraken_memory_mapping: true` trades speed for much lower RAM. Databases built with
  `kraken2-build --clean` lose `nodes.dmp`; point `kraken_taxonomy_dir` at an NCBI-style taxdump in that case.
  Rebuilding lineages loads `nodes.dmp` into memory (NCBI-sized taxonomies need roughly half a GB).
- SINTAX and Kraken2 are different classifiers and will not give identical calls on real data; compare, don't mix.

## Testing
**1. Synthetic data (offline, ~3 min):**
```bash
pixi run smoke
```
The mock has 3 template sequences, so a correct run yields exactly 3 ASVs
(*Bacillus*, *Escherichia*, *Lactobacillus*) and every filtered read assigned.

**Reference-database formats** (after `pixi run smoke`): generates mock databases in every supported form
(SILVA native, SILVA gz, four QIIME taxonomy styles, `.qza` pair, and a real tiny Kraken2 database) and checks that
each one classifies the smoke-test ASVs correctly.
```bash
pixi run smoke-dbs
pixi run -e kraken build-mock-kraken-db
pixi run test-db-formats
```

**2. Real public data from SRA/ENA:**
```bash
pixi run test-sra           # fetch + run
# or step by step:
pixi run fetch-test         # writes data/sra_test/{reads,samples.csv,config.yaml,provenance.tsv}
pixi run run --configfile data/sra_test/config.yaml
```
The bundled task uses BioProject **PRJNA675451**: the ZymoBIOMICS mock community (8 bacterial species,
known composition), full-length 16S on a MinION (ONT 16S Barcoding Kit, R9.4.1). It fetches the first
20,000 reads of 4 raw-fastq runs (SRR13632459-SRR13632462) rather than the full multi-million-read set, and applies
the data authors' filtering (Q>=7, 1200-1500 bp). Because the composition is known, you can judge the output:
expect the 8 genera *Pseudomonas, Escherichia, Salmonella, Lactobacillus, Enterococcus, Staphylococcus, Listeria, Bacillus*
(check expected abundances against the Zymo product sheet). R9.4.1 reads are noisier than current chemistry, so expect
some spurious ASVs; this is a useful stress test of `cluster_id`/`merge_id`.

Point it at any other Nanopore dataset with the fetch script (ENA mirrors SRA; no sra-tools needed):
```bash
pixi run fetch-sra --accession PRJNAxxxxxx SRRxxxxxxx --max-runs 4 --max-reads 20000 \
    --outdir data/my_test --taxonomy-db resources/rdp_16s.fasta --set min_length=1200
pixi run run --configfile data/my_test/config.yaml
```
Each run becomes one `barcodeNN/` directory (so the rest of the pipeline is unchanged); `samples.csv` records the run,
sample accession and alias; `provenance.tsv` records URLs, read counts and whether md5s were verified
(only possible with `--max-reads 0`, i.e. whole files). Illumina and paired-end runs are skipped with a message.
Without `--taxonomy-db` taxonomy is skipped and ASVs are reported as `Unclassified`; for the Zymo data the authors used
the RDP 16S training set (SINTAX format).

### If the fetch skips your accessions
Run with `--dry-run` first. The script prints a table of what ENA returned for every run (platform, model,
layout, number of FASTQ files) followed by one reason per skipped run, so you can see exactly why:
```bash
pixi run fetch-sra --accession SRRxxxxxxx --dry-run
```
Typical reasons: the run is Illumina or paired-end (this pipeline is for single-end Nanopore reads; `--force-platform`
only lifts the platform check), or ENA lists no FASTQ for it (the data may exist only as raw signal/BAM; fetch those
with NCBI `sra-tools`: `prefetch SRRxxx && fasterq-dump SRRxxx`, then arrange as `<dir>/barcodeNN/*.fastq.gz`).
Runs whose FASTQ appears only under ENA's submitted files are used automatically, and an unrecognised field list
makes the script retry with simpler ENA columns instead of failing.

## Design notes
- **ASVs from Nanopore reads.** Exact-sequence denoising (UNOISE/DADA2-style) needs many identical reads;
  with ONT error rates almost none exist. This pipeline clusters reads (`cluster_id`), builds a consensus per cluster,
  merges near-identical consensus sequences (`merge_id`), removes chimeras, then maps reads back (`map_id`).
  The result is consensus-based ASVs, not single-nucleotide-resolution ASVs. Tune `cluster_id`/`merge_id` to your
  chemistry and basecalling accuracy (R10.4.1 + SUP supports higher values than older data).
- **Adapter trimming.** `adapter_ab_initio` is off on purpose: on amplicon data the conserved ends shared by all reads
  can be mistaken for adapters, which trims or discards good reads. The standard ONT adapter/barcode list is used instead.
  Set `trim_adapters: false` if your basecaller already trimmed.
- **Environments.** Each tool group has its own pixi environment; rules call `pixi run --frozen -e <env>`,
  so jobs never re-solve and parallel jobs are safe.
- **Taxonomy.** SINTAX, SILVA and QIIME-style databases share one classifier (vsearch SINTAX) via a cached
  conversion step; Kraken2 databases use their own classifier. All write the same table, so diversity is unchanged.
- **Rarefaction.** Alpha/beta metrics use a table rarefied to `rarefaction_depth` (0 = smallest retained sample).
  Samples under `min_sample_depth` are excluded and reported.
