# Amplicon metabarcoding pipeline for Nanopore reads: 16S, COI, ITS, 12S, 18S (Snakemake + pixi)

Barcode directories + sample sheet -> per-sample reads -> adapter/barcode trimming -> primer trimming and read orientation
-> length window -> quality filter -> ASVs -> reading-frame check (COI) -> taxonomy -> alpha/beta diversity -> HTML report.
One codebase serves every marker: set `marker` in `config/config.yaml` and the preset supplies primers, length window,
clustering identities, genetic code and rank naming.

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
| `06_taxonomy/asv_taxonomy.tsv` | top rank (Domain or Kingdom)..Species per ASV (+ SINTAX confidences, or Kraken2 taxid) |
| `05_asv/asv_sequences.fasta`, `asv_table.tsv`, `asv_orf.tsv` | ASVs, ASV x sample counts, reading-frame check (COI) |
| `04_qfilter/` | final trimmed, length- and quality-filtered reads |
| `01_concat/` | reads concatenated per barcode, named by sample ID |
| `stats/read_tracking.tsv` | reads surviving each step, per sample |
| `run_config.json` | the effective configuration, including command-line overrides |

Figures are colored by `group_column` when set (and drive the PERMANOVA); otherwise by sample. SVGs are suitable for
publication figures. Per-sample length/quality histograms use 20 bp and 0.5 Q bins, so the QC plots stay cheap on very
large runs.

## Markers
`marker:` selects a preset from `workflow/presets/markers.yaml`; every value it sets can be overridden in the config or on the
command line (`--config min_length=500`). Short names map to a default: `16S`, `COI`, `ITS`, `12S`, `18S`.

| Preset | Region | Primers | Insert length | Clustering (cluster / merge / map) | Tested here |
|---|---|---|---|---|---|
| `16s_full` | full-length 16S | none by default | 1300-1700 | 0.97 / 0.99 / 0.95 | yes |
| `coi_folmer` | COI barcode, 658 bp | LCO1490 / HCO2198 (Folmer 1994) | 600-720 | 0.97 / 0.99 / 0.95 | yes |
| `coi_leray` | COI mini-barcode, 313 bp | mlCOIintF / jgHCO2198 (Leray 2013, Geller 2013) | 240-360 | 0.93 / 0.98 / 0.92 | yes |
| `its_full` | fungal ITS1-5.8S-ITS2 | ITS1F / ITS4 (Gardes & Bruns 1993, White 1990) | 300-1100 | 0.97 / 0.99 / 0.95 | yes |
| `its2` | fungal ITS2 | ITS3 / ITS4 (White 1990) | 150-600 | 0.95 / 0.98 / 0.93 | no (by analogy with 18S V4) |
| `12s_mifish` | vertebrate 12S, ~172 bp | MiFish-U-F / MiFish-U-R (Miya 2015) | 130-240 | 0.90 / 0.97 / 0.90 | yes |
| `18s_v4` | eukaryote 18S V4, ~400 bp | TAReukF1 / TAReukR (Stoeck 2010) | 300-550 | 0.95 / 0.98 / 0.93 | yes |
| `18s_full` | near full-length 18S | 18A1 / 1800 (Wollscheid & Wagele 1999) | 1500-2000 | 0.97 / 0.99 / 0.95 | no (same length class as 16S) |

"Tested" means a synthetic dataset for that preset (real primers, both read orientations, adapters, off-target and
low-quality reads, the marker's database format) recovers the designed sequences (`pixi run test-markers`). It is not
validation on real data. Primer sequences were checked against published sources; V9 18S primers are not included because
I could not verify them. Other primers: set `primer_fwd` and `primer_rev` (IUPAC codes; write inosine as N).

**Primer handling.** cutadapt finds the primer pair on either strand, reverse-complements reverse-strand reads and trims
both primers. With `require_primers: true` (default) reads lacking both are discarded, which also removes off-target
products and many chimeras (it shows up as loss at the "adapter/primer trimming" step in the report). Length windows apply
after trimming; if you turn trimming off, the primer lengths are added to the window automatically.

**Clustering identity depends on amplicon length.** Percent identity is the wrong scale for short amplicons: a 170 bp read
with 2% errors has ~4 errors, so two reads of the same sequence can differ by more than a 97% threshold allows. On the
synthetic data (about 2% error), 12S at 0.97 split 3 sequences into 29 ASVs and 18S V4 at 0.97 into 7, while 0.90 (12S)
and 0.95 or lower (18S V4) gave exactly 3. So short markers cluster loosely (noisy reads of one sequence group together),
then the consensus step corrects errors and `merge_id` restores resolution. The presets encode this; with real data,
tune on a mock community or known samples. The cost is that sequences closer than the merge identity (for 12S, about
3%, i.e. 5 bases) merge, so closely related species may not separate. Higher-accuracy reads allow stricter values.

**COI reading-frame check.** COI is protein coding, so each ASV is translated in all six frames (`genetic_code`: 5
invertebrate mitochondrial, the preset default; 2 vertebrate mitochondrial). An ASV with no open reading frame may be a
nuclear mitochondrial pseudogene (NUMT) or a consensus with a frameshift. `coding_filter: flag` (default) records this in
`results/05_asv/asv_orf.tsv` and the report; `drop` removes such ASVs. Nanopore homopolymer indels can make real sequences
look frameshifted, so check before dropping. NUMTs within about the clustering threshold of the true sequence can merge
into it or fragment into extra clusters (seen at 4% divergence in testing). ASVs that end up with fewer than `min_asv_reads`
reads after read mapping (default `min_cluster_size`) are removed from the table.

**Top rank.** The first taxonomy column is `Domain` for 16S and 18S and `Kingdom` for COI, ITS and 12S.

**Suggested databases** (all supported; see Reference databases for how to configure them):
COI: MIDORI2 (SINTAX release). ITS: UNITE (SINTAX release, or the general FASTA, format `unite`). 18S: PR2 (positional
FASTA, format `pr2`, or its SINTAX/UTAX release) or Eukaryome (SINTAX). 12S: a curated 12S set in SINTAX format (for
vertebrate eDNA, e.g. built from MitoFish/MIDORI2 12S records; check what your database release offers). 16S: RDP, SILVA,
Greengenes. SILVA is a poor choice for 18S taxonomy here because its eukaryote lineages are not rank-labelled (the
converter warns).

**Not covered.** ITSx-style extraction of ITS1/ITS2 from full-length ITS reads (classification runs on the whole
amplicon), protein-level COI classification, and any marker whose primers you have not supplied.

## Reference databases
Set `taxonomy_db` (and, where noted, `taxonomy_map`) in `config/config.yaml`. The format is detected automatically
(`taxonomy_format: auto`); set it explicitly if detection fails. Empty `taxonomy_db` skips taxonomy (all ASVs
`Unclassified`, with a warning).

| Form | `taxonomy_db` | How it is used |
|---|---|---|
| SINTAX FASTA (`>id;tax=d:Bacteria,p:...`), `.udb` | the FASTA | `vsearch --sintax` directly (RDP, LTP, ... from drive5) |
| Native SILVA FASTA (`>AB000001.1.1500 Bacteria;Proteobacteria;...`), optionally `.gz` | the FASTA | converted once to SINTAX, then `vsearch --sintax` |
| UNITE general FASTA (`>Name\|ACC\|SH\|reps\|k__Fungi;...`) | the FASTA | converted once to SINTAX (fungal ITS) |
| PR2 positional FASTA (`>ACC Eukaryota;Supergroup;Division;...`, 8 or 9 ranks) | the FASTA | converted once to SINTAX; PR2 Division is reported as phylum, Supergroup and Subdivision are dropped (18S) |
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
