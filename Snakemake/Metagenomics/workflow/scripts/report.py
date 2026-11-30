"""Build one self-contained HTML report (figures embedded as base64) from the pipeline results."""
import argparse
import base64
import datetime
import html
import json
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True)
ap.add_argument("--config-json", required=True)
ap.add_argument("--sample-sheet", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

R = Path(args.results)
cfg = json.load(open(args.config_json))
esc = html.escape


def tsv(rel, **kw):
    return pd.read_csv(R / rel, sep="\t", **kw)


def img(rel, alt, width=None):
    p = R / rel
    if not p.exists():
        return f"<p class='note'>Figure not available: {esc(rel)}</p>"
    b64 = base64.b64encode(p.read_bytes()).decode()
    style = f" style='max-width:{width}'" if width else ""
    return f"<img alt='{esc(alt)}'{style} src='data:image/png;base64,{b64}'>"


def table(df, fmt=None, index=False):
    fmt = fmt or {}
    d = df.copy()
    for col, f in fmt.items():
        if col in d.columns:
            d[col] = d[col].map(lambda v: "" if pd.isna(v) else f.format(v))
    return d.to_html(index=index, border=0, classes="tbl", na_rep="", escape=True)


def fig_block(title, rel, alt, caption):
    return f"<figure><h3>{esc(title)}</h3>{img(rel, alt)}<figcaption>{caption}</figcaption></figure>"


# ---- data ----------------------------------------------------------------------------------------
tracking = tsv("stats/read_tracking.tsv", index_col=0)
asv = tsv("05_asv/asv_table.tsv", index_col=0)
tax = tsv("06_taxonomy/asv_taxonomy.tsv", index_col=0)
alpha = tsv("07_diversity/alpha_diversity.tsv")
perm = tsv("07_diversity/permanova.tsv")
rare = tsv("07_diversity/rarefied_table.tsv", index_col=0)
sheet = pd.read_csv(args.sample_sheet, dtype=str)

raw_reads = int(tracking["01_concat"].sum())
assigned = int(tracking["05_assigned_to_ASV"].sum())
n_asv = len(asv)
reads_per_asv = asv.sum(axis=1)
genus_reads = reads_per_asv[tax.reindex(asv.index)["Genus"] != "Unclassified"].sum()
taxonomy_skipped = (tax["Taxon"] == "Unclassified").all()
depth = int(rare.sum(axis=0).iloc[0]) if rare.shape[1] else 0

cards = [
    (f"{len(asv.columns)}", "samples"),
    (f"{raw_reads:,}", "raw reads"),
    (f"{assigned:,}", f"reads in ASVs ({100 * assigned / max(raw_reads, 1):.0f}%)"),
    (f"{n_asv}", "ASVs"),
    ("n/a" if taxonomy_skipped else f"{100 * genus_reads / max(asv.values.sum(), 1):.0f}%",
     "reads classified to genus"),
    (f"{depth:,} x {rare.shape[1]}", "rarefaction depth x samples kept"),
]
cards_html = "".join(f"<div class='card'><b>{esc(a)}</b><span>{esc(b)}</span></div>" for a, b in cards)

# ---- tables ----------------------------------------------------------------------------------------
tr = tracking.copy()
tr.columns = ["Raw", "After adapter trim", "After length filter", "After quality filter", "Assigned to ASV",
              "% retained"]
tr_html = table(tr.reset_index().rename(columns={"sample": "Sample"}),
                {c: "{:,.0f}" for c in tr.columns if c != "% retained"} | {"% retained": "{:.1f}"})

top = pd.DataFrame({
    "ASV": asv.index,
    "Reads": reads_per_asv.values,
    "% of reads": (100 * reads_per_asv / reads_per_asv.sum()).values,
    "Samples detected": (asv > 0).sum(axis=1).values,
    "Genus": tax.reindex(asv.index)["Genus"].values,
    "Species": tax.reindex(asv.index)["Species"].values,
}).sort_values("Reads", ascending=False).head(20)
top_html = table(top, {"Reads": "{:,.0f}", "% of reads": "{:.1f}"})

levels = ["Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
resolve = pd.DataFrame({
    "Rank": levels,
    "% of ASVs classified": [100 * (tax[l] != "Unclassified").mean() for l in levels],
    "% of reads classified": [100 * reads_per_asv[tax.reindex(asv.index)[l] != "Unclassified"].sum()
                              / max(reads_per_asv.sum(), 1) for l in levels],
})
resolve_html = table(resolve, {c: "{:.0f}" for c in resolve.columns if c != "Rank"})

alpha_show = alpha.rename(columns={"sample": "Sample", "observed_asvs": "Observed ASVs", "shannon": "Shannon (log2)",
                                   "simpson": "Simpson (1-D)", "chao1": "Chao1", "reads_rarefied": "Reads (rarefied)"})
alpha_html = table(alpha_show, {"Observed ASVs": "{:.0f}", "Shannon (log2)": "{:.2f}", "Simpson (1-D)": "{:.3f}",
                                "Chao1": "{:.1f}", "Reads (rarefied)": "{:,.0f}"})
perm_html = table(perm, {"n_samples": "{:.0f}", "n_groups": "{:.0f}", "permutations": "{:.0f}",
                         "pseudo_F": "{:.2f}", "p_value": "{:.3f}"})

params_keep = ["trim_adapters", "adapter_ab_initio", "min_length", "max_length", "min_quality", "cluster_id",
               "merge_id", "min_cluster_size", "map_id", "taxonomy_db", "sintax_db", "taxonomy_format",
               "taxonomy_map", "sintax_cutoff", "kraken_confidence", "group_column", "min_sample_depth",
               "rarefaction_depth"]
params = pd.DataFrame([(k, str(cfg[k])) for k in params_keep if k in cfg and cfg[k] not in ("", None)],
                      columns=["Parameter", "Value"])
params_html = table(params)

skipped_note = ("<p class='warn'><b>Taxonomy was skipped</b> (no <code>taxonomy_db</code> set), so every ASV is "
                "Unclassified and the taxonomy figures are uninformative.</p>") if taxonomy_skipped else ""

page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>16S pipeline report</title>
<style>
:root{{--bg:#fff;--fg:#1d2327;--muted:#5d6770;--line:#dde2e6;--card:#f5f7f8;--accent:#1f7a70;--warn:#fff4e0;--warnfg:#7a4b00}}
@media (prefers-color-scheme: dark){{:root{{--bg:#16191c;--fg:#e6e9eb;--muted:#9aa5ad;--line:#2f3a42;--card:#20262b;--accent:#5cc4b5;--warn:#3a2f14;--warnfg:#ffd9a0}}}}
html{{scroll-behavior:smooth}}
body{{margin:0;font:15px/1.55 system-ui,-apple-system,Segoe UI,sans-serif;background:var(--bg);color:var(--fg)}}
header,main{{max-width:1080px;margin:0 auto;padding:0 20px}}
header{{padding-top:28px}} h1{{margin:0 0 4px;font-size:1.7rem}} .sub{{color:var(--muted);margin:0 0 14px}}
nav{{position:sticky;top:0;background:var(--bg);border-bottom:1px solid var(--line);padding:8px 0;margin:0 0 18px;z-index:5}}
nav a{{margin-right:16px;color:var(--accent);text-decoration:none;font-weight:600}}
.cards{{display:flex;flex-wrap:wrap;gap:10px;margin:10px 0 6px}}
.card{{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:10px 14px;min-width:130px}}
.card b{{display:block;font-size:1.35rem}} .card span{{color:var(--muted);font-size:.85rem}}
h2{{margin-top:34px;border-bottom:2px solid var(--line);padding-bottom:4px}} h3{{margin:18px 0 6px;font-size:1rem}}
figure{{margin:16px 0 24px}} img{{max-width:100%;height:auto;background:#fff;border:1px solid var(--line);border-radius:8px}}
figcaption,.note{{color:var(--muted);font-size:.88rem;margin-top:6px}}
.tbl{{border-collapse:collapse;font-size:.88rem;margin:8px 0 16px;display:block;overflow-x:auto;max-width:100%}}
.tbl th,.tbl td{{padding:4px 10px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}}
.tbl th:first-child,.tbl td:first-child{{text-align:left}} .tbl th{{background:var(--card)}}
.warn{{background:var(--warn);color:var(--warnfg);padding:10px 14px;border-radius:8px}}
code{{background:var(--card);padding:1px 5px;border-radius:4px}}
footer{{color:var(--muted);font-size:.85rem;margin:40px 0 30px}}
</style></head><body>
<header><h1>16S amplicon pipeline report</h1>
<p class="sub">Generated {datetime.datetime.now(datetime.timezone.utc):%Y-%m-%d %H:%M} UTC &middot; Nanopore 16S &middot; Snakemake + pixi</p>
<div class="cards">{cards_html}</div></header>
<main>
<nav><a href="#qc">Read QC</a><a href="#asv">ASVs &amp; taxonomy</a><a href="#div">Diversity</a><a href="#methods">Methods</a></nav>

<section id="qc"><h2>Read QC</h2>
{fig_block("Where reads were lost", "08_figures/read_fate.png", "Stacked bars of read fate per sample",
  "Each bar is 100% of a sample's raw reads. Large losses at one step point to the thing to tune: adapter trimming, the length window, the quality threshold, or the ASV matching identity (<code>map_id</code>).")}
<h3>Reads surviving each step</h3>{tr_html}
{fig_block("Read length", "08_figures/read_length_distribution.png", "Read length distributions before and after filtering",
  "Dashed = raw reads, solid = after filtering. The green band is the accepted length window; a full-length 16S amplicon should form one sharp peak near 1,500 bp inside it.")}
{fig_block("Read quality", "08_figures/read_quality_distribution.png", "Mean read quality before and after filtering",
  "The green region is the accepted range (mean Q at or above the threshold). Mean quality is computed by <code>seqkit</code> from per-base error probabilities, so it can differ slightly from the value used by the filter.")}
</section>

<section id="asv"><h2>ASVs &amp; taxonomy</h2>
<p class="note">ASVs here are consensus sequences of read clusters, not single-nucleotide-resolution ASVs: Nanopore error rates prevent exact-sequence denoising. Nearby real variants may be merged (<code>cluster_id</code>, <code>merge_id</code>).</p>
{skipped_note}
<h3>Most abundant ASVs</h3>{top_html}
<h3>How far taxonomy resolves</h3>{resolve_html}
{fig_block("Community composition", "07_diversity/taxa_barplot.png", "Relative abundance barplots by phylum and genus",
  "Relative abundance of the ten most abundant phyla and genera per sample; everything else is pooled as Other.")}
{fig_block("Genus heatmap", "08_figures/genus_heatmap.png", "Heatmap of top genera across samples with sample dendrogram",
  "Colour is % of a sample's reads (square-root scale so rare genera stay visible; numbers are shown where at least 1%). Samples are ordered by Bray-Curtis clustering, shown by the dendrogram above.")}
</section>

<section id="div"><h2>Diversity</h2>
{fig_block("Rarefaction curves", "08_figures/rarefaction_curves.png", "Expected ASV richness versus reads sampled",
  "Curves that have flattened by the dashed line mean the chosen rarefaction depth captures most of that sample's richness. Dotted curves belong to samples excluded for low depth.")}
{fig_block("Alpha diversity", "07_diversity/alpha_diversity.png", "Alpha diversity metrics per sample or group",
  "Computed on the rarefied table. Observed ASVs and Chao1 measure richness; Shannon and Simpson also weigh evenness.")}
{alpha_html}
{fig_block("Beta diversity (PCoA)", "07_diversity/beta_pcoa.png", "PCoA ordination on Bray-Curtis and Jaccard distances",
  "Samples closer together have more similar communities. Axis labels give the variation each axis explains. Jaccard uses presence/absence only; Bray-Curtis also uses abundance.")}
{fig_block("Distance between samples", "08_figures/sample_distance_heatmap.png", "Bray-Curtis distance matrix",
  "Same information as the ordination, as numbers: 0 means identical composition, 1 means no shared ASVs.")}
<h3>PERMANOVA</h3>{perm_html}
<p class="note">With few samples per group the permutation test has little power (a small p-value is impossible below roughly 4 samples per group). Treat it as descriptive then.</p>
</section>

<section id="methods"><h2>Methods &amp; parameters</h2>
<p class="note">Concatenate per barcode, trim adapters/barcodes (porechop_abi), length window and quality filter (seqkit, chopper),
cluster and build consensus ASVs (vsearch), classify (SINTAX / Kraken2), rarefy, then alpha/beta diversity (Python).</p>
{params_html}
<h3>Sample sheet</h3>{table(sheet)}
</section>
<footer>Figures are also saved individually as PNG and SVG in <code>results/08_figures/</code> and <code>results/07_diversity/</code>.</footer>
</main></body></html>"""

Path(args.out).write_text(page)
print(f"report written: {args.out} ({len(page) / 1e6:.1f} MB)")
