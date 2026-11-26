"""Alpha/beta diversity, PERMANOVA and taxonomy barplots from an ASV count table.

Alpha (rarefied): observed ASVs, Shannon (log2, as in QIIME 2), Simpson (1-D), Chao1 (bias-corrected).
Beta  (rarefied): Bray-Curtis and Jaccard (presence/absence), PCoA, PERMANOVA by --group-column.
"""
import argparse
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from skbio import DistanceMatrix
from skbio.stats.distance import permanova
from skbio.stats.ordination import pcoa

ap = argparse.ArgumentParser()
ap.add_argument("--table", required=True)
ap.add_argument("--taxonomy", required=True)
ap.add_argument("--sample-sheet", required=True)
ap.add_argument("--group-column", default="")
ap.add_argument("--min-depth", type=int, default=1000)
ap.add_argument("--depth", type=int, default=0)
ap.add_argument("--outdir", required=True)
ap.add_argument("--seed", type=int, default=42)
args = ap.parse_args()

out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(args.seed)

table = pd.read_csv(args.table, sep="\t", index_col=0)
tax = pd.read_csv(args.taxonomy, sep="\t", index_col=0)
sheet = pd.read_csv(args.sample_sheet, dtype=str).set_index("sample_id")

group_col = args.group_column.strip()
if group_col and group_col not in sheet.columns:
    sys.exit(f"group_column '{group_col}' is not a column of the sample sheet")

# ---- depth filtering and rarefaction ------------------------------------
depths = table.sum(axis=0)
keep = depths[depths >= args.min_depth].index.tolist()
dropped = [s for s in table.columns if s not in keep]
if dropped:
    print(f"Excluded (< {args.min_depth} reads): {dropped}", file=sys.stderr)
if not keep:
    sys.exit(f"No sample has at least {args.min_depth} reads assigned to ASVs")
depth = args.depth if args.depth > 0 else int(depths[keep].min())
too_small = [s for s in keep if depths[s] < depth]
if too_small:
    print(f"Excluded (< rarefaction depth {depth}): {too_small}", file=sys.stderr)
    keep = [s for s in keep if s not in too_small]
print(f"Rarefying {len(keep)} samples to {depth} reads", file=sys.stderr)

table = table[keep]
rare = pd.DataFrame(
    {s: rng.multivariate_hypergeometric(table[s].to_numpy(), depth) for s in keep},
    index=table.index,
)
rare = rare.loc[rare.sum(axis=1) > 0]
rare.index.name = "ASV"
rare.to_csv(out / "rarefied_table.tsv", sep="\t")


# ---- alpha diversity ----------------------------------------------------
def alpha(counts):
    c = counts[counts > 0].astype(float)
    n = c.sum()
    p = c / n
    f1, f2 = (c == 1).sum(), (c == 2).sum()
    return {
        "observed_asvs": len(c),
        "shannon": float(-(p * np.log2(p)).sum()),
        "simpson": float(1 - (p**2).sum()),
        "chao1": float(len(c) + f1 * (f1 - 1) / (2 * (f2 + 1))),
        "reads_rarefied": int(n),
    }


adf = pd.DataFrame({s: alpha(rare[s].to_numpy()) for s in keep}).T
adf.index.name = "sample"
if group_col:
    adf[group_col] = sheet.loc[adf.index, group_col].values
adf.to_csv(out / "alpha_diversity.tsv", sep="\t")

# ---- beta diversity -----------------------------------------------------
X = rare.T.to_numpy().astype(float)
bray = squareform(pdist(X, "braycurtis"))
jac = squareform(pdist(X > 0, "jaccard"))
for name, mat in [("bray_curtis", bray), ("jaccard", jac)]:
    pd.DataFrame(mat, index=keep, columns=keep).to_csv(
        out / f"{name}_distance.tsv", sep="\t"
    )

groups = sheet.loc[keep, group_col] if group_col else None
perm_rows = []
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
cmap = plt.get_cmap("tab10")
for ax, (name, mat) in zip(axes, [("Bray-Curtis", bray), ("Jaccard", jac)]):
    if len(keep) < 3:
        ax.text(0.5, 0.5, "PCoA needs >= 3 samples", ha="center", va="center")
        ax.set_axis_off()
        continue
    if not np.any(mat):
        ax.text(0.5, 0.5, f"{name}: all distances are 0\n(every sample has identical composition)",
                ha="center", va="center")
        ax.set_axis_off()
        perm_rows.append({"metric": name, "note": "all distances are 0; PERMANOVA not defined"})
        continue
    dm = DistanceMatrix(mat, ids=keep)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = pcoa(dm)
    coords = res.samples.iloc[:, :2]
    coords.columns = ["PC1", "PC2"]
    coords.to_csv(out / f"pcoa_{name.lower().replace('-', '_')}.tsv", sep="\t")
    prop = res.proportion_explained.iloc[:2] * 100
    if group_col:
        for i, g in enumerate(sorted(groups.unique())):
            sel = [s for s in keep if groups[s] == g]
            ax.scatter(coords.loc[sel, "PC1"], coords.loc[sel, "PC2"],
                       color=cmap(i % 10), label=g, s=60, edgecolor="k", linewidth=0.5)
        ax.legend(title=group_col, frameon=False)
    else:
        ax.scatter(coords["PC1"], coords["PC2"], s=60, edgecolor="k", linewidth=0.5)
    for s in keep:
        ax.annotate(s, (coords.loc[s, "PC1"], coords.loc[s, "PC2"]),
                    fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({prop.iloc[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({prop.iloc[1]:.1f}%)")
    ax.set_title(name)
    if not group_col:
        perm_rows.append({"metric": name, "note": "no group_column set"})
    elif groups.nunique() > 1 and groups.nunique() < len(keep):
        try:
            r = permanova(dm, groups.to_frame("g"), column="g", permutations=999, seed=args.seed)
            perm_rows.append({"metric": name, "n_samples": len(keep),
                              "n_groups": int(groups.nunique()),
                              "pseudo_F": float(r["test statistic"]),
                              "p_value": float(r["p-value"]), "permutations": 999})
        except Exception as e:  # too few samples per group etc.
            perm_rows.append({"metric": name, "note": f"PERMANOVA failed: {e}"})
    else:
        perm_rows.append({"metric": name, "note": "PERMANOVA needs >= 2 groups and fewer groups than samples"})
fig.tight_layout()
fig.savefig(out / "beta_pcoa.png", dpi=200)
plt.close(fig)

if not perm_rows:
    note = ("no group_column set" if not group_col
            else "PERMANOVA needs >= 2 groups and fewer groups than samples")
    perm_rows = [{"metric": "NA", "note": note}]
pd.DataFrame(perm_rows).to_csv(out / "permanova.tsv", sep="\t", index=False)

# ---- alpha plot ---------------------------------------------------------
metrics = [("observed_asvs", "Observed ASVs"), ("shannon", "Shannon (log2)"),
           ("simpson", "Simpson (1-D)"), ("chao1", "Chao1")]
fig, axes = plt.subplots(1, 4, figsize=(14, 3.8))
for ax, (m, title) in zip(axes, metrics):
    if group_col:
        labs = sorted(adf[group_col].unique())
        data = [adf.loc[adf[group_col] == g, m].to_numpy() for g in labs]
        ax.boxplot(data, tick_labels=labs, showfliers=False)
        for i, d in enumerate(data, start=1):
            ax.scatter(rng.normal(i, 0.04, len(d)), d, color=cmap((i - 1) % 10),
                       edgecolor="k", linewidth=0.5, zorder=3)
    else:
        ax.bar(range(len(keep)), adf[m], color="#4c72b0")
        ax.set_xticks(range(len(keep)), keep, rotation=60, ha="right", fontsize=7)
    ax.set_title(title)
fig.tight_layout()
fig.savefig(out / "alpha_diversity.png", dpi=200)
plt.close(fig)

# ---- taxonomy barplots (relative abundance, un-rarefied retained samples) ----
fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
for ax, rank in zip(axes, ["Phylum", "Genus"]):
    agg = table.join(tax[rank]).groupby(rank).sum()
    rel = agg / agg.sum(axis=0)
    top = rel.mean(axis=1).sort_values(ascending=False).head(10).index
    plot = rel.loc[top]
    if len(rel) > len(top):
        plot.loc["Other"] = rel.drop(top).sum(axis=0)
    plot.T.plot(kind="bar", stacked=True, ax=ax, width=0.85, colormap="tab20", legend=False)
    ax.set_ylabel("Relative abundance")
    ax.set_xlabel("")
    ax.set_title(rank)
    ax.tick_params(axis="x", labelrotation=60, labelsize=7)
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(out / "taxa_barplot.png", dpi=200)
plt.close(fig)
print("done")
