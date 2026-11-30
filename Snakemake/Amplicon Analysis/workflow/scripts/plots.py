"""Figures for the 16S pipeline (matplotlib only). Writes PNG (+ SVG) into --outdir.

  read_length_distribution   read length before/after filtering, with the length window
  read_quality_distribution  mean read quality before/after filtering, with the Q threshold
  read_fate                  where reads were lost (trimming / length / quality / not assigned to an ASV)
  rarefaction_curves         expected ASV richness vs sequencing depth (exact, Hurlbert 1971)
  genus_heatmap              top genera x samples, samples clustered (Bray-Curtis, average linkage)
  sample_distance_heatmap    Bray-Curtis distance between samples
"""
import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import PowerNorm
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.special import gammaln

ap = argparse.ArgumentParser()
ap.add_argument("--sample-sheet", required=True)
ap.add_argument("--group-column", default="")
ap.add_argument("--read-tracking", required=True)
ap.add_argument("--asv-table", required=True)
ap.add_argument("--taxonomy", required=True)
ap.add_argument("--hist-dir", required=True)
ap.add_argument("--min-length", type=float, required=True)
ap.add_argument("--max-length", type=float, required=True)
ap.add_argument("--min-quality", type=float, required=True)
ap.add_argument("--min-depth", type=int, default=1000)
ap.add_argument("--depth", type=int, default=0)
ap.add_argument("--outdir", required=True)
args = ap.parse_args()

out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

table = pd.read_csv(args.asv_table, sep="\t", index_col=0)
tax = pd.read_csv(args.taxonomy, sep="\t", index_col=0)
sheet = pd.read_csv(args.sample_sheet, dtype=str).set_index("sample_id")
tracking = pd.read_csv(args.read_tracking, sep="\t", index_col=0)
samples = list(table.columns)
group_col = args.group_column.strip()

# ---- colours: by group when given, otherwise per sample --------------------------------------------
if group_col and group_col in sheet.columns:
    groups = sheet.loc[samples, group_col]
    levels = sorted(groups.unique())
    gcol = {g: plt.get_cmap("tab10")(i % 10) for i, g in enumerate(levels)}
    colour = {s: gcol[groups[s]] for s in samples}
    legend_handles = [Patch(color=gcol[g], label=g) for g in levels]
else:
    groups = None
    cmap = plt.get_cmap("tab20")
    colour = {s: cmap(i % 20) for i, s in enumerate(samples)}
    legend_handles = [Patch(color=colour[s], label=s) for s in samples] if len(samples) <= 14 else []


def save(fig, name):
    fig.savefig(out / f"{name}.png", dpi=200, bbox_inches="tight")
    fig.savefig(out / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)


def message_figure(name, text, size=(6, 2.5)):
    fig, ax = plt.subplots(figsize=size)
    ax.text(0.5, 0.5, text, ha="center", va="center", wrap=True)
    ax.set_axis_off()
    save(fig, name)


# ---- 1/2. read length and quality before vs after filtering -----------------------------------------
BIN = {"length": 20.0, "quality": 0.5}  # must match read_hist.py


def load_hist(stage, sample, kind):
    """Fraction of reads per bin on a contiguous grid (empty bins = 0, so lines never cross gaps)."""
    p = Path(args.hist_dir) / stage / f"{sample}.tsv"
    if not p.exists() or p.stat().st_size == 0:
        return None
    d = pd.read_csv(p, sep="\t")
    d = d[d["kind"] == kind]
    if d.empty:
        return None
    step = BIN[kind]
    idx = np.round(d["bin_start"].to_numpy(float) / step).astype(int)
    full = np.zeros(idx.max() - idx.min() + 3)
    full[idx - idx.min() + 1] = d["count"].to_numpy(float)
    centres = (np.arange(idx.min() - 1, idx.max() + 2) + 0.5) * step
    return centres, full / full.sum()


for kind, name, xlabel in [("length", "read_length_distribution", "Read length (bp)"),
                           ("quality", "read_quality_distribution", "Mean read quality (Q)")]:
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    for s in samples:
        for stage, ls, alpha in [("01_concat", "--", 0.45), ("04_qfilter", "-", 0.95)]:
            h = load_hist(stage, s, kind)
            if h is not None:
                ax.plot(h[0], h[1] * 100, color=colour[s], ls=ls, alpha=alpha, lw=1.3, drawstyle="steps-mid")
    if kind == "length":
        ax.axvspan(args.min_length, args.max_length, color="#2a9d8f", alpha=0.10, lw=0)
        ax.axvline(args.min_length, color="#2a9d8f", lw=0.8)
        ax.axvline(args.max_length, color="#2a9d8f", lw=0.8)
    else:
        ax.axvline(args.min_quality, color="#2a9d8f", lw=1.0)
        ax.axvspan(args.min_quality, ax.get_xlim()[1], color="#2a9d8f", alpha=0.10, lw=0)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("% of reads in bin")
    style = [Line2D([], [], color="#555", ls="--", label="before filtering (raw)"),
             Line2D([], [], color="#555", ls="-", label="after filtering"),
             Patch(color="#2a9d8f", alpha=0.25, label="accepted range")]
    ax.legend(handles=style + legend_handles, fontsize=7, frameon=False, loc="upper left",
              bbox_to_anchor=(1.01, 1.0))
    ax.set_title(xlabel.split(" (")[0] + " distribution")
    save(fig, name)

# ---- 3. read fate ------------------------------------------------------------------------------
t = tracking.reindex(samples)
raw = t["01_concat"].astype(float)
fate = pd.DataFrame({
    "Assigned to an ASV": t["05_assigned_to_ASV"],
    "Lost: not matched to an ASV": t["04_qfilter"] - t["05_assigned_to_ASV"],
    "Lost: quality filter": t["03_length"] - t["04_qfilter"],
    "Lost: length filter": t["02_trimmed"] - t["03_length"],
    "Lost: adapter/primer trimming": t["01_concat"] - t["02_trimmed"],
}).clip(lower=0)
pct = fate.div(raw, axis=0) * 100
fate_colours = ["#2a9d8f", "#9b8bb4", "#e76f51", "#f4a261", "#e9c46a"]
fig, ax = plt.subplots(figsize=(8, max(2.4, 0.42 * len(samples) + 1.3)))
order = pct["Assigned to an ASV"].sort_values().index
left = np.zeros(len(order))
for col, c in zip(pct.columns, fate_colours):
    ax.barh(order, pct.loc[order, col], left=left, color=c, label=col, edgecolor="white", lw=0.5)
    for y, (l, v) in enumerate(zip(left, pct.loc[order, col])):
        if v >= 6:
            ax.text(l + v / 2, y, f"{v:.0f}%", ha="center", va="center", fontsize=7, color="black")
    left += pct.loc[order, col].to_numpy()
ax.set_xlim(0, 100)
ax.set_xlabel("% of raw reads")
ax.set_title("What happened to each sample's reads")
ax.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
save(fig, "read_fate")

# ---- 4. rarefaction curves (exact expected richness) ---------------------------------------------
def expected_richness(counts, n):
    c = counts[counts > 0].astype(float)
    N = c.sum()
    n = np.asarray(n, float)
    res = np.empty(len(n))
    for k, nk in enumerate(n):
        if nk >= N:
            res[k] = len(c)
            continue
        ok = (N - c) >= nk
        term = np.ones(len(c))
        term[ok] = 1 - np.exp(gammaln(N - c[ok] + 1) + gammaln(N - nk + 1)
                              - gammaln(N - c[ok] - nk + 1) - gammaln(N + 1))
        res[k] = term.sum()
    return res


depths = table.sum(axis=0)
retained = depths[depths >= args.min_depth]
use_depth = args.depth if args.depth > 0 else (int(retained.min()) if len(retained) else 0)
fig, ax = plt.subplots(figsize=(7.5, 4))
for s in samples:
    n = np.unique(np.linspace(0, depths[s], 40).astype(int))[1:]
    excluded = depths[s] < args.min_depth or (use_depth and depths[s] < use_depth)
    ax.plot(n, expected_richness(table[s].to_numpy(), n), color=colour[s], lw=1.4,
            ls=":" if excluded else "-")
if use_depth:
    ax.axvline(use_depth, color="#444", lw=0.9, ls="--")
    ax.text(use_depth, ax.get_ylim()[1], f"rarefaction depth {use_depth:,} ", va="top", ha="right", fontsize=7)
ax.set_xlabel("Reads sampled")
ax.set_ylabel("Expected ASVs")
ax.set_title("Rarefaction curves (dotted = excluded from diversity analysis)")
ax.legend(handles=legend_handles, fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
save(fig, "rarefaction_curves")

# ---- 5/6. heatmaps ---------------------------------------------------------------------------------
def label_of(row):
    for rank in ("Genus", "Family", "Order", "Class", "Phylum"):
        v = row.get(rank, "Unclassified")
        if v != "Unclassified":
            return v if rank == "Genus" else f"{v} (genus unclassified)"
    return "Unclassified"


tax = tax.reindex(table.index)
labels = tax.apply(label_of, axis=1)
by_label = table.groupby(labels).sum()
rel = by_label / by_label.sum(axis=0) * 100          # % of reads, per sample
prop = (table / table.sum(axis=0)).T.to_numpy()      # samples x ASVs, for distances


def sample_order():
    """Hierarchical clustering of samples; returns (order, linkage or None)."""
    if len(samples) < 3:
        return list(range(len(samples))), None
    d = pdist(prop, "braycurtis")
    if not np.isfinite(d).all():
        return list(range(len(samples))), None
    z = linkage(d, "average")
    return dendrogram(z, no_plot=True)["leaves"], z


order, z = sample_order()
ordered = [samples[i] for i in order]


def group_bar(ax, names):
    if groups is None:
        ax.set_axis_off()
        return
    for i, s in enumerate(names):
        ax.add_patch(plt.Rectangle((i, 0), 1, 1, color=colour[s]))
    ax.set_xlim(0, len(names))
    ax.set_ylim(0, 1)
    ax.set_axis_off()


top = rel.mean(axis=1).sort_values(ascending=False).head(25).index
M = rel.loc[top, ordered]
n_sample, n_tax = M.shape[1], M.shape[0]
fig = plt.figure(figsize=(max(5.5, 0.55 * n_sample + 3.2), max(3.6, 0.27 * n_tax + 2.2)))
gs = GridSpec(3, 2, height_ratios=[0.9 if z is not None else 0.001, 0.14 if groups is not None else 0.001, 6],
              width_ratios=[40, 1], hspace=0.04, wspace=0.04)
ax_d, ax_g, ax_h, ax_c = (fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]),
                          fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1]))
if z is not None:
    dendrogram(z, ax=ax_d, no_labels=True, color_threshold=0, above_threshold_color="#555")
    ax_d.set_axis_off()
else:
    ax_d.set_axis_off()
group_bar(ax_g, ordered)
vmax = max(float(M.to_numpy().max()), 1.0)
im = ax_h.imshow(M.to_numpy(), aspect="auto", cmap="viridis", norm=PowerNorm(0.5, vmin=0, vmax=vmax))
ax_h.set_xticks(range(n_sample), ordered, rotation=60, ha="right")
ax_h.set_yticks(range(n_tax), M.index, fontsize=8)
if n_sample * n_tax <= 500:
    for i in range(n_tax):
        for j in range(n_sample):
            v = M.iat[i, j]
            if v >= 1:
                ax_h.text(j, i, f"{v:.0f}" if v >= 10 else f"{v:.1f}", ha="center", va="center", fontsize=6,
                          color="white" if v < vmax * 0.35 else "black")
fig.colorbar(im, cax=ax_c, label="% of reads")
fig.suptitle(f"Top {n_tax} genera (samples clustered by Bray-Curtis)", y=0.995, fontsize=10)
if groups is not None:
    ax_h.legend(handles=legend_handles, fontsize=7, frameon=False, loc="upper left",
                bbox_to_anchor=(1.12, 1.0), title=group_col, title_fontsize=7)
save(fig, "genus_heatmap")

if len(samples) < 2:
    message_figure("sample_distance_heatmap", "A distance heatmap needs at least 2 samples")
else:
    D = squareform(pdist(prop[order], "braycurtis"))
    fig, ax = plt.subplots(figsize=(max(4.6, 0.5 * len(samples) + 2.4), max(4, 0.5 * len(samples) + 1.6)))
    im = ax.imshow(D, cmap="viridis_r", vmin=0, vmax=1)
    ax.set_xticks(range(len(samples)), ordered, rotation=60, ha="right")
    ax.set_yticks(range(len(samples)), ordered)
    if len(samples) <= 14:
        for i in range(len(samples)):
            for j in range(len(samples)):
                ax.text(j, i, f"{D[i, j]:.2f}", ha="center", va="center", fontsize=6,
                        color="white" if D[i, j] > 0.5 else "black")
    fig.colorbar(im, ax=ax, label="Bray-Curtis distance", shrink=0.8)
    ax.set_title("Between-sample distance (0 = identical, 1 = no shared ASVs)")
    save(fig, "sample_distance_heatmap")
print("figures written to", out)
