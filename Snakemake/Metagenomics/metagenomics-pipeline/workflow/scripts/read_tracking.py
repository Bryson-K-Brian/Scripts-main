"""Merge `seqkit stats -T` outputs (results/stats/<stage>/<sample>.tsv) into one table."""
import argparse
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--stats", nargs="+", required=True)
ap.add_argument("--asv-table", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

rows = []
for p in map(Path, args.stats):
    df = pd.read_csv(p, sep="\t")
    rows.append({
        "sample": p.name[: -len(".tsv")],
        "stage": p.parent.name,
        "reads": int(df["num_seqs"].iloc[0]),
        "bases": int(df["sum_len"].iloc[0]),
    })
long = pd.DataFrame(rows)
reads = long.pivot(index="sample", columns="stage", values="reads")

asv = pd.read_csv(args.asv_table, sep="\t", index_col=0).sum(axis=0).rename("05_assigned_to_ASV")
reads = reads.join(asv)
reads["pct_retained"] = (100 * reads["05_assigned_to_ASV"] / reads["01_concat"]).round(1)
reads.index.name = "sample"
reads.to_csv(args.out, sep="\t")
