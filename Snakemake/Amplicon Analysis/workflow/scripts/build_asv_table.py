"""Build an ASV x sample count table from per-sample vsearch hit files (query, target, identity)."""
import argparse

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--asvs", required=True, help="ASV FASTA (defines ASV order)")
ap.add_argument("--samples", nargs="+", required=True)
ap.add_argument("--hits", nargs="+", required=True, help="one hit file per sample, same order")
ap.add_argument("--min-reads", type=int, default=0,
                help="drop ASVs that hold fewer reads than this after reads are mapped back")
ap.add_argument("--out", required=True)
args = ap.parse_args()

if len(args.samples) != len(args.hits):
    raise SystemExit("--samples and --hits must have the same length")

asv_ids = []
with open(args.asvs) as fh:
    for line in fh:
        if line.startswith(">"):
            asv_ids.append(line[1:].strip().split(";")[0])

table = pd.DataFrame(0, index=asv_ids, columns=args.samples, dtype=int)
for sample, path in zip(args.samples, args.hits):
    try:
        hits = pd.read_csv(path, sep="\t", header=None, names=["query", "target", "identity"])
    except pd.errors.EmptyDataError:
        continue
    # --maxaccepts > 1 can return tied hits: keep exactly one (the most similar) per read
    hits = hits.sort_values("identity", ascending=False, kind="stable").drop_duplicates("query")
    # vsearch keeps ';size=..' in target labels when present
    counts = hits["target"].str.split(";").str[0].value_counts()
    table.loc[counts.index, sample] = counts.values

dropped = table.index[table.sum(axis=1) < args.min_reads]
if len(dropped):
    print(f"dropped {len(dropped)} ASV(s) with fewer than {args.min_reads} reads after mapping: "
          + ", ".join(f"{a} ({int(table.loc[a].sum())})" for a in dropped))
    table = table.drop(index=dropped)
table.index.name = "ASV"
table.to_csv(args.out, sep="\t")
print(f"{len(asv_ids)} ASVs x {len(args.samples)} samples; "
      f"{int(table.values.sum())} reads assigned")
