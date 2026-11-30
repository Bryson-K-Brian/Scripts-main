#!/usr/bin/env python3
"""Turn Kraken2 per-sequence output into the pipeline's taxonomy table (same columns as parse_sintax.py).

Kraken2 assigns each ASV a taxonomy ID (the LCA of its k-mer hits). The lineage is rebuilt from the NCBI-style
nodes.dmp / names.dmp that ship with the database (<db>/taxonomy/), so no extra tools or downloads are needed.
Ranks below the Kraken2 assignment are reported as Unclassified.
"""
import argparse
import sys

import pandas as pd

RANKS = [("Domain", ("superkingdom", "domain")), ("Phylum", ("phylum",)), ("Class", ("class",)),
         ("Order", ("order",)), ("Family", ("family",)), ("Genus", ("genus",)), ("Species", ("species",))]

ap = argparse.ArgumentParser()
ap.add_argument("--kraken", required=True, help="kraken2 --output file")
ap.add_argument("--taxonomy-dir", required=True, help="directory with nodes.dmp and names.dmp")
ap.add_argument("--asvs", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--first-rank-name", default="Domain", help="Domain or Kingdom")
args = ap.parse_args()
# Kingdom-named top rank (COI, ITS, 12S): prefer the NCBI "kingdom" (Fungi, Metazoa) over the superkingdom
if args.first_rank_name == "Kingdom":
    RANKS[0] = ("Kingdom", ("kingdom", "superkingdom", "domain"))

# ---- ASV order and sizes
asv_ids, sizes = [], {}
with open(args.asvs) as fh:
    for line in fh:
        if line.startswith(">"):
            parts = line[1:].strip().split(";")
            asv_ids.append(parts[0])
            for p in parts[1:]:
                if p.startswith("size="):
                    sizes[parts[0]] = int(p[5:])

# ---- kraken2 assignments
assigned = {}
with open(args.kraken) as fh:
    for line in fh:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 3:
            continue
        taxid = int(cols[2]) if cols[0] == "C" and cols[2].isdigit() else 0
        assigned[cols[1].split(";")[0]] = taxid
needed = {t for t in assigned.values() if t}

# ---- lineage from nodes.dmp / names.dmp
lineage, names, own_rank = {}, {}, {}
if needed:
    nodes = f"{args.taxonomy_dir}/nodes.dmp"
    namesf = f"{args.taxonomy_dir}/names.dmp"
    parent, rank = {}, {}
    try:
        with open(nodes) as fh:
            for line in fh:
                p = line.split("\t|\t", 3)
                tid = int(p[0])
                parent[tid] = int(p[1])
                rank[tid] = sys.intern(p[2])
    except FileNotFoundError:
        sys.exit(f"{nodes} not found. Kraken2 databases built with `kraken2-build --clean` drop it; "
                 "set kraken_taxonomy_dir to a directory containing nodes.dmp and names.dmp.")
    wanted = set()
    for start in needed:
        chain, seen, t = [], set(), start
        while t in parent and t not in seen:
            seen.add(t)
            chain.append(t)
            if parent[t] == t:  # root
                break
            t = parent[t]
        lineage[start] = chain  # start taxid first, root last
        wanted.update(chain)
    with open(namesf) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t|\t")
            if len(p) >= 4 and p[3].startswith("scientific name"):
                tid = int(p[0])
                if tid in wanted:
                    names[tid] = p[1]
    for t in needed:
        own_rank[t] = rank.get(t, "no rank")
    missing = [t for t in needed if t not in parent]
    if missing:
        print(f"warning: {len(missing)} taxids not found in {nodes}: {missing[:5]}", file=sys.stderr)

    def ranks_of(tid):
        found = {}
        for anc in lineage.get(tid, []):
            r = rank.get(anc)
            for out_name, aliases in RANKS:
                if r in aliases and out_name not in found:
                    found[out_name] = names.get(anc, str(anc))
            if r == "kingdom" and RANKS[0][0] == "Domain" and "Domain" not in found:
                found.setdefault("_kingdom", names.get(anc, str(anc)))
        if RANKS[0][0] == "Domain" and "Domain" not in found and "_kingdom" in found:
            found["Domain"] = found["_kingdom"]
        return found
else:
    def ranks_of(tid):
        return {}

rows = []
for asv in asv_ids:
    tid = assigned.get(asv, 0)
    found = ranks_of(tid) if tid else {}
    row = {"ASV": asv, "cluster_reads": sizes.get(asv)}
    for out_name, _ in RANKS:
        row[out_name] = found.get(out_name, "Unclassified")
        row[f"{out_name}_conf"] = None
    kept = [row[r] for r, _ in RANKS if row[r] != "Unclassified"]
    row["Taxon"] = ";".join(kept) if kept else "Unclassified"
    row["kraken_taxid"] = tid
    row["kraken_assigned_rank"] = own_rank.get(tid, "unclassified")
    rows.append(row)

out = pd.DataFrame(rows)
out.to_csv(args.out, sep="\t", index=False)
n = int((out["kraken_taxid"] != 0).sum())
g = int((out["Genus"] != "Unclassified").sum())
print(f"{len(out)} ASVs; {n} classified by Kraken2; {g} resolved to genus")
