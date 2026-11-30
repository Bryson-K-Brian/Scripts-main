"""Parse vsearch --sintax tabbed output into one row per ASV with rank columns.

SINTAX column 2 looks like: d:Bacteria(1.00),p:Firmicutes(0.98),...,g:Bacillus(0.61)
Ranks whose confidence is below --cutoff are reported as unclassified.
"""
import argparse
import re

import pandas as pd

RANKS = [("d", "Domain"), ("p", "Phylum"), ("c", "Class"), ("o", "Order"),
         ("f", "Family"), ("g", "Genus"), ("s", "Species")]  # first entry is renamed by --first-rank-name
PAT = re.compile(r"([a-z]):([^,(]*)\(([0-9.]+)\)")

ap = argparse.ArgumentParser()
ap.add_argument("--in", dest="inp", help="vsearch --tabbedout file")
ap.add_argument("--no-db", action="store_true", help="no reference database: mark every ASV Unclassified")
ap.add_argument("--asvs", required=True)
ap.add_argument("--cutoff", type=float, default=0.8)
ap.add_argument("--first-rank-name", default="Domain", help="label of the top rank (Domain, Kingdom)")
ap.add_argument("--out", required=True)
args = ap.parse_args()
RANKS[0] = (RANKS[0][0], args.first_rank_name)

asv_ids, sizes = [], {}
with open(args.asvs) as fh:
    for line in fh:
        if line.startswith(">"):
            parts = line[1:].strip().split(";")
            asv_ids.append(parts[0])
            for p in parts[1:]:
                if p.startswith("size="):
                    sizes[parts[0]] = int(p[5:])

if not args.no_db and not args.inp:
    raise SystemExit("--in is required unless --no-db is given")

parsed = {}
if not args.no_db:
    with open(args.inp) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            asv = cols[0].split(";")[0]
            found = {}
            if len(cols) > 1 and cols[1]:
                for letter, name, conf in PAT.findall(cols[1]):
                    found[letter] = (name, float(conf))
            # top rank: databases such as UNITE carry both d:Eukaryota and k:Fungi; the kingdom is more informative
            if "k" in found and (args.first_rank_name == "Kingdom" or "d" not in found):
                found["d"] = found["k"]
            elif "k" in found and "d" in found:
                pass  # Domain-named top rank: keep d
            parsed[asv] = found

rows = []
for asv in asv_ids:
    found = parsed.get(asv, {})
    row = {"ASV": asv, "cluster_reads": sizes.get(asv)}
    last_ok = True
    for letter, rank in RANKS:
        name, conf = found.get(letter, (None, 0.0))
        if last_ok and name is not None and conf >= args.cutoff:
            row[rank] = name
            row[f"{rank}_conf"] = conf
        else:
            row[rank] = "Unclassified"
            row[f"{rank}_conf"] = conf if name is not None else None
            last_ok = False  # once a rank fails, deeper ranks are unclassified
    kept = [row[r] for _, r in RANKS if row[r] != "Unclassified"]
    row["Taxon"] = ";".join(kept) if kept else "Unclassified"
    rows.append(row)

out = pd.DataFrame(rows)
out.to_csv(args.out, sep="\t", index=False)
n_genus = int((out["Genus"] != "Unclassified").sum())
print(f"{len(out)} ASVs; {n_genus} classified to genus at cutoff {args.cutoff}")
