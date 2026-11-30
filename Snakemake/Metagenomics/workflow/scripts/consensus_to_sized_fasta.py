"""Turn vsearch --consout headers ('centroid=<id>;seqs=<n>') into 'cluster_<i>;size=<n>'."""
import argparse
import re

ap = argparse.ArgumentParser()
ap.add_argument("--in", dest="inp", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()

n_in = 0
with open(args.inp) as fin, open(args.out, "w") as fout:
    for line in fin:
        if line.startswith(">"):
            n_in += 1
            m = re.search(r"seqs=(\d+)", line)
            if not m:
                raise SystemExit(f"No 'seqs=' in header: {line.strip()}")
            fout.write(f">cluster_{n_in};size={m.group(1)}\n")
        else:
            fout.write(line)
print(f"{n_in} cluster consensus sequences")
