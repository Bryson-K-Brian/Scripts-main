"""Reduce `seqkit fx2tab -n -l -q` output (name, length, mean Q; read from stdin) to small histograms.

Keeps the plotting step cheap for multi-million-read samples: 20 bp length bins and 0.5 Q quality bins.
"""
import argparse
import sys
from collections import Counter

LEN_BIN, Q_BIN = 20, 0.5

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
args = ap.parse_args()

lengths, quals = Counter(), Counter()
for line in sys.stdin:
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 3:
        continue
    try:
        n, q = int(cols[1]), float(cols[2])
    except ValueError:
        continue
    lengths[(n // LEN_BIN) * LEN_BIN] += 1
    quals[int(q / Q_BIN) * Q_BIN] += 1

with open(args.out, "w") as fh:
    fh.write("kind\tbin_start\tcount\n")
    for b in sorted(lengths):
        fh.write(f"length\t{b}\t{lengths[b]}\n")
    for b in sorted(quals):
        fh.write(f"quality\t{b}\t{quals[b]}\n")
