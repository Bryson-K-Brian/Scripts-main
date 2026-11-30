#!/usr/bin/env python3
"""Open-reading-frame check for ASVs of protein-coding markers (COI).

A real COI sequence has at least one reading frame without stop codons. Nuclear mitochondrial pseudogenes (NUMTs)
and sequencing artefacts usually do not. Each ASV is translated in all six frames; the best frame's stop-codon
count decides: 0 = pass. Results go to a TSV; with --mode drop, failing ASVs are also removed from the FASTA.

Caveat for Nanopore data: homopolymer indels that survive in a consensus shift the frame and can make a real
sequence look like a pseudogene, which is why the default mode is "flag", not "drop".
"""
import argparse
import itertools
import sys

BASES = "TCAG"
STANDARD = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = ["".join(c) for c in itertools.product(BASES, repeat=3)]

# NCBI translation tables, expressed as differences from the standard code
OVERRIDES = {
    1: {},
    2: {"TGA": "W", "ATA": "M", "AGA": "*", "AGG": "*"},   # vertebrate mitochondrial
    4: {"TGA": "W"},                                        # mold/protozoan mitochondrial
    5: {"TGA": "W", "ATA": "M", "AGA": "S", "AGG": "S"},   # invertebrate mitochondrial
    9: {"TGA": "W", "AAA": "N", "AGA": "S", "AGG": "S"},   # echinoderm/flatworm mitochondrial
}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def table(code):
    if code not in OVERRIDES:
        sys.exit(f"genetic_code {code} is not supported here (use one of {sorted(OVERRIDES)})")
    t = dict(zip(CODONS, STANDARD))
    t.update(OVERRIDES[code])
    return t


def translate(seq, t, frame):
    return "".join(t.get(seq[i:i + 3], "X") for i in range(frame, len(seq) - 2, 3))


def best_frame(seq, t):
    """(stop count, strand, frame 1-3, protein) of the frame with the fewest stop codons."""
    rc = seq.translate(COMP)[::-1]
    best = None
    for strand, s in (("+", seq), ("-", rc)):
        for f in range(3):
            prot = translate(s, t, f)
            cand = (prot.count("*"), strand, f + 1, prot)
            if best is None or cand[0] < best[0]:
                best = cand
    return best


def read_fasta(path):
    name, parts = None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(parts)
            name, parts = line[1:], []
        elif line:
            parts.append(line)
    if name is not None:
        yield name, "".join(parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True, help="FASTA of retained ASVs")
    ap.add_argument("--report", required=True, help="TSV: one row per ASV")
    ap.add_argument("--genetic-code", type=int, default=0, help="0 = marker is not protein coding")
    ap.add_argument("--mode", default="off", choices=["off", "flag", "drop"])
    args = ap.parse_args()

    active = args.genetic_code != 0 and args.mode != "off"
    t = table(args.genetic_code) if active else None
    n_fail = n_total = 0
    with open(args.out, "w") as fa, open(args.report, "w") as rep:
        rep.write("ASV\tlength\torf_check\tstop_codons\tframe\n")
        for name, seq in read_fasta(args.inp):
            n_total += 1
            asv = name.split(";")[0]
            seq = seq.upper()
            if not active:
                rep.write(f"{asv}\t{len(seq)}\tnot_applicable\t\t\n")
                fa.write(f">{name}\n{seq}\n")
                continue
            stops, strand, frame, _ = best_frame(seq, t)
            ok = stops == 0
            n_fail += not ok
            rep.write(f"{asv}\t{len(seq)}\t{'pass' if ok else 'fail'}\t{stops}\t{strand}{frame}\n")
            if ok or args.mode == "flag":
                fa.write(f">{name}\n{seq}\n")
    if active:
        print(f"{n_total} ASVs checked with genetic code {args.genetic_code}: {n_fail} without an open reading frame"
              + (" (removed)" if args.mode == "drop" else " (flagged)"))
    else:
        print(f"{n_total} ASVs; open-reading-frame check not applicable")


if __name__ == "__main__":
    main()
