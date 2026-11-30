#!/usr/bin/env python3
"""Convert a 16S reference database into SINTAX FASTA  (>id;tax=d:Bacteria,p:...,g:Genus,s:Species).

Supported inputs
  silva  native SILVA FASTA:   >AB000001.1.1500 Bacteria;Proteobacteria;...;Escherichia-Shigella;Escherichia coli
  unite  UNITE general FASTA:   >Name|ACC|SH|reps|k__Fungi;p__Ascomycota;...;s__Fusarium_oxysporum   (fungal ITS)
  pr2    PR2 positional FASTA:  >ACC.1.1800_U Eukaryota;Supergroup;Division;Subdivision;Class;Order;Family;Genus;Species
         (18S; 9 ranks, or 8 in older releases). PR2 "Division" is reported as the phylum-level rank and
         "Supergroup"/"Subdivision" are dropped, because the output uses one fixed set of 7 ranks.
  qiime  sequences + taxonomy: FASTA (or .qza) plus a taxonomy TSV (or .qza), as used by QIIME 1/2
         (Greengenes, SILVA-for-QIIME, ...). Taxon strings may use k__/d__/p__... prefixes, QIIME-1 D_0__...,
         or be plain 'Bacteria;Proteobacteria;...' (then ranks are assigned by position).

Everything may be gzip-compressed. RNA (U) is converted to DNA (T).
"""
import argparse
import gzip
import io
import re
import sys
import zipfile
from pathlib import Path

RANKS = "dpcofgs"
PREFIX = re.compile(r"^([A-Za-z])__(.*)$")
QIIME1 = re.compile(r"^D_(\d+)__(.*)$")
# "Incertae sedis" is NOT listed: it is a legitimate (if uninformative) rank name in fungal taxonomies, and
# cutting the lineage there would discard the genus and species below it.
JUNK = re.compile(r"^(uncultured|unidentified|unclassified|unassigned|metagenome|environmental[_ ]sample|"
                  r"ambiguous|no_hit)", re.I)


def log(msg):
    print(msg, file=sys.stderr)


def open_text(path):
    p = str(path)
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


class QZA:
    """Minimal reader for a QIIME 2 artifact (a zip file); no QIIME 2 install needed."""

    def __init__(self, path):
        self.z = zipfile.ZipFile(path)
        meta = [n for n in self.z.namelist() if n.endswith("/metadata.yaml") and n.count("/") == 1]
        self.type = ""
        if meta:
            for line in io.TextIOWrapper(self.z.open(meta[0])):
                if line.startswith("type:"):
                    self.type = line.split(":", 1)[1].strip()
        if "Classifier" in self.type:
            sys.exit(f"{path} is a trained QIIME 2 classifier ({self.type}), not a reference database. "
                     "Supply the reference sequences (FeatureData[Sequence]) and taxonomy "
                     "(FeatureData[Taxonomy]) artifacts instead.")

    def open_member(self, want):
        names = [n for n in self.z.namelist() if "/data/" in n and want(n)]
        if not names:
            sys.exit(f"No matching data file inside the .qza (type {self.type or 'unknown'})")
        return io.TextIOWrapper(self.z.open(names[0]))


def sequences_handle(path):
    if str(path).endswith(".qza"):
        return QZA(path).open_member(lambda n: re.search(r"\.(fasta|fa|fna)$", n))
    return open_text(path)


def taxonomy_handle(path):
    if str(path).endswith(".qza"):
        return QZA(path).open_member(lambda n: n.endswith(".tsv"))
    return open_text(path)


def read_fasta(handle):
    header, chunks = None, []
    for line in handle:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line[1:], []
        elif line:
            chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def clean(name):
    name = re.sub(r"[\s,;=|]+", "_", name.strip().strip("\"'"))
    return name.strip("_")


def is_junk(name):
    return not name or bool(JUNK.match(name))


def to_sintax(pairs):
    """pairs: [(rank_letter, name)] -> 'd:Bacteria,p:...'; stops at the first uninformative name."""
    out, seen = [], set()
    for letter, name in pairs:
        if is_junk(name):
            break
        if letter in seen:
            continue
        seen.add(letter)
        out.append(f"{letter}:{clean(name)}")
    return ",".join(out)


def silva_tax(lineage):
    parts = [p.strip() for p in lineage.split(";") if p.strip()]
    return list(zip(RANKS, parts[: len(RANKS)]))


def qiime_tax(taxon):
    parts = [p.strip() for p in taxon.split(";")]
    parts = [p for p in parts if p]
    pairs = []
    for i, tok in enumerate(parts):
        m, q1 = PREFIX.match(tok), QIIME1.match(tok)
        if m:
            letter = m.group(1).lower()
            letter = "d" if letter == "k" else letter
            if letter in RANKS:
                pairs.append((letter, m.group(2)))
        elif q1:
            idx = int(q1.group(1))
            if idx < len(RANKS):
                pairs.append((RANKS[idx], q1.group(2)))
        elif i < len(RANKS):
            pairs.append((RANKS[i], tok))  # plain lineage: positional
    return pairs


def unite_record(header):
    """UNITE general release: >Name|ACC|SH|reps|k__Fungi;p__...  -> (id, [(rank, name)])"""
    parts = header.split("|")
    lineage = parts[-1] if "__" in parts[-1] else ""
    ident = "_".join(parts[1:3]) if len(parts) >= 4 else parts[0]
    return ident, qiime_tax(lineage)


PR2_RANKS = {9: {0: "d", 2: "p", 4: "c", 5: "o", 6: "f", 7: "g", 8: "s"},   # Domain Supergroup Division Subdivision ...
             8: {0: "d", 2: "p", 3: "c", 4: "o", 5: "f", 6: "g", 7: "s"}}   # older: kingdom supergroup division ...


def pr2_tax(lineage):
    parts = [p.strip() for p in lineage.split(";") if p.strip()]
    mapping = PR2_RANKS.get(len(parts))
    if mapping is None:
        return []
    return [(mapping[i], parts[i]) for i in sorted(mapping)]


def load_qiime_taxonomy(path):
    tax = {}
    with taxonomy_handle(path) as fh:
        for n, line in enumerate(fh):
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 2:
                continue
            if n == 0 and cols[1].strip().lower() in ("taxon", "taxonomy", "lineage"):
                continue  # header
            if cols[0].startswith("#"):
                continue
            tax[cols[0].strip()] = cols[1]
    return tax


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--format", required=True, choices=["silva", "qiime", "unite", "pr2"])
    ap.add_argument("--db", required=True, help="sequences (FASTA / FASTA.gz / .qza)")
    ap.add_argument("--map", default="", help="taxonomy TSV / .qza (qiime format)")
    ap.add_argument("--domains", default="Bacteria,Archaea",
                    help="keep only these domains (comma-separated; empty keeps everything)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    keep = {d.strip().lower() for d in args.domains.split(",") if d.strip()}
    qtax = None
    if args.format == "qiime":
        if not args.map:
            sys.exit("qiime format needs a taxonomy file: set taxonomy_map (TSV or .qza)")
        qtax = load_qiime_taxonomy(args.map)
        log(f"taxonomy entries read: {len(qtax)}")

    n_out = n_notax = n_domain = n_junk = n_euk = 0
    with sequences_handle(args.db) as fh, open(args.out, "w") as out:
        for header, seq in read_fasta(fh):
            ident = header.split()[0]
            if args.format == "silva":
                pairs = silva_tax(header[len(ident):])
            elif args.format == "pr2":
                pairs = pr2_tax(header[len(ident):])
            elif args.format == "unite":
                ident, pairs = unite_record(header)
            else:
                taxon = qtax.get(ident)
                if taxon is None:
                    n_notax += 1
                    continue
                pairs = qiime_tax(taxon)
            if keep and pairs and pairs[0][0] == "d" and pairs[0][1].strip().lower() not in keep:
                n_domain += 1
                continue
            tax = to_sintax(pairs)
            if args.format == "silva" and pairs and pairs[0][1] == "Eukaryota":
                n_euk += 1
            if not tax:
                n_junk += 1
                continue
            out.write(f">{clean(ident)};tax={tax}\n{seq.upper().replace('U', 'T')}\n")
            n_out += 1

    log(f"written: {n_out}; skipped: {n_domain} other-domain, {n_notax} without taxonomy, "
        f"{n_junk} with no usable taxonomy")
    if n_euk:
        log(f"WARNING: {n_euk} SILVA eukaryote lineages were converted positionally. Eukaryote lineages in SILVA "
            "are deeper and irregular, so the phylum..genus labels are NOT reliable. Use PR2 (format pr2) for 18S.")
    if n_out == 0:
        hint = (" Sequence IDs did not match the taxonomy file's IDs." if args.format == "qiime" and n_notax
                else "")
        sys.exit("No sequences were written." + hint)


if __name__ == "__main__":
    main()
