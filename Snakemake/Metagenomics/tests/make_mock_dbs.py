"""Generate the mock reference databases in every supported format, from tests/mock/sintax.fasta.

Run after make_mock.py. Writes into tests/mock/dbs/:
  silva_native.fasta(.gz)        native SILVA headers, RNA (U) bases, plus 18S and 'uncultured' decoys
  qiime_seqs.fasta + qiime_taxonomy{,_gg,_qiime1,_plain}.tsv    four taxonomy-string styles
  qiime_seqs.qza, qiime_taxonomy.qza, classifier.qza (a trained classifier: must be rejected)
  kraken_src/{library.fna,taxonomy/}   inputs for `kraken2-build` (see README: Testing)
"""
import gzip
import random
import zipfile
from pathlib import Path

random.seed(5)
base = Path("mock")
out = base / "dbs"
out.mkdir(exist_ok=True)

NAMES = {"d": "Domain", "p": "Phylum", "c": "Class", "o": "Order", "f": "Family", "g": "Genus", "s": "Species"}
refs = []  # (id, [(letter, name)], seq)
header, seq = None, []
for line in open(base / "sintax.fasta"):
    line = line.strip()
    if line.startswith(">"):
        if header:
            refs.append((header, "".join(seq)))
        header, seq = line[1:], []
    elif line:
        seq.append(line)
refs.append((header, "".join(seq)))
parsed = []
for h, s in refs:
    ident, tax = h.split(";tax=")
    parsed.append((ident, [tuple(t.split(":", 1)) for t in tax.split(",")], s))


def rnd(n):
    return "".join(random.choice("ACGT") for _ in range(n))


# ---- SILVA native -------------------------------------------------------
lines = []
for i, (ident, pairs, s) in enumerate(parsed):
    lineage = ";".join(n.replace("_", " ") if l == "s" else n for l, n in pairs)
    lines.append(f">AB{i:06d}.1.1500 {lineage}\n{s.replace('T', 'U')}\n")
lines.append(f">EU000001.1.1800 Eukaryota;Opisthokonta;Fungi;Ascomycota;Saccharomycetes;Saccharomycetales;"
             f"Saccharomyces cerevisiae\n{rnd(1800).replace('T', 'U')}\n")
lines.append(f">XX000001.1.1500 Bacteria;Firmicutes;uncultured bacterium\n{rnd(1500).replace('T', 'U')}\n")
(out / "silva_native.fasta").write_text("".join(lines))
with gzip.open(out / "silva_native.fasta.gz", "wt") as f:
    f.write("".join(lines))

# ---- QIIME style --------------------------------------------------------
ids = [f"Q{i:05d}" for i in range(len(parsed))]
(out / "qiime_seqs.fasta").write_text("".join(f">{i}\n{p[2]}\n" for i, p in zip(ids, parsed)))


def lineage(pairs, style):
    if style == "d__":
        return "; ".join(f"{l}__{n.replace('_', ' ') if l == 's' else n}" for l, n in pairs)
    if style == "k__":
        return "; ".join(f"{'k' if l == 'd' else l}__{n}" for l, n in pairs)
    if style == "D_":
        return ";".join(f"D_{'dpcofgs'.index(l)}__{n}" for l, n in pairs)
    return ";".join(n for _, n in pairs)  # plain, positional


for fname, style, head in [("qiime_taxonomy.tsv", "d__", "Feature ID\tTaxon\n"),
                           ("qiime_taxonomy_gg.tsv", "k__", ""),
                           ("qiime_taxonomy_qiime1.tsv", "D_", ""),
                           ("qiime_taxonomy_plain.tsv", "plain", "Feature ID\tTaxon\tConfidence\n")]:
    body = "".join(f"{i}\t{lineage(p[1], style)}" + ("\t1.0" if "Confidence" in head else "") + "\n"
                   for i, p in zip(ids, parsed))
    (out / fname).write_text(head + body)


def qza(path, qtype, member, content):
    uid = "7c1b6e2e-1111-4a8f-9d3e-000000000001"
    with zipfile.ZipFile(path, "w") as z:
        z.writestr(f"{uid}/metadata.yaml", f"uuid: {uid}\ntype: {qtype}\nformat: X\n")
        z.writestr(f"{uid}/data/{member}", content)
        z.writestr(f"{uid}/VERSION", "QIIME 2\n")


qza(out / "qiime_seqs.qza", "FeatureData[Sequence]", "dna-sequences.fasta",
    (out / "qiime_seqs.fasta").read_text())
qza(out / "qiime_taxonomy.qza", "FeatureData[Taxonomy]", "taxonomy.tsv",
    (out / "qiime_taxonomy.tsv").read_text())
qza(out / "classifier.qza", "TaxonomicClassifier", "sklearn_pipeline.tar", "not a real model")

# ---- Kraken2 build inputs -----------------------------------------------
ks = out / "kraken_src"
(ks / "taxonomy").mkdir(parents=True, exist_ok=True)
tax_ids, nodes, names = {}, [], {1: "root"}
rankname = {"d": "superkingdom", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
            "s": "species"}
nodes.append((1, 1, "no rank"))
next_id = [2]


def taxid(path_names, letter):
    key = tuple(path_names)
    if key not in tax_ids:
        parent = taxid(path_names[:-1], None) if len(path_names) > 1 else 1
        tax_ids[key] = next_id[0]
        next_id[0] += 1
        nodes.append((tax_ids[key], parent, rankname[letter]))
        names[tax_ids[key]] = path_names[-1].replace("_", " ")
    return tax_ids[key]


lib = []
for ident, pairs, s in parsed:
    chain, tid = [], 1
    for l, n in pairs:
        chain.append(n)
        tid = taxid(chain, l)
    lib.append(f">kraken:taxid|{tid}|{ident}\n{s}\n")
(ks / "library.fna").write_text("".join(lib))
(ks / "taxonomy" / "nodes.dmp").write_text("".join(
    f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\t0\t|\t0\t|\t11\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\n" for t, p, r in nodes))
(ks / "taxonomy" / "names.dmp").write_text("".join(
    f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names.items()))
print("mock databases written to", out)
