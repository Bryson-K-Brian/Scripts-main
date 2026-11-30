"""Synthetic Nanopore-like datasets for the non-16S markers (COI, ITS, 12S, 18S), each with its own reference
database format and the marker's real primer pair. Run from tests/:  python make_mock_markers.py

Every dataset mixes read orientations (50% reverse-complemented), adds adapters, off-target reads that carry no
primers, short reads and low-quality reads, so primer orientation/trimming and the filters all get exercised.
Writes tests/mock_markers/<marker>/{reads/,samples.csv,db.fasta,expected.json}.
"""
import gzip
import json
import random
from pathlib import Path

import yaml

PRESETS = yaml.safe_load(open("../workflow/presets/markers.yaml"))["presets"]
IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT",
         "V": "ACG", "N": "ACGT"}
COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(COMP)[::-1]
ADAPT = "AATGTACTTCGTTCAGTTACGTATTGCT"
base = Path("mock_markers")


def resolve(primer, rng):
    return "".join(rng.choice(IUPAC.get(c, c)) for c in primer)


def mutate(s, rng, sub=0.012, indel=0.010):
    out = []
    for c in s:
        r = rng.random()
        if r < sub:
            out.append(rng.choice("ACGT"))
        elif r < sub + indel / 2:
            continue
        elif r < sub + indel:
            out.append(c + rng.choice("ACGT"))
        else:
            out.append(c)
    return "".join(out)


def simulate(name, templates, mixes, preset, db_records, expected, coding=False, seed=1, n=500, off=0.08):
    rng = random.Random(seed)
    d = base / name
    (d / "reads").mkdir(parents=True, exist_ok=True)
    fwd, rev = PRESETS[preset]["primer_fwd"], PRESETS[preset]["primer_rev"]
    sheet = ["barcode,sample_id,group"]
    for k, mix in enumerate(mixes, start=1):
        bc = f"barcode{k:02d}"
        (d / "reads" / bc).mkdir(exist_ok=True)
        species, w = zip(*mix.items())
        recs = []
        for i in range(n):
            if rng.random() < off:                                   # off-target: no primers
                s = "".join(rng.choice("ACGT") for _ in range(len(templates[species[0]]) + 50))
            else:
                ins = templates[rng.choices(species, w)[0]]
                s = mutate(resolve(fwd, rng) + ins + rc(resolve(rev, rng)), rng)
                if rng.random() < 0.04:
                    s = s[: rng.randint(40, max(60, len(s) // 3))]    # truncated read
            if rng.random() < 0.5:
                s = rc(s)                                            # reverse-strand read
            if rng.random() < 0.5:
                s = ADAPT + "".join(rng.choice("ACGT") for _ in range(20)) + s + "".join(
                    rng.choice("ACGT") for _ in range(20)) + ADAPT[::-1]
            q = chr(33 + (rng.choice([12, 15, 18, 20]) if rng.random() < 0.92 else 4))
            recs.append(f"@{name}_{bc}_{i}\n{s}\n+\n{q * len(s)}\n")
        with gzip.open(d / "reads" / bc / "pass_0.fastq.gz", "wt") as f:
            f.write("".join(recs[: n // 2]))
        (d / "reads" / bc / "pass_1.fastq").write_text("".join(recs[n // 2:]))
        sheet.append(f"{bc},{name.upper()}_{k},{'a' if k <= 2 else 'b'}")
    (d / "samples.csv").write_text("\n".join(sheet) + "\n")
    (d / "db.fasta").write_text("".join(f">{h}\n{s}\n" for h, s in db_records))
    expected["preset"] = preset
    (d / "expected.json").write_text(json.dumps(expected))


def coding_seq(rng, n_codons):
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG")]
    return "".join(rng.choice(codons) for _ in range(n_codons))


def rnd(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


mix4 = [{"A": .7, "B": .2, "C": .1}, {"A": .6, "B": .3, "C": .1}, {"A": .1, "B": .3, "C": .6}, {"A": .2, "B": .2, "C": .6}]


def sub(mix, names):
    return [{names[k]: v for k, v in m.items()} for m in mix]


def refs(rng, templates, tax_fn, copies=3):
    out = []
    for sp, seq in templates.items():
        for j in range(copies):
            out.append((tax_fn(sp, j), mutate(seq, rng, 0.004, 0.0)))
    return out


# ---- COI: coding, with a pseudogene (NUMT-like) of species 1 -----------------------------------
rng = random.Random(10)
t = {"Drosophila_melanogaster": coding_seq(rng, 219), "Apis_mellifera": coding_seq(rng, 219),
     "Bombyx_mori": coding_seq(rng, 219)}
for sp in t:
    assert len(t[sp]) == 657
pseudo = list(mutate(t["Drosophila_melanogaster"], rng, 0.08, 0.0))  # >3% so it clusters apart from the real sequence
pseudo[297:300] = "TAA"                      # in-frame stop codon
t["numt"] = "".join(pseudo)
lin = {"Drosophila_melanogaster": "Diptera,f:Drosophilidae,g:Drosophila", "Apis_mellifera": "Hymenoptera,f:Apidae,g:Apis",
       "Bombyx_mori": "Lepidoptera,f:Bombycidae,g:Bombyx"}
tax = lambda sp, j: f"MIDORI{j}_{sp};tax=k:Metazoa,p:Arthropoda,c:Insecta,o:{lin[sp]},s:{sp}"
db = refs(rng, {k: v for k, v in t.items() if k != "numt"}, tax)
mixes = [{"Drosophila_melanogaster": a["A"], "Apis_mellifera": a["B"], "Bombyx_mori": a["C"]} for a in mix4]
mixes = [dict(m, numt=0.08) for m in mixes]
simulate("coi", t, mixes, "coi_folmer", db,
         {"asvs": 4, "genera": ["Apis", "Bombyx", "Drosophila", "Drosophila"], "orf_fail": 1, "first_rank": "Kingdom"},
         coding=True, seed=11)

# ---- COI mini-barcode (Leray): 312 bp coding insert, degenerate primers -------------------------------
rng = random.Random(15)
t = {"Drosophila_melanogaster": coding_seq(rng, 104), "Apis_mellifera": coding_seq(rng, 104),
     "Bombyx_mori": coding_seq(rng, 104)}
lin = {"Drosophila_melanogaster": "Diptera,f:Drosophilidae,g:Drosophila", "Apis_mellifera": "Hymenoptera,f:Apidae,g:Apis",
       "Bombyx_mori": "Lepidoptera,f:Bombycidae,g:Bombyx"}
tax = lambda sp, j: f"MIDORI{j}_{sp};tax=k:Metazoa,p:Arthropoda,c:Insecta,o:{lin[sp]},s:{sp}"
db = refs(rng, t, tax)
simulate("coi_leray", t, sub(mix4, {"A": "Drosophila_melanogaster", "B": "Apis_mellifera", "C": "Bombyx_mori"}),
         "coi_leray", db, {"asvs": 3, "genera": ["Apis", "Bombyx", "Drosophila"], "orf_fail": 0, "first_rank": "Kingdom"},
         coding=True, seed=16)

# ---- ITS: variable length; UNITE general-release headers; one 'Incertae sedis' family ----------------
rng = random.Random(20)
t = {"Fusarium_oxysporum": rnd(rng, 520), "Aspergillus_niger": rnd(rng, 650), "Acremonium_strictum": rnd(rng, 810)}
lin = {"Fusarium_oxysporum": "p__Ascomycota;c__Sordariomycetes;o__Hypocreales;f__Nectriaceae;g__Fusarium",
       "Aspergillus_niger": "p__Ascomycota;c__Eurotiomycetes;o__Eurotiales;f__Aspergillaceae;g__Aspergillus",
       "Acremonium_strictum": "p__Ascomycota;c__Sordariomycetes;o__Hypocreales;f__Incertae_sedis;g__Acremonium"}
db = []
for sp, seq in t.items():
    for j in range(3):
        db.append((f"{sp}|AB{rng.randint(100000, 999999)}|SH{rng.randint(10000, 99999)}.10FU|reps|k__Fungi;{lin[sp]};s__{sp}",
                   mutate(seq, rng, 0.004, 0.0).lower()))
db.append(("Fungi_sp|ZZ000001|SH999999.10FU|refs|k__Fungi;p__unidentified", rnd(rng, 500)))
simulate("its", t, sub(mix4, {"A": "Fusarium_oxysporum", "B": "Aspergillus_niger", "C": "Acremonium_strictum"}),
         "its_full", db, {"asvs": 3, "genera": ["Acremonium", "Aspergillus", "Fusarium"], "first_rank": "Kingdom"}, seed=21)

# ---- 12S MiFish: short inserts (172 bp) ----------------------------------------------------------
rng = random.Random(30)
t = {"Danio_rerio": rnd(rng, 172), "Salmo_salar": rnd(rng, 172), "Gadus_morhua": rnd(rng, 172)}
lin = {"Danio_rerio": "Cypriniformes,f:Danionidae,g:Danio", "Salmo_salar": "Salmoniformes,f:Salmonidae,g:Salmo",
       "Gadus_morhua": "Gadiformes,f:Gadidae,g:Gadus"}
tax = lambda sp, j: f"MiFishDB{j}_{sp};tax=k:Metazoa,p:Chordata,c:Actinopteri,o:{lin[sp]},s:{sp}"
db = refs(rng, t, tax)
simulate("12s", t, sub(mix4, {"A": "Danio_rerio", "B": "Salmo_salar", "C": "Gadus_morhua"}), "12s_mifish", db,
         {"asvs": 3, "genera": ["Danio", "Gadus", "Salmo"], "first_rank": "Kingdom"}, seed=31, n=600)

# ---- 18S V4: PR2 positional headers (9 ranks), degenerate primers --------------------------------
rng = random.Random(40)
t = {"Ostreococcus_tauri": rnd(rng, 400), "Thalassiosira_pseudonana": rnd(rng, 420), "Karenia_brevis": rnd(rng, 390)}
lin = {"Ostreococcus_tauri": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Ostreococcus",
       "Thalassiosira_pseudonana": "Eukaryota;Stramenopiles;Ochrophyta;Diatomea;Bacillariophyta;Thalassiosirales;Thalassiosiraceae;Thalassiosira",
       "Karenia_brevis": "Eukaryota;Alveolata;Dinoflagellata;Dinophyceae;Dinophyceae_X;Gymnodiniales;Gymnodiniaceae;Karenia"}
db = []
for sp, seq in t.items():
    for j in range(3):
        db.append((f"AB{rng.randint(100000, 999999)}.1.1800_U {lin[sp]};{sp}", mutate(seq, rng, 0.004, 0.0).replace("T", "U")))
simulate("18s", t, sub(mix4, {"A": "Ostreococcus_tauri", "B": "Thalassiosira_pseudonana", "C": "Karenia_brevis"}),
         "18s_v4", db, {"asvs": 3, "genera": ["Karenia", "Ostreococcus", "Thalassiosira"], "first_rank": "Domain"}, seed=41)
print("mock marker datasets written to", base)
