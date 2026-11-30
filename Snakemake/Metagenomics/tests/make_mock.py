import gzip, random
from pathlib import Path
random.seed(1)
base = Path("mock"); (base / "reads").mkdir(parents=True, exist_ok=True)
def rnd(n): return "".join(random.choice("ACGT") for _ in range(n))
templates = {"Bacillus": rnd(1500), "Escherichia": rnd(1500), "Lactobacillus": rnd(1500)}
# two close relatives of Bacillus (~1% divergent) to see clustering behaviour
def mutate(s, rate, indel=0.0):
    out = []
    for c in s:
        r = random.random()
        if r < rate: out.append(random.choice("ACGT"))
        elif r < rate + indel/2: continue
        elif r < rate + indel: out.append(c + random.choice("ACGT"))
        else: out.append(c)
    return "".join(out)
ADAPT = "AATGTACTTCGTTCAGTTACGTATTGCT"
mixes = {"barcode01": {"Bacillus": .7, "Escherichia": .2, "Lactobacillus": .1},
         "barcode02": {"Bacillus": .6, "Escherichia": .3, "Lactobacillus": .1},
         "barcode03": {"Bacillus": .1, "Escherichia": .3, "Lactobacillus": .6},
         "barcode04": {"Bacillus": .2, "Escherichia": .2, "Lactobacillus": .6},
         "barcode07": {"Bacillus": 1.0}}  # not in sheet
def read(tmpl, i):
    s = mutate(tmpl, 0.012, 0.01)
    if random.random() < 0.05: s = s[: random.randint(200, 900)]       # too short
    if random.random() < 0.7: s = ADAPT + rnd(24) + s + rnd(24) + ADAPT[::-1]
    q = random.choice([8, 14, 18, 20]) if random.random() < 0.9 else 3
    return f"@read_{i}\n{s}\n+\n{chr(33+q)*len(s)}\n"
for bc, mix in mixes.items():
    d = base / "reads" / bc; d.mkdir(exist_ok=True)
    species, weights = zip(*mix.items())
    n = 600
    chunks = [[], []]
    for i in range(n):
        sp = random.choices(species, weights)[0]
        chunks[i % 2].append(read(templates[sp], f"{bc}_{i}"))
    with gzip.open(d / "FAB_pass_0.fastq.gz", "wt") as f: f.write("".join(chunks[0]))
    (d / "FAB_pass_1.fastq").write_text("".join(chunks[1]))
(Path(base / "samples.csv")).write_text(
    "barcode,sample_id,group\nbarcode01,S_A1,ctrl\nBC02,S_A2,ctrl\n3,S_B1,trt\nNB04,S_B2,trt\n")
with open(base / "sintax.fasta", "w") as f:
    taxa = {"Bacillus": "d:Bacteria,p:Firmicutes,c:Bacilli,o:Bacillales,f:Bacillaceae,g:Bacillus,s:Bacillus_subtilis",
            "Escherichia": "d:Bacteria,p:Proteobacteria,c:Gammaproteobacteria,o:Enterobacterales,f:Enterobacteriaceae,g:Escherichia,s:Escherichia_coli",
            "Lactobacillus": "d:Bacteria,p:Firmicutes,c:Bacilli,o:Lactobacillales,f:Lactobacillaceae,g:Lactobacillus,s:Lactobacillus_casei"}
    for k, t in taxa.items():
        for j in range(3): f.write(f">{k}_{j};tax={t}\n{mutate(templates[k], 0.005)}\n")
    for j in range(6):
        f.write(f">decoy{j};tax=d:Bacteria,p:Actinobacteria,c:Actinobacteria,o:Bifidobacteriales,f:Bifidobacteriaceae,g:Bifidobacterium,s:B_{j}\n{rnd(1500)}\n")
print("mock done")
