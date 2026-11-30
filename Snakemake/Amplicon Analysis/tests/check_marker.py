"""Check pipeline results against what a tests/mock_markers/<marker> dataset was designed to contain."""
import json
import sys
from pathlib import Path

import pandas as pd

marker, R = sys.argv[1], Path("results")
exp = json.load(open(f"tests/mock_markers/{marker}/expected.json"))
asv = pd.read_csv(R / "05_asv/asv_table.tsv", sep="\t", index_col=0)
tax = pd.read_csv(R / "06_taxonomy/asv_taxonomy.tsv", sep="\t", index_col=0)
trk = pd.read_csv(R / "stats/read_tracking.tsv", sep="\t", index_col=0)
orf = pd.read_csv(R / "05_asv/asv_orf.tsv", sep="\t", index_col=0).reindex(asv.index)
tax = tax.reindex(asv.index)
html = (R / "report.html").read_text()
ok = True


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"  {'PASS' if cond else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))


check("ASV count", len(asv) == exp["asvs"], f"got {len(asv)}, expected {exp['asvs']}")
genera = sorted(tax["Genus"])
check("genus assigned to every ASV", genera == sorted(exp["genera"]), f"got {genera}")
check("top rank column named " + exp["first_rank"], exp["first_rank"] in tax.columns)
lost = 1 - trk["02_trimmed"].sum() / trk["01_concat"].sum()
check("primer step removed off-target reads", 0.04 < lost < 0.5, f"{100 * lost:.0f}% of reads removed at adapter/primer stage")
check("every filtered read assigned to an ASV", trk["05_assigned_to_ASV"].sum() >= 0.97 * trk["04_qfilter"].sum(),
      f"{trk['05_assigned_to_ASV'].sum()} of {trk['04_qfilter'].sum()}")
if "orf_fail" in exp:
    n = int((orf["orf_check"] == "fail").sum())
    check("pseudogene ASV flagged by the reading-frame check", n == exp["orf_fail"], f"{n} flagged")
    check("real ASVs have an open reading frame", int((orf["orf_check"] == "pass").sum()) == exp["asvs"] - exp["orf_fail"])
else:
    check("reading-frame check not applicable", (orf["orf_check"] == "not_applicable").all())
check("report names the marker", exp["preset"].upper().replace("_", " ") in html)
print("  RESULT:", "ALL PASS" if ok else "FAILURES")
sys.exit(0 if ok else 1)
