"""Concatenate every FASTQ(.gz) under a barcode directory into one gzip file.

Pure Python so it behaves the same on Linux and macOS (no GNU find/sort/zcat needed).
gzip members can simply be appended, so already-compressed files are copied byte for byte.
"""
import argparse
import gzip
import re
import shutil
import sys
from pathlib import Path

PATTERNS = ("*.fastq", "*.fastq.gz", "*.fq", "*.fq.gz")

ap = argparse.ArgumentParser()
ap.add_argument("--dir", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()


def natural(p):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", str(p))]


files = sorted({f for pat in PATTERNS for f in Path(args.dir).rglob(pat) if f.is_file()}, key=natural)
if not files:
    sys.exit(f"No FASTQ files found in {args.dir}")

with open(args.out, "wb") as out:
    for f in files:
        with open(f, "rb") as fh:
            is_gz = fh.read(2) == b"\x1f\x8b"
            fh.seek(0)
            if is_gz:
                shutil.copyfileobj(fh, out, 1 << 20)
            else:
                with gzip.GzipFile(fileobj=out, mode="wb", compresslevel=6) as gz:
                    shutil.copyfileobj(fh, gz, 1 << 20)
print(f"{len(files)} files concatenated from {args.dir}")
