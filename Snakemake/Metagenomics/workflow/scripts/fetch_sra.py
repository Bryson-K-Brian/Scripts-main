#!/usr/bin/env python3
"""Fetch a small public Nanopore dataset from ENA/SRA and lay it out as pipeline input.

ENA mirrors SRA and serves plain FASTQ over HTTPS, so no sra-tools is needed and this script
only uses the Python standard library (identical behaviour on Linux and macOS).

Each SRA run becomes one "barcode" directory, so the rest of the pipeline runs unchanged:

    <outdir>/reads/barcode01/<RUN>.fastq.gz
    <outdir>/samples.csv        barcode,sample_id,sample_accession,sample_alias
    <outdir>/config.yaml        pass to snakemake with --configfile
    <outdir>/provenance.tsv     accession, URL, md5 and read counts of what was fetched

Example:
    python workflow/scripts/fetch_sra.py --accession PRJNAxxxxxx --max-runs 4 --max-reads 20000
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import io
import re
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"
# Tried in order; if ENA rejects a field list (HTTP 400) we fall back to the next one, and finally to
# ENA's own default columns, so one unknown field name can never make every run disappear.
FIELD_SETS = [
    ["run_accession", "sample_accession", "sample_alias", "library_strategy", "library_layout",
     "instrument_platform", "instrument_model", "read_count", "fastq_ftp", "fastq_md5", "fastq_bytes",
     "submitted_ftp", "submitted_format", "submitted_md5"],
    ["run_accession", "sample_accession", "sample_alias", "library_layout", "instrument_platform",
     "instrument_model", "read_count", "fastq_ftp", "fastq_md5", "fastq_bytes"],
    None,  # ENA defaults
]
UA = {"User-Agent": "metagenomics-pipeline-fetch-sra/1.1"}


class HTTPFail(Exception):
    def __init__(self, code, url):
        super().__init__(f"HTTP {code} for {url}")
        self.code, self.url = code, url


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def urlopen(url, retries=4, timeout=60):
    last = None
    for attempt in range(retries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout)
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):  # not going to get better by retrying
                raise HTTPFail(e.code, url)
            last = e
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            last = e
        wait = 2 ** attempt
        log(f"  request failed ({last}); retrying in {wait}s")
        time.sleep(wait)
    raise SystemExit(f"Could not reach {url}: {last}")


def parse_filereport(text):
    return [dict(r) for r in csv.DictReader(io.StringIO(text), delimiter="\t")]


def query_ena(accession, api):
    last = None
    for fields in FIELD_SETS:
        params = {"accession": accession, "result": "read_run", "format": "tsv", "limit": 0}
        if fields:
            params["fields"] = ",".join(fields)
        try:
            with urlopen(f"{api}?{urllib.parse.urlencode(params)}") as r:
                rows = parse_filereport(r.read().decode())
        except HTTPFail as e:
            last = e
            log(f"  ENA rejected this field list ({e}); trying a simpler one")
            continue
        if not rows:
            raise SystemExit(f"ENA returned no runs for '{accession}' (check the accession)")
        return rows
    raise SystemExit(f"ENA query failed for '{accession}': {last}")


FASTQ_RE = re.compile(r"\.f(ast)?q(\.gz)?$", re.I)


def _split(value):
    return [x for x in (value or "").split(";") if x]


def _https(u):
    if u.startswith("ftp://"):
        return "https://" + u[len("ftp://"):]
    return u if "://" in u else "https://" + u


def pick_fastq(row):
    """Return (url, md5, source) for a single-end FASTQ of this run, or (None, None, reason)."""
    for col, md5col in (("fastq_ftp", "fastq_md5"), ("submitted_ftp", "submitted_md5")):
        urls = _split(row.get(col))
        md5s = _split(row.get(md5col))
        if col == "submitted_ftp":
            fmt = (row.get("submitted_format") or "").upper()
            urls_idx = [(i, u) for i, u in enumerate(urls) if FASTQ_RE.search(u) or fmt.startswith("FASTQ")]
        else:
            urls_idx = list(enumerate(urls))
        if not urls_idx:
            continue
        if len(urls_idx) == 1:
            i, u = urls_idx[0]
        else:
            # paired-end gives *_1 / *_2 (+ sometimes an unsuffixed file of orphan reads)
            plain = [(i, u) for i, u in urls_idx if not re.search(r"_[12]\.f(ast)?q(\.gz)?$", u)]
            if len(plain) == 1 and len(urls_idx) > 2:
                i, u = plain[0]
            else:
                return None, None, f"{len(urls_idx)} FASTQ files (paired-end?)"
        return _https(u), (md5s[i] if i < len(md5s) else ""), col
    return None, None, "no FASTQ listed (fastq_ftp and submitted_ftp empty or not FASTQ)"


def is_nanopore(row):
    """True / False, or None when ENA gave no platform information at all."""
    plat = (row.get("instrument_platform") or "").upper()
    model = (row.get("instrument_model") or "").upper()
    if "NANOPORE" in plat or any(k in model for k in ("MINION", "GRIDION", "PROMETHION", "FLONGLE")):
        return True
    return None if not plat and not model else False


def describe(rows):
    """Always show what ENA returned, so a skipped run can be explained from the log alone."""
    log("\nWhat ENA returned:")
    log(f"  {'run':<13}{'platform':<18}{'model':<18}{'layout':<8}{'strategy':<12}fastq_ftp files")
    for r in sorted(rows, key=lambda r: r.get("run_accession", "")):
        n = len(_split(r.get("fastq_ftp")))
        log(f"  {r.get('run_accession', '?'):<13}{(r.get('instrument_platform') or '-'):<18}"
            f"{(r.get('instrument_model') or '-')[:17]:<18}{(r.get('library_layout') or '-'):<8}"
            f"{(r.get('library_strategy') or '-')[:11]:<12}{n}")


def select_runs(rows, max_runs, force_platform):
    seen, chosen, reasons = set(), [], []
    for row in sorted(rows, key=lambda r: r["run_accession"]):
        run = row["run_accession"]
        if run in seen:
            continue
        seen.add(run)
        nano = is_nanopore(row)
        if nano is False and not force_platform:
            reasons.append(f"{run}: platform {row.get('instrument_platform')!r} / model "
                           f"{row.get('instrument_model')!r} is not Nanopore "
                           "(this pipeline is for Nanopore reads; --force-platform overrides)")
            continue
        if nano is None:
            log(f"  note {run}: ENA gave no platform/model; assuming Nanopore")
        if (row.get("library_layout") or "").upper() == "PAIRED":
            reasons.append(f"{run}: library_layout is PAIRED")
            continue
        url, md5, src = pick_fastq(row)
        if not url:
            reasons.append(f"{run}: {src}")
            continue
        row["_url"], row["_md5"], row["_src"] = url, md5, src
        chosen.append(row)
        if max_runs and len(chosen) >= max_runs:
            break
    for r in reasons:
        log(f"  skip {r}")
    if not chosen:
        raise SystemExit(
            "\nNo usable runs. Reasons are listed above.\n"
            "If ENA has no FASTQ for a run, fetch it with NCBI sra-tools instead:\n"
            "    prefetch SRRxxxx && fasterq-dump SRRxxxx --outdir data/x\n"
            "and arrange the files as <dir>/barcodeNN/*.fastq.gz plus a samples.csv.")
    return chosen


def fetch_run(url, dest, max_reads, md5_expected):
    """Download one run. max_reads > 0: stream and keep only the first N reads (no md5 possible)."""
    tmp = dest.with_name(dest.name + ".part")
    n_reads, md5 = None, None
    with urlopen(url) as resp:
        src = io.BufferedReader(resp)
        is_gz = src.peek(2)[:2] == b"\x1f\x8b"
        if max_reads == 0 and is_gz:
            h = hashlib.md5()
            with open(tmp, "wb") as out:
                while chunk := src.read(1 << 20):
                    h.update(chunk)
                    out.write(chunk)
            md5 = h.hexdigest()
            if md5_expected and md5 != md5_expected:
                tmp.unlink()
                raise SystemExit(f"md5 mismatch for {url}: got {md5}, ENA lists {md5_expected}")
        else:
            reader = gzip.GzipFile(fileobj=src) if is_gz else src
            n_reads, lines = 0, 0
            with reader, gzip.open(tmp, "wb") as out:
                for line in reader:
                    out.write(line)
                    lines += 1
                    if lines % 4 == 0:
                        n_reads += 1
                        if max_reads and n_reads >= max_reads:
                            break
    tmp.replace(dest)
    return n_reads, md5


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--accession", nargs="+", required=True,
                    help="ENA/SRA project, study, sample or run accession(s)")
    ap.add_argument("--outdir", default="data/sra_test")
    ap.add_argument("--max-runs", type=int, default=4, help="number of runs to fetch (0 = all)")
    ap.add_argument("--max-reads", type=int, default=20000,
                    help="keep only the first N reads of each run (0 = download whole files, md5-checked)")
    ap.add_argument("--taxonomy-db", "--sintax-db", dest="taxonomy_db", default="",
                    help="reference database for taxonomy: SINTAX/SILVA FASTA, QIIME-style FASTA, or a Kraken2 "
                         "database directory (empty = taxonomy is skipped)")
    ap.add_argument("--taxonomy-format", default="", help="auto (default) | sintax | silva | qiime | kraken2")
    ap.add_argument("--taxonomy-map", default="", help="taxonomy TSV/.qza for QIIME-style databases")
    ap.add_argument("--set", dest="overrides", action="append", default=[], metavar="KEY=VALUE",
                    help="extra pipeline setting written into config.yaml (repeatable), "
                         "e.g. --set min_length=1200 --set min_quality=7")
    ap.add_argument("--force-platform", action="store_true", help="allow non-Nanopore runs")
    ap.add_argument("--dry-run", action="store_true", help="show what would be fetched and stop")
    ap.add_argument("--ena-api", default=ENA_API, help=argparse.SUPPRESS)
    ap.add_argument("--filereport", help=argparse.SUPPRESS)  # offline: a saved ENA filereport TSV
    args = ap.parse_args()

    accessions = [a for chunk in args.accession for a in chunk.split(",") if a]
    if args.filereport:
        rows = parse_filereport(Path(args.filereport).read_text())
    else:
        rows = []
        for acc in accessions:
            log(f"Querying ENA for {acc} ...")
            rows += query_ena(acc, args.ena_api)
    describe(rows)
    runs = select_runs(rows, args.max_runs, args.force_platform)

    log(f"\nSelected {len(runs)} run(s):")
    for r in runs:
        fb = _split(r.get("fastq_bytes"))
        gb = f"{int(fb[0]) / 1e9:.2f} GB" if fb and fb[0].isdigit() else "size unknown"
        log(f"  {r['run_accession']}  {r.get('sample_accession', '')}  reads={r.get('read_count') or '?'}  "
            f"{gb}  via {r['_src']}")
    if args.max_reads == 0:
        log("Downloading WHOLE files (--max-reads 0); this can be large.")
    if args.dry_run:
        return

    out = Path(args.outdir)
    if (out / "reads").exists():
        shutil.rmtree(out / "reads")
    sheet, prov = [], []
    for i, r in enumerate(runs, start=1):
        run, url = r["run_accession"], r["_url"]
        bc = f"barcode{i:02d}"
        d = out / "reads" / bc
        d.mkdir(parents=True, exist_ok=True)
        log(f"[{i}/{len(runs)}] {run} -> {d / (run + '.fastq.gz')}")
        n, md5 = fetch_run(url, d / f"{run}.fastq.gz", args.max_reads, r["_md5"])
        sheet.append({"barcode": bc, "sample_id": run, "sample_accession": r.get("sample_accession", ""),
                      "sample_alias": r.get("sample_alias", "")})
        prov.append({"run_accession": run, "url": url, "reads_kept": n if n is not None else r.get("read_count", ""),
                     "subsampled": args.max_reads > 0, "md5_verified": md5 is not None,
                     "fetched_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")})

    def write_tsv(path, rows, delim):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter=delim, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    write_tsv(out / "samples.csv", sheet, ",")
    write_tsv(out / "provenance.tsv", prov, "\t")
    cfg = [("reads_dir", f'"{(out / "reads").as_posix()}"'),
           ("sample_sheet", f'"{(out / "samples.csv").as_posix()}"'),
           ("taxonomy_db", f'"{args.taxonomy_db}"'),
           ("min_sample_depth", "500"), ("min_cluster_size", "3")]
    if args.taxonomy_format:
        cfg.append(("taxonomy_format", f'"{args.taxonomy_format}"'))
    if args.taxonomy_map:
        cfg.append(("taxonomy_map", f'"{args.taxonomy_map}"'))
    for item in args.overrides:
        if "=" not in item:
            raise SystemExit(f"--set expects KEY=VALUE, got {item!r}")
        key, val = item.split("=", 1)
        val = val if re.fullmatch(r"-?\d+(\.\d+)?|true|false", val) else f'"{val}"'
        cfg = [(k, v) for k, v in cfg if k != key] + [(key, val)]
    (out / "config.yaml").write_text(
        f"# generated by fetch_sra.py - use with:  pixi run run --configfile {(out / 'config.yaml').as_posix()}\n"
        + "".join(f"{k}: {v}\n" for k, v in cfg))
    log(f"\nDone. Run the pipeline on it with:\n  pixi run run --configfile {(out / 'config.yaml').as_posix()}")
    if not args.taxonomy_db:
        log("(no --taxonomy-db given: taxonomy will be skipped and ASVs reported as Unclassified)")


if __name__ == "__main__":
    main()
