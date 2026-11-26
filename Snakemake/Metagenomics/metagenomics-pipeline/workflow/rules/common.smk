import sys
import gzip
import json
import hashlib
import re
from pathlib import Path

import pandas as pd
from snakemake.exceptions import WorkflowError

PROJECT_ROOT = Path(workflow.basedir).parent
PIXI_MANIFEST = PROJECT_ROOT / "pixi.toml"
SCRIPTS = Path(workflow.basedir) / "scripts"

FASTQ_PATTERNS = ("*.fastq", "*.fastq.gz", "*.fq", "*.fq.gz")


def cfg_str(key, default=""):
    """String config value. An empty value given on the command line (`key=`) arrives as None, which
    would otherwise be passed on as the text 'None'."""
    v = config.get(key, default)
    return default if v is None else str(v).strip()


def as_bool(value, name="option"):
    """Config booleans may arrive from the command line as strings ('false' is otherwise truthy)."""
    if isinstance(value, bool):
        return value
    v = str(value).strip().lower()
    if v in ("true", "yes", "1"):
        return True
    if v in ("false", "no", "0"):
        return False
    raise WorkflowError(f"{name} must be true or false, got: {value!r}")


def pixi(env):
    """Shell prefix that runs a command inside a named pixi environment.
    --frozen uses pixi.lock as is (no re-solving), so parallel jobs are safe."""
    return f'pixi run --frozen --manifest-path "{PIXI_MANIFEST}" -e {env}'


def barcode_number(name):
    """'barcode01', 'BC01', 'NB01', '01', '1' -> 1"""
    m = re.fullmatch(r"(?i)(?:barcode|bc|nb)?[_-]?0*(\d+)", str(name).strip())
    return int(m.group(1)) if m else None


def fastqs_in(directory):
    files = []
    for pat in FASTQ_PATTERNS:
        files.extend(Path(directory).rglob(pat))
    return files


def load_samples():
    reads_dir = Path(config["reads_dir"])
    if not reads_dir.is_dir():
        raise WorkflowError(f"reads_dir does not exist: {reads_dir}")

    sheet = pd.read_csv(config["sample_sheet"], dtype=str).apply(
        lambda col: col.str.strip()
    )
    missing_cols = {"barcode", "sample_id"} - set(sheet.columns)
    if missing_cols:
        raise WorkflowError(
            f"Sample sheet is missing column(s): {sorted(missing_cols)}"
        )
    if sheet["sample_id"].duplicated().any():
        dups = sheet.loc[sheet["sample_id"].duplicated(), "sample_id"].tolist()
        raise WorkflowError(f"Duplicate sample_id values: {dups}")
    bad = [s for s in sheet["sample_id"] if not re.fullmatch(r"[A-Za-z0-9_.-]+", s)]
    if bad:
        raise WorkflowError(
            f"sample_id may only contain letters, digits, '_', '.', '-': {bad}"
        )

    sheet["bc_num"] = sheet["barcode"].map(barcode_number)
    if sheet["bc_num"].isna().any():
        raise WorkflowError(
            "Could not read a barcode number from: "
            f"{sheet.loc[sheet['bc_num'].isna(), 'barcode'].tolist()}"
        )
    if sheet["bc_num"].duplicated().any():
        raise WorkflowError("The same barcode appears more than once in the sample sheet")

    dirs = {}
    for d in reads_dir.iterdir():
        if d.is_dir():
            n = barcode_number(d.name)
            if n is not None:
                dirs[n] = d

    barcode_dir = {}
    for _, row in sheet.iterrows():
        d = dirs.get(row["bc_num"])
        if d is None:
            raise WorkflowError(
                f"No directory for {row['barcode']} (sample {row['sample_id']}) in {reads_dir}"
            )
        if not fastqs_in(d):
            raise WorkflowError(f"No FASTQ files found in {d}")
        barcode_dir[row["sample_id"]] = d

    unlisted = sorted(d.name for n, d in dirs.items() if n not in set(sheet["bc_num"]))
    if unlisted:
        print(
            f"[samplesheet] barcode directories not in the sample sheet (ignored): {unlisted}",
            file=sys.stderr,
        )
    return sheet, barcode_dir



def _first_headers(path, n=20):
    opener = gzip.open if str(path).endswith(".gz") else open
    heads = []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                heads.append(line.rstrip())
                if len(heads) >= n:
                    break
    return heads


def sniff_taxonomy_format(db, tmap):
    p = Path(db)
    if p.is_dir():
        if (p / "hash.k2d").exists():
            return "kraken2"
        raise WorkflowError(
            f"taxonomy_db is a directory but has no hash.k2d, so it is not a Kraken2 database: {db}")
    name = p.name.lower()
    if name.endswith(".qza") or tmap:
        return "qiime"
    if name.endswith(".udb"):
        return "sintax"
    heads = _first_headers(p)
    if not heads:
        raise WorkflowError(f"No FASTA headers found in {db}")
    if any(";tax=" in h for h in heads):
        return "sintax"
    if all(re.match(r">\S+\s+[^;\s][^;]*;[^;]+;", h) for h in heads):
        return "silva"
    raise WorkflowError(
        f"Could not recognise the format of {db}. Its headers carry no taxonomy. If it is a QIIME-style "
        "reference, also set taxonomy_map (taxonomy TSV or .qza). Otherwise set taxonomy_format to "
        "sintax, silva, qiime or kraken2."
    )


def resolve_taxonomy():
    """Decide how ASVs will be classified from config: taxonomy_db / taxonomy_format / taxonomy_map."""
    db = cfg_str("taxonomy_db") or cfg_str("sintax_db")
    fmt = (cfg_str("taxonomy_format") or "auto").lower()
    tmap = cfg_str("taxonomy_map")
    if not db or fmt == "none":
        return {"method": "none"}
    if not Path(db).exists():
        raise WorkflowError(f"taxonomy_db does not exist: {db}")
    if tmap and not Path(tmap).exists():
        raise WorkflowError(f"taxonomy_map does not exist: {tmap}")
    if fmt == "auto":
        fmt = sniff_taxonomy_format(db, tmap)
    if fmt not in ("sintax", "silva", "qiime", "kraken2"):
        raise WorkflowError(f"taxonomy_format must be auto, sintax, silva, qiime, kraken2 or none; got {fmt!r}")
    print(f"[taxonomy] database {db} -> format '{fmt}'", file=sys.stderr)

    if fmt == "kraken2":
        taxdir = cfg_str("kraken_taxonomy_dir") or str(Path(db) / "taxonomy")
        if not (Path(taxdir) / "nodes.dmp").exists():
            raise WorkflowError(
                f"Kraken2 lineages are rebuilt from nodes.dmp/names.dmp, not found in {taxdir}. Set "
                "kraken_taxonomy_dir to a directory that contains them (e.g. an NCBI taxdump).")
        return {"method": "kraken2", "db": db, "taxdir": taxdir}
    if fmt == "sintax":
        return {"method": "sintax", "convert": False, "fasta": db}
    if fmt == "qiime" and not tmap:
        raise WorkflowError("taxonomy_format 'qiime' needs taxonomy_map (taxonomy TSV or .qza)")
    domains = cfg_str("taxonomy_domains") if "taxonomy_domains" in config else "Bacteria,Archaea"
    key = hashlib.md5(f"{Path(db).resolve()}|{tmap}|{domains}".encode()).hexdigest()[:8]
    stem = re.sub(r"\.(gz|fasta|fa|fna|qza)$", "", re.sub(r"\.gz$", "", Path(db).name))
    return {"method": "sintax", "convert": True, "format": fmt, "db": db, "map": tmap, "domains": domains,
            "fasta": f"resources/converted/{stem}.{fmt}.{key}.sintax.fasta"}


TAX = resolve_taxonomy()

SHEET, BARCODE_DIR = load_samples()
SAMPLES = list(SHEET["sample_id"])

wildcard_constraints:
    sample=r"[A-Za-z0-9_.-]+",
