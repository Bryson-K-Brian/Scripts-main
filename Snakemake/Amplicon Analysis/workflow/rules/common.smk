import sys
import gzip
import json
import os
import shutil
import hashlib
import re
from pathlib import Path

import pandas as pd
import yaml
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
    if all("|" in h and re.search(r"[kpcofgs]__", h) for h in heads):
        return "unite"
    # PR2 lineages are underscore-joined (no spaces) with exactly 9 (or 8) fields; SILVA species contain spaces
    if all(re.match(r">\S+\s+(?:[^;\s]+;){8}[^;\s]+$", h) for h in heads) or \
            all(re.match(r">\S+_[A-Z]\s+(?:[^;\s]+;){7}[^;\s]+$", h) for h in heads):
        return "pr2"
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
    if fmt not in ("sintax", "silva", "qiime", "unite", "pr2", "kraken2"):
        raise WorkflowError(
            f"taxonomy_format must be auto, sintax, silva, qiime, unite, pr2, kraken2 or none; got {fmt!r}")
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
    domains = cfg_str("taxonomy_domains")
    key = hashlib.md5(f"{Path(db).resolve()}|{tmap}|{domains}".encode()).hexdigest()[:8]
    stem = re.sub(r"\.(gz|fasta|fa|fna|qza)$", "", re.sub(r"\.gz$", "", Path(db).name))
    return {"method": "sintax", "convert": True, "format": fmt, "db": db, "map": tmap, "domains": domains,
            "fasta": f"resources/converted/{stem}.{fmt}.{key}.sintax.fasta"}


# ---------------------------------------------------------------------------------------------------------
# Marker presets (COI, ITS, 12S, 16S, 18S): primers, length window, genetic code, rank naming
# ---------------------------------------------------------------------------------------------------------
_PRESET_FILE = Path(workflow.basedir) / "presets" / "markers.yaml"
with open(_PRESET_FILE) as _fh:
    _MARKER_DATA = yaml.safe_load(_fh)
PRESETS, ALIASES = _MARKER_DATA["presets"], _MARKER_DATA["aliases"]
_IUPAC_COMP = dict(zip("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN"))


def revcomp(seq):
    return "".join(_IUPAC_COMP[b] for b in reversed(seq))


def link_or_copy(src, dst):
    """Hard-link src to dst (the real file, following symlinks); copy if the filesystem cannot link.
    Used for pass-through steps: a link survives deletion of the temp() file it came from."""
    src = os.path.realpath(src)
    try:
        os.link(src, dst)
    except OSError:
        shutil.copyfile(src, dst)


def _clean_primer(seq, name):
    seq = seq.strip().upper().replace("I", "N").replace("U", "T")  # cutadapt has no inosine
    if not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", seq):
        raise WorkflowError(f"{name} must contain only IUPAC nucleotide codes, got {seq!r}")
    return seq


def _unset(key):
    return config.get(key) in (None, "")


def resolve_marker():
    """Fill in marker-specific defaults. Anything set explicitly in the config always wins."""
    name = (cfg_str("marker") or "16S").lower()
    key = ALIASES.get(name, name)
    if key not in PRESETS:
        raise WorkflowError(f"Unknown marker {name!r}. Choose one of: {', '.join(sorted(PRESETS))} "
                            f"(or the short names {', '.join(sorted(ALIASES))}).")
    pre = PRESETS[key]

    fwd, rev = cfg_str("primer_fwd"), cfg_str("primer_rev")
    if bool(fwd) != bool(rev):
        raise WorkflowError("Set both primer_fwd and primer_rev (or neither).")
    if not fwd:
        fwd, rev = pre.get("primer_fwd", ""), pre.get("primer_rev", "")
    if fwd.lower() == "none":
        fwd = rev = ""
    if fwd:
        fwd, rev = _clean_primer(fwd, "primer_fwd"), _clean_primer(rev, "primer_rev")
    trim = bool(fwd) and as_bool(config.get("trim_primers", True), "trim_primers")

    lo, hi = pre["insert_length"]
    pad = (len(fwd) + len(rev)) if (fwd and not trim) else 0  # untrimmed reads still carry the primers
    if _unset("min_length"):
        config["min_length"] = lo + pad
    if _unset("max_length"):
        config["max_length"] = hi + pad

    for k, default in (("first_rank_name", pre.get("first_rank_name", "Domain")),
                       ("coding_filter", pre.get("coding_filter", "off"))):
        if _unset(k):
            config[k] = default
    for k, default in (("cluster_id", 0.97), ("merge_id", 0.99), ("map_id", 0.95)):
        if _unset(k):
            config[k] = pre.get(k, default)
    if _unset("genetic_code"):
        config["genetic_code"] = pre.get("genetic_code", 0)
    if "taxonomy_domains" not in config:  # an explicit empty value means "keep every domain"
        config["taxonomy_domains"] = pre.get("taxonomy_domains", "")
    if str(config["coding_filter"]).lower() not in ("off", "flag", "drop"):
        raise WorkflowError(f"coding_filter must be off, flag or drop; got {config['coding_filter']!r}")
    if str(config["coding_filter"]).lower() != "off" and not int(config["genetic_code"]):
        raise WorkflowError("coding_filter needs genetic_code (e.g. 5 invertebrate mito, 2 vertebrate mito)")

    config.update({"marker_preset": key, "primer_fwd": fwd, "primer_rev": rev, "trim_primers": trim})
    print(f"[marker] {key}: {pre['description']}", file=sys.stderr)
    print(f"[marker] identities: cluster {config['cluster_id']}, merge {config['merge_id']}, map {config['map_id']}",
          file=sys.stderr)
    print(f"[marker] primers {'trimmed' if trim else 'not trimmed'}"
          + (f" ({fwd} / {rev})" if fwd else "") + f"; read length window {config['min_length']}-{config['max_length']} bp",
          file=sys.stderr)
    return {"key": key, "description": pre["description"], "fwd": fwd, "rev": rev, "trim": trim,
            "rev_rc": revcomp(rev) if rev else ""}


MK = resolve_marker()


TAX = resolve_taxonomy()

SHEET, BARCODE_DIR = load_samples()
SAMPLES = list(SHEET["sample_id"])

wildcard_constraints:
    sample=r"[A-Za-z0-9_.-]+",
