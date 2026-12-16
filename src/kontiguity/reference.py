"""Step 'prepare' (first step of a unit): the reference.

Local FASTA (+ optional sequence table) or an assembly accession (GCA_...) fetched from ENA (else NCBI); sequences are
renamed to their accession and typed (chromosome, organelle, ...). The index used to align the WGS reads
on it is built by kontiguity.retrieve (only when a WGS run has to be aligned).
"""
import os
import time

import pandas as pd

from kontiguity.fasta import read_fasta, write_record, parse_ena_header
from kontiguity.samples import ASSEMBLY_RE
from kontiguity.utils.runner import run, require, StepError


# ------------------------------------------------------------------ references
def load_reference(lay, cfg, logger):
    row, log = lay.row, lay.log("prepare")
    os.makedirs(lay.ref_dir, exist_ok=True)
    if os.path.isfile(lay.ref_fa) and os.path.isfile(lay.ref_chroms):
        logger.info(f"[prepare:{lay.unit}] reference already present")
        return
    ref = row["ref"]
    if not ref:
        raise StepError(f"{lay.unit}: no reference given")
    if os.path.exists(ref):
        src = ref
    else:  # any other value is treated as an ENA/INSDC assembly accession (GCA_..., GCF_...)
        if not ASSEMBLY_RE.match(ref):
            logger.warning(f"[prepare:{lay.unit}] '{ref}' is not a file and does not look like GCA_/GCF_; trying ENA anyway")
        src = download_assembly(ref, os.path.join(lay.ref_dir, "download.fa.gz"), cfg, log, logger, lay.unit)

    user_types = read_chroms_table(row.get("chroms", "")) if row.get("chroms") else None
    keep_types = set(cfg["reference"]["sequence_types"])
    rows = []
    with open(lay.ref_fa + ".part", "w") as out:
        for header, seq in read_fasta(src):
            cid, stype, sname, desc = parse_ena_header(header)
            if user_types is not None:
                info = user_types.get(cid) or user_types.get(header.split()[0])
                stype, sname = (info if info else ("unknown", cid))
            elif stype == "unknown" and len(seq) >= cfg["classify"]["host_min_len"]:
                stype = "chromosome"   # untyped local FASTA: long sequences are considered chromosomes
            if stype not in keep_types and stype != "unknown":
                continue
            write_record(out, cid, seq.upper())
            rows.append(dict(id=cid, sequence_type=stype, sequence_name=sname, length=len(seq), origin="reference",
                             description=desc))
    os.replace(lay.ref_fa + ".part", lay.ref_fa)
    pd.DataFrame(rows).to_csv(lay.ref_chroms, sep="\t", index=False)
    if src.endswith("download.fa.gz"):
        os.remove(src)
    n_chr = sum(r["sequence_type"] == "chromosome" for r in rows)
    logger.info(f"[prepare:{lay.unit}] reference: {len(rows)} sequences ({n_chr} chromosomes)")


def ncbi_fasta_url(acc, base="https://ftp.ncbi.nlm.nih.gov/genomes/all", timeout=60):
    """URL of the genomic FASTA of an assembly on the NCBI FTP site (over HTTPS):
    GCA_057986245.1 -> .../GCA/057/986/245/GCA_057986245.1_<name>/GCA_057986245.1_<name>_genomic.fna.gz
    (the folder name, with the assembly name, is read from the listing). None when NCBI does not have it."""
    import re
    import requests
    m = re.match(r"^(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$", acc)
    if not m:
        return None
    d = f"{base}/{m.group(1)}/{m.group(2)}/{m.group(3)}/{m.group(4)}/"
    try:
        r = requests.get(d, timeout=timeout)
    except requests.RequestException:
        return None
    if r.status_code != 200:
        return None
    names = sorted(set(re.findall(r'href="(%s_[^"/]+)/?"' % re.escape(acc), r.text)))
    if not names:
        return None
    return f"{d}{names[0]}/{names[0]}_genomic.fna.gz"


def download_assembly(acc, dest, cfg, log, logger, unit=""):
    """Downloads an assembly (gzipped FASTA): from the ENA browser API, else from the NCBI FTP site.

    ENA makes the FASTA on the fly, without Content-Length: a connection closed early looks like a complete
    download to wget (a large assembly then ended with 'Compressed file ended before the end-of-stream
    marker'). So the gzip stream is checked (gzip -t) and the download done again, up to
    reference.download_attempts times. When ENA answers with an error (wget exit 8: an assembly submitted to
    NCBI and not yet served by ENA, or ENA down) twice, or never gives a complete file, NCBI is used."""
    require("wget", "gzip")
    ref_cfg = cfg["reference"]
    attempts = int(ref_cfg.get("download_attempts", 5))
    wget = f"wget -q --tries={ref_cfg['wget_tries']} --timeout={ref_cfg['wget_timeout']}"
    tried = []
    for source in ("ena", "ncbi"):
        url = (cfg["urls"]["ena_fasta"].format(acc=acc) if source == "ena" else
               ncbi_fasta_url(acc, cfg["urls"].get("ncbi_genomes", "https://ftp.ncbi.nlm.nih.gov/genomes/all")))
        if not url:
            tried.append(f"{source}: assembly not found")
            continue
        errors = 0
        for i in range(1, attempts + 1):
            rc = run(f"{wget} -O {dest}.part '{url}'", log, logger, check=False)
            if rc == 0:
                size = os.path.getsize(dest + ".part")
                if run(f"gzip -t {dest}.part", log, logger, check=False) == 0:
                    os.replace(dest + ".part", dest)
                    if source == "ncbi":
                        logger.info(f"[prepare:{unit}] {acc}: downloaded from NCBI ({url})")
                    return dest
                why = f"download incomplete ({size:,} bytes, gzip stream cut)"
            else:
                errors += rc == 8
                why = {8: "the server answered with an error", 4: "network failure"}.get(rc, f"wget exit {rc}")
            logger.warning(f"[prepare:{unit}] {acc} from {source.upper()}: {why}, attempt {i}/{attempts}")
            if os.path.exists(dest + ".part"):
                os.remove(dest + ".part")
            if errors >= 2:
                break
            if i < attempts:
                time.sleep(min(300, 30 * i))
        tried.append(f"{source}: {why} ({url})")
    raise StepError(f"{unit}: {acc}: the assembly could not be downloaded; " + "; ".join(tried)
                    + f" (see {log})")


def read_chroms_table(path):
    """User chromosome table (csv/tsv) with columns id, sequence_type[, sequence_name]."""
    sep = "\t" if path.endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    if not {"id", "sequence_type"} <= set(df.columns):
        raise StepError(f"{path}: chromosome table needs columns id, sequence_type[, sequence_name]")
    return {r.id: (r.sequence_type, getattr(r, "sequence_name", r.id)) for r in df.itertuples()}
