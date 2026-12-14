"""Step 'prepare' (first step of a unit): the reference.

Local FASTA (+ optional sequence table) or an assembly accession (GCA_...) fetched from ENA; sequences are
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


def download_assembly(acc, dest, cfg, log, logger, unit=""):
    """Downloads an assembly from the ENA browser API (gzipped FASTA). The file is made on the fly, without
    Content-Length: a connection closed early looks like a complete download to wget (a large assembly then
    ended with 'Compressed file ended before the end-of-stream marker'). So the gzip stream is checked
    (gzip -t) and the download done again, up to reference.download_attempts times."""
    require("wget", "gzip")
    url = cfg["urls"]["ena_fasta"].format(acc=acc)
    ref_cfg = cfg["reference"]
    attempts = int(ref_cfg.get("download_attempts", 5))
    for i in range(1, attempts + 1):
        run(f"wget -q --tries={ref_cfg['wget_tries']} --timeout={ref_cfg['wget_timeout']} -O {dest}.part '{url}'",
            log, logger)
        size = os.path.getsize(dest + ".part")
        if run(f"gzip -t {dest}.part", log, logger, check=False) == 0:
            os.replace(dest + ".part", dest)
            return dest
        logger.warning(f"[prepare:{unit}] {acc}: download incomplete ({size:,} bytes, gzip stream cut), "
                       f"attempt {i}/{attempts}")
        os.remove(dest + ".part")
        if i < attempts:
            time.sleep(min(300, 30 * i))
    raise StepError(f"{unit}: {acc}: the assembly download from ENA was cut {attempts} times ({url})")


def read_chroms_table(path):
    """User chromosome table (csv/tsv) with columns id, sequence_type[, sequence_name]."""
    sep = "\t" if path.endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    if not {"id", "sequence_type"} <= set(df.columns):
        raise StepError(f"{path}: chromosome table needs columns id, sequence_type[, sequence_name]")
    return {r.id: (r.sequence_type, getattr(r, "sequence_name", r.id)) for r in df.itertuples()}
