"""Step 'prepare' (first step of a unit): the reference.

Local FASTA (+ optional sequence table) or an assembly accession (GCA_...) fetched from ENA; sequences are
renamed to their accession and typed (chromosome, organelle, ...). The index used to align the WGS reads
on it is built by kontiguity.retrieve (only when a WGS run has to be aligned).
"""
import os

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
        require("wget")
        src = os.path.join(lay.ref_dir, "download.fa.gz")
        url = cfg["urls"]["ena_fasta"].format(acc=ref)
        run(f"wget -q --tries={cfg['reference']['wget_tries']} --timeout={cfg['reference']['wget_timeout']} -O {src}.part '{url}' "
            f"&& mv {src}.part {src}", log, logger)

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


def read_chroms_table(path):
    """User chromosome table (csv/tsv) with columns id, sequence_type[, sequence_name]."""
    sep = "\t" if path.endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    if not {"id", "sequence_type"} <= set(df.columns):
        raise StepError(f"{path}: chromosome table needs columns id, sequence_type[, sequence_name]")
    return {r.id: (r.sequence_type, getattr(r, "sequence_name", r.id)) for r in df.itertuples()}
