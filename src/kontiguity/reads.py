"""Reads are never downloaded: every run is streamed into its aligner.

runs.tsv (<outdir>/runs.tsv): one row per (species, kind, run), written once by 'kontiguity plan' /
'kontiguity workflow' / 'kontiguity run' and read by every job, so that all jobs agree on it:

    species kind run  source layout tech  files urls bases parts logan

* source  'local' (FASTQ files given on the command line), 'ena' (fastq.gz served over HTTPS by ENA, the
          default for SRA/ENA runs: ENA mirrors the SRA) or 'sra' (runs without ENA fastq: fastq-dump --stdout);
* bases   from ENA (base_count) or estimated from the size of local files;
* parts   number of jobs the run is aligned in (reads.max_gb_per_job): read i goes to part i % parts, each
          part streams the whole run and keeps its share (no file is split on disk);
* logan   'available' / 'absent' / 'unknown' / 'disabled' (WGS runs; Logan contigs replace the alignment).

The streams (fastq_stream) write the FASTQ of one mate on stdout:
    local  pigz -dc / gzip -dc FILE
    ena    python -m kontiguity.stream URL | gzip -dc   (resumes after dropped connections)
    sra    fastq-dump --stdout --split-spot --skip-technical --readids ACC | (mate selected by name)
"""
import math
import os
import shlex
import shutil
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

from kontiguity.samples import reads_of, is_sra
from kontiguity.utils.runner import StepError, atomic_write

RUNS_NAME = "runs.tsv"
RUN_COLS = ["species", "kind", "run", "source", "layout", "tech", "files", "urls", "bases", "parts", "logan", "md5"]


# ------------------------------------------------------------------ the run table
def runs_path(outdir):
    return os.path.join(outdir, RUNS_NAME)


def load_runs(outdir):
    p = runs_path(outdir)
    if not os.path.isfile(p):
        return pd.DataFrame(columns=RUN_COLS)
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    for c in RUN_COLS:
        if c not in t.columns:
            t[c] = ""
    return t[RUN_COLS]


def _local_bases(files):
    """Bases of local FASTQ files, estimated from their size (gzip: ~1.7 bases per byte; plain: ~0.45)."""
    tot = 0.0
    for f in files:
        try:
            s = os.path.getsize(f)
        except OSError:
            continue
        tot += s * (1.7 if f.endswith(".gz") else 0.45)
    return int(tot)


def ena_info(acc, cfg, timeout=60):
    """ENA filereport of one run -> dict(urls, md5, layout, bases, platform) (urls empty: no fastq at ENA), or
    None when ENA could not be asked (no network, server error). md5: the MD5 of each file (';'), checked at
    the end of each read stream."""
    url = cfg["urls"]["ena_filereport"].format(acc=acc)
    if "fastq_md5" not in url and "fields=" in url:         # configurations written before 0.6.0
        url = url.replace("fields=", "fields=fastq_md5,", 1)
    try:
        r = requests.get(url, timeout=timeout)
    except requests.RequestException:
        return None
    if r.status_code >= 500 or r.status_code in (401, 403, 429):
        return None
    lines = [l.split("\t") for l in r.text.strip().splitlines()] if r.ok else []
    if len(lines) < 2:                       # unknown to ENA (empty report / 204 / 404)
        return dict(urls=[], md5="", layout="", bases=0, platform="")
    rec = dict(zip(lines[0], lines[1] + [""] * (len(lines[0]) - len(lines[1]))))
    ftp = rec.get("fastq_ftp", "").split(";")
    sums = rec.get("fastq_md5", "").split(";")
    sums = dict(zip(ftp, sums)) if len(sums) == len(ftp) else {}
    files = [(u if u.startswith(("http://", "https://", "ftp://")) else "https://" + u, sums.get(u, ""))
             for u in ftp if u]
    pair = sorted(f for f in files if f[0].endswith(("_1.fastq.gz", "_2.fastq.gz")))
    files = pair if len(pair) == 2 else files[:1]        # ACC_1/ACC_2 (+ an optional ACC.fastq.gz of singletons)
    urls = [u for u, _ in files]
    md5 = ";".join(m for _, m in files) if all(m for _, m in files) else ""
    try:
        bases = int(rec.get("base_count") or 0)
    except ValueError:
        bases = 0
    return dict(urls=urls, md5=md5, layout=(rec.get("library_layout") or "").upper(), bases=bases,
                platform=rec.get("instrument_platform", ""))


def _row(species, kind, e, cfg, network):
    from kontiguity import logan
    row = dict(species=species, kind=kind, run=e["id"], source="", layout=e.get("layout", ""),
               tech=e.get("tech", "auto") if kind == "wgs" else "hic", files=":".join(e["files"]), urls="",
               bases="", parts="1", logan="", md5="")
    if e["files"]:
        row.update(source="local", bases=str(_local_bases(e["files"])),
                   layout="PAIRED" if len(e["files"]) == 2 else "SINGLE")
    else:
        info = ena_info(e["id"], cfg) if network else None
        if info and info["urls"]:
            row.update(source="ena", urls=";".join(info["urls"]), md5=info["md5"], bases=str(info["bases"] or ""),
                       layout=row["layout"] or info["layout"] or ("PAIRED" if len(info["urls"]) == 2 else "SINGLE"))
            if len(info["urls"]) == 1 and row["layout"] == "PAIRED":
                row["source"] = "sra"     # paired run in a single ENA file: decoded by fastq-dump instead
        elif info is not None or not network:
            row["source"] = "sra" if network else ""    # not at ENA (or unknown yet: resolved by the job)
            if info:
                row["bases"] = str(info["bases"] or "")
    if kind == "wgs":
        lg = cfg["logan"]
        if not lg["enabled"] or not is_sra(e["id"]):
            row["logan"] = "disabled" if not lg["enabled"] else "absent"
        elif network:
            ok = logan.available(e["id"], lg["url"])
            row["logan"] = {True: "available", False: "absent", None: "unknown"}[ok]
        else:
            row["logan"] = "unknown"
    if kind == "hic" and not row["layout"]:
        row["layout"] = "PAIRED"          # Hi-C is paired by definition (checked again by the alignment)
    try:
        gb = float(row["bases"]) / 1e9
    except ValueError:
        gb = 0
    row["parts"] = str(max(1, math.ceil(gb / float(cfg["reads"]["max_gb_per_job"])))) if gb else "1"
    return row


def plan_runs(samples, outdir, cfg, logger, network=True, refresh=False):
    """Writes (or completes) <outdir>/runs.tsv for the species of `samples`. Rows already there are kept
    (the number of parts of a run must not change once its jobs have started), unless refresh."""
    old = load_runs(outdir)
    have = set() if refresh else set(zip(old.species, old.kind, old.run))
    todo = []
    for r in samples.to_dict("records"):
        for kind in ("wgs", "hic"):
            for e in reads_of(r, kind):
                key = (r["species"], kind, e["id"])
                if key not in have:
                    have.add(key)
                    todo.append((r["species"], kind, e))
    if todo:
        if network:
            logger.info(f"[plan] {len(todo)} run(s): ENA file reports and Logan availability")
        with ThreadPoolExecutor(max_workers=8) as ex:
            rows = list(ex.map(lambda t: _row(t[0], t[1], t[2], cfg, network), todo))
        keep = old if not refresh else old[~old.species.isin(samples.species)]
        new = pd.concat([keep, pd.DataFrame(rows, columns=RUN_COLS)], ignore_index=True)
        atomic_write(runs_path(outdir), new.to_csv(sep="\t", index=False))
        for row in rows:
            logger.info(f"[plan] {row['species']} {row['kind']} {row['run']}: {row['source'] or 'unresolved'}, "
                        f"{row['layout'].lower() or '?'}" + (f", {int(row['bases']) / 1e9:.1f} Gb" if row["bases"] else "")
                        + (f", {row['parts']} parts" if row["parts"] != "1" else "")
                        + (f", Logan {row['logan']}" if row["logan"] else ""))
    return load_runs(outdir)


def runs_of(lay, kind):
    """Rows of runs.tsv (dicts) of the species of a unit, in the order of samples.tsv."""
    t = load_runs(lay.outdir)
    ids = [e["id"] for e in reads_of(lay.row, kind)]
    sub = t[(t.species == lay.species) & (t.kind == kind)].set_index("run")
    missing = [i for i in ids if i not in sub.index]
    if missing:
        raise StepError(f"{lay.unit}: run(s) {', '.join(missing)} not in {runs_path(lay.outdir)} "
                        f"(run 'kontiguity plan' first)")
    return [dict(sub.loc[i].to_dict(), run=i) for i in ids]


def resolve(run, cfg):
    """Fills the source of a run left unresolved by an offline plan (ENA, or fastq-dump), and the MD5 of the ENA
    files when the run table has none (planned before 0.6.0)."""
    if run["source"] == "ena" and not run.get("md5"):
        info = ena_info(run["run"], cfg)
        if info and info["md5"] and ";".join(info["urls"]) == run["urls"]:
            return dict(run, md5=info["md5"])
        return run
    if run["source"]:
        return run
    info = ena_info(run["run"], cfg)
    if info and info["urls"] and not (len(info["urls"]) == 1 and run["layout"] == "PAIRED"):
        return dict(run, source="ena", urls=";".join(info["urls"]), md5=info["md5"],
                    layout=run["layout"] or ("PAIRED" if len(info["urls"]) == 2 else "SINGLE"))
    return dict(run, source="sra")


def wgs_tech(run):
    t = run.get("tech") or "auto"
    if t in ("", "auto"):
        t = "short" if run.get("layout") == "PAIRED" else "hifi"
    return t if t in ("short", "hifi", "clr", "ont") else "short"


def needs_alignment(run, cfg):
    """A WGS run is aligned unless Logan covers it (and logan.skip_reads_if_available)."""
    lg = cfg["logan"]
    if not lg["enabled"] or run.get("source") == "local":
        return True
    return not (run.get("logan") == "available" and lg["skip_reads_if_available"])


def parts(run):
    try:
        return max(1, int(run.get("parts") or 1))
    except ValueError:
        return 1


def tag(run, part):
    return run["run"] if parts(run) == 1 else f"{run['run']}.part{part}"


# ------------------------------------------------------------------ streams
def gzcat(path=None):
    """Decompression command (stdin when path is None)."""
    if path is not None and not path.endswith(".gz"):
        return f"cat {shlex.quote(path)}"
    tool = "pigz -dc" if shutil.which("pigz") else "gzip -dc"
    return tool + (f" {shlex.quote(path)}" if path else "")


def awk():
    return "mawk" if shutil.which("mawk") else "awk"


def fastq_stream(run, mate, cfg):
    """Shell command writing the FASTQ of one mate (1, 2; 1 for single-end runs) of a run on stdout."""
    if run.get("kind") == "hic" and run.get("layout") != "SINGLE":
        run = dict(run, layout="PAIRED")
    if run["source"] == "local":
        files = [f for f in run["files"].split(":") if f]
        return gzcat(files[mate - 1])
    if run["source"] == "ena":    # resumable stream (kontiguity.stream): survives dropped connections
        urls = [u for u in run["urls"].split(";") if u]
        sums = (run.get("md5") or "").split(";")
        check = f" --md5 {sums[mate - 1]}" if len(sums) == len(urls) and sums[mate - 1] else ""
        import sys
        return (f"{shlex.quote(sys.executable)} -m kontiguity.stream --retries {cfg['reads']['curl_retries']}{check} "
                f"{shlex.quote(urls[mate - 1])} | {gzcat()}")
    if run["source"] == "sra":
        sel = "" if run.get("layout") != "PAIRED" else \
            (f" | {awk()} 'NR % 4 == 1 {{ n = split($1, a, \".\"); keep = (a[n] == \"{mate}\") }} keep'")
        return f"fastq-dump --stdout --split-spot --skip-technical --readids {shlex.quote(run['run'])}{sel}"
    raise StepError(f"run {run['run']}: unknown read source '{run['source']}'")


# Hi-C reads, mate by mate: part selection (read i -> part i % N), renaming <prefix>.<i, 12 digits> (in
# lexicographical AND natural order, so that every hicstuff version walks the two BAM files of a run together
# without sorting them) and cut at the first
# ligation junction (the 5' part, the read's own restriction fragment, is kept with the junction half-site).
HIC_READS_AWK = r"""
BEGIN { n = split(MOTIFS, m, ","); for (i = 1; i <= n; i++) { re[i] = m[i]; gsub("N", "[ACGTN]", re[i]); half[i] = int(length(m[i]) / 2) } }
NR % 4 == 1 { k++; keep = ((k - 1) % N == K); next }
!keep { next }
NR % 4 == 2 { s = $0; cut = length(s)
  for (i = 1; i <= n; i++) if (match(s, re[i]) && RSTART - 1 + half[i] < cut) cut = RSTART - 1 + half[i]
  if (cut < MINLEN) cut = MINLEN; if (cut > length(s)) cut = length(s)
  next }
NR % 4 == 0 { printf "@%s.%012d\n%s\n+\n%s\n", PREFIX, k, substr(s, 1, cut), substr($0, 1, cut) }
"""

# one record out of N (parts of a single-end run or of an interleaved stream of pairs: one line per pair)
PART_AWK = r"""NR % 4 == 1 { keep = ((int((NR - 1) / 4)) % N == K) } keep"""
PAIR_PART_AWK = r"""BEGIN { FS = "\t" } ((NR - 1) % N == K) { print $1 "\n" $2 "\n" $3 "\n" $4 "\n" $5 "\n" $6 "\n" $7 "\n" $8 }"""


def write_awk(directory, name, text):
    os.makedirs(directory, exist_ok=True)
    p = os.path.join(directory, name)
    if not os.path.isfile(p) or open(p).read() != text:
        atomic_write(p, text)
    return p


def ligation_motifs(enzymes):
    """Ligation junctions of filled-in, blunt-ligated restriction ends, for every pair of enzymes
    (DpnII: GATCGATC; DpnII + HinfI: GATCGATC, GATCANTC, GANTGATC, GANTANTC). [] for dnase / mnase /
    fixed-size chunks (no junction motif) or unknown enzymes."""
    enz = [e.strip() for e in str(enzymes or "").split(",") if e.strip()]
    if not enz or any(e.lower() in ("dnase", "mnase") or e.isdigit() for e in enz):
        return []
    try:
        import Bio.Restriction as R
    except ImportError:
        return []
    ends = []
    for e in enz:
        obj = getattr(R, e, None)
        if obj is None:
            return []
        site, cut = str(obj.site), obj.fst5       # fst5: cut of the top strand from the start of the site
        if cut is None or not obj.is_5overhang() or not 0 <= cut <= len(site):
            return []                              # 3' overhang / outside the site: no fill-in junction
        ends.append((site, cut))
    out = []
    for s1, c1 in ends:
        for s2, c2 in ends:
            m = s1[: len(s1) - c1] + s2[c2:]
            if m not in out:
                out.append(m)
    return out
