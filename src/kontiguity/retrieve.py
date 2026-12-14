"""Candidate contigs: read bins (step 'align_wgs', one job per run part) and assembly (step 'assemble').

For every WGS run of the species:
  * Logan contigs exist  -> they are used directly (no read, no alignment, no assembly);
  * otherwise            -> the run is streamed into sralign, local mode (nothing written but the read bin):
                              short reads (Illumina, 10x)  align.wgs_preset (sensitive-local)
                              PacBio HiFi / CLR, ONT       align.long_read_preset (very-sensitive-local)
                            sralign downloads a run in one part itself (ENA: resumes checked byte for byte
                            and MD5, sralign >= 0.2.4; SRA only: fastq-dump); the parts of a split run go
                            through kontiguity.stream (same checks) and an awk read selection
                            the reads that do not align ("read bin") are kept, pooled per technology over
                            every run and part, and assembled de novo:
                              short reads  -> MEGAHIT
                              long reads   -> Flye --meta (reports circular contigs)
Output: retrieve/contigs_raw.fa + contigs_raw.tsv (source, coverage, circularity of every contig)
and retrieve/stats.json (sequencing depth of the host genome, used for relative copy numbers).
"""
import glob
import json
import os
import shlex
import shutil
import time

import pandas as pd

from kontiguity import logan, reads
from kontiguity.fasta import read_fasta, write_record, gc
from kontiguity.utils.runner import run, require, StepError

FLYE_MODE = {"hifi": "--pacbio-hifi", "clr": "--pacbio-raw", "ont": "--nano-hq"}
MIN_READS = {"short": 2000, "hifi": 20, "clr": 50, "ont": 50}


def _wait_stats(path, timeout=600):
    """samtools stats runs in a process substitution: wait until its summary is complete."""
    t0 = time.time()
    while time.time() - t0 < timeout:
        if os.path.isfile(path):
            with open(path) as fh:
                txt = fh.read()
            if "\nRL\t" in txt or "\nCOV\t" in txt or ("SN\tbases mapped (cigar)" in txt and "\nGCF\t" in txt):
                return txt
        time.sleep(2)
    return open(path).read() if os.path.isfile(path) else ""


def _mapped_bases(stats_txt):
    for line in stats_txt.splitlines():
        if line.startswith("SN\tbases mapped (cigar):"):
            return int(line.split("\t")[2])
    return 0


def _count_fastq(path):
    import gzip
    n = 0
    with gzip.open(path, "rt") as fh:
        for n, _ in enumerate(fh, 1):
            pass
    return n // 4


def _is_empty(path):
    import gzip
    try:
        with gzip.open(path, "rb") as fh:
            return not fh.read(1)
    except (OSError, EOFError):
        return True


# ------------------------------------------------------------------ indexes (step 'prepare')
def wgs_index(lay, tech, cfg, logger):
    """sralign index of the reference (one for every technology: short and long reads)."""
    log = lay.log("prepare")
    os.makedirs(lay.retrieve_work, exist_ok=True)
    require("sralign")
    idx = os.path.join(lay.retrieve_work, "ref.sri")
    if not os.path.isfile(idx):
        run(f"sralign index {lay.ref_fa} -o {idx}.part -q && mv {idx}.part {idx}", log, logger)
    return idx


def prepare_wgs(lay, cfg, logger):
    """Indexes for the technologies of the WGS runs to align (none when Logan covers every run)."""
    runs = [r for r in reads.runs_of(lay, "wgs") if reads.needs_alignment(r, cfg)]
    techs = sorted({reads.wgs_tech(r) for r in runs})
    if techs:
        wgs_index(lay, techs[0], cfg, logger)
    return techs


# ------------------------------------------------------------------ one run part (step 'align_wgs')
def _bin_paths(lay, tg, paired):
    d = lay.bins_dir
    out = [os.path.join(d, f"{tg}_1.fq.gz"), os.path.join(d, f"{tg}_2.fq.gz")] if paired \
        else [os.path.join(d, f"{tg}.fq.gz")]
    return out, os.path.join(d, f"{tg}.samtools_stats.txt"), os.path.join(d, f"{tg}.done")


def align_wgs(lay, run_row, part, cfg, logger, force=False):
    """Streams one part of a WGS run into the aligner; keeps the reads that do not align (read bin).
    Returns the number of reads aligned (or 0 when Logan turns out to cover the run)."""
    r = reads.resolve(run_row, cfg)
    tech, n, T, log = reads.wgs_tech(r), reads.parts(r), cfg["threads"], lay.log("align_wgs")
    tg = reads.tag(r, part)
    os.makedirs(lay.bins_dir, exist_ok=True)
    paired = r["layout"] == "PAIRED" and tech == "short"
    out, stats, done = _bin_paths(lay, tg, paired)
    if os.path.isfile(done) and not force:
        d = json.load(open(done))
        if d.get("logan") or all(os.path.isfile(f) for f in out):
            return d.get("reads", 0)
    lg = cfg["logan"]
    if r.get("logan") == "unknown" and lg["enabled"] and lg["skip_reads_if_available"]:
        if logan.available(r["run"], lg["url"]):        # could not be checked when the jobs were planned
            json.dump(dict(logan=True, reads=0), open(done, "w"))
            logger.info(f"[align_wgs:{lay.unit}] {r['run']}: Logan contigs available, reads not aligned")
            return 0
    require("samtools", "sralign")
    a = reads.awk()
    sdir = os.path.join(lay.retrieve_work, "scripts")
    idx = wgs_index(lay, tech, cfg, logger)
    q = shlex.quote
    metrics = os.path.join(lay.bins_dir, f"{tg}.sralign.json")
    # a stream read through <(...) is outside the pipeline: pipefail does not see it fail (the aligner would
    # just see the end of its input), so it records its failure here, checked after the command
    failed = os.path.join(lay.bins_dir, f"{tg}.stream_failed")
    if os.path.exists(failed):
        os.remove(failed)

    def sub_stream(cmd, name):
        return f"<( {cmd} || echo \"{name} (exit $?)\" >> {q(failed)} )"

    def sralign_source():
        """One-part run: sralign reads it itself (local files, ENA download, or fastq-dump)."""
        if r["source"] == "local":
            src = [u for u in r["files"].split(":") if u]
            return f"-1 {q(src[0])} -2 {q(src[1])}" if paired else f"-U {q(src[0])}"
        lay = "paired" if paired else "single"
        if r["source"] == "ena":
            # sralign >= 0.2.4: a dropped connection is resumed with the bytes already received checked
            # (256 kB overlap, whole file again if they differ), and ENA's MD5 is checked at the end
            ena = cfg["urls"]["ena_filereport"].split("/filereport")[0]
            return f"--sra {q(r['run'])} --source ena --ena-base {q(ena)} --layout {lay}"
        return f"--sra {q(r['run'])} --source sra-tools --layout {lay}"     # not at ENA: fastq-dump --stdout

    if tech == "short":
        if n == 1:
            stream, inputs = "", sralign_source()
        elif paired:   # part of a paired run: an interleaved stream of its share of pairs
            awk_f = reads.write_awk(sdir, "pair_part.awk", reads.PAIR_PART_AWK)
            stream = (f"paste {sub_stream(reads.fastq_stream(r, 1, cfg) + ' | paste - - - -', 'mate 1 stream')} "
                      f"{sub_stream(reads.fastq_stream(r, 2, cfg) + ' | paste - - - -', 'mate 2 stream')} "
                      f"| {a} -v N={n} -v K={part} -f {awk_f} | ")
            inputs = "--interleaved -"
        else:
            awk_f = reads.write_awk(sdir, "part.awk", reads.PART_AWK)
            stream = f"{reads.fastq_stream(r, 1, cfg)} | {a} -v N={n} -v K={part} -f {awk_f} | "
            inputs = "-U -"
        aligner = (f"{stream}sralign align -x {idx} {inputs} --{cfg['align']['wgs_preset']} -p {T} "
                   f"--gpu {cfg['align']['gpu']} -o - --metrics {metrics}")
        fq = (f"samtools fastq -f 12 -1 {out[0]} -2 {out[1]} -0 /dev/null -s /dev/null -" if paired
              else f"samtools fastq -f 4 - | gzip -1 > {out[0]}")
    else:
        # long reads (HiFi, CLR, ONT): sralign in local mode too (on simulated HiFi, ONT 6 % and CLR 12 %
        # error reads it keeps the same reads as minimap2 -ax map-hifi/map-ont/map-pb, about 2x slower)
        if n == 1:
            stream, inputs = "", sralign_source()
        else:
            stream = reads.fastq_stream(r, 1, cfg)
            if n > 1:
                stream += f" | {a} -v N={n} -v K={part} -f {reads.write_awk(sdir, 'part.awk', reads.PART_AWK)}"
            stream, inputs = stream + " | ", "-U -"
        aligner = (f"{stream}sralign align -x {idx} {inputs} --{cfg['align']['long_read_preset']} -p {T} "
                   f"--gpu {cfg['align']['gpu']} -o - --metrics {metrics}")
        # long reads: unmapped reads AND reads with < max_aligned of their length aligned
        # (a read spanning a sequence absent from the reference is clipped, not unmapped)
        fq = (f"samtools view - | {a} -v F={cfg['align']['long_read_max_aligned']} " + r"""'BEGIN{OFS="\n"}
             { keep = int($2 / 4) % 2; if (!keep) { c=$6; a=0; while (match(c, /[0-9]+[MI=X]/)) { a += substr(c, RSTART, RLENGTH-1); c = substr(c, RSTART+RLENGTH) }
               keep = (a < F * length($10)) }
               if (keep) print "@"$1, $10, "+", $11 }' """ + f"| gzip -1 > {out[0]}")
    t0 = time.time()
    run(f"{aligner} | samtools view -u -F 0x900 - | tee >(samtools stats - > {stats}) | {fq}", log, logger)
    time.sleep(0.5)                       # the <(...) streams may end just after the main pipeline
    if os.path.exists(failed):
        why = open(failed).read().strip().replace("\n", ", ")
        os.remove(failed)
        for f in out:
            if os.path.exists(f):
                os.remove(f)
        raise StepError(f"{lay.unit}: {tg}: {why}: the read bin would be incomplete (see {log})")
    txt = _wait_stats(stats)
    nreads = 0
    m = os.path.join(lay.bins_dir, f"{tg}.sralign.json")
    if os.path.isfile(m):
        rep = json.load(open(m))
        nreads = sum(int(x.get("reads", 0)) + 2 * int(x.get("pairs", 0)) for x in rep)
    json.dump(dict(logan=False, reads=nreads, mapped_bases=_mapped_bases(txt), tech=tech,
                   seconds=round(time.time() - t0)), open(done, "w"))
    logger.info(f"[align_wgs:{lay.unit}] {tg}: read bin written ({tech}, {time.time() - t0:.0f} s)")
    return nreads


# ------------------------------------------------------------------ assembly (step 'assemble')
def assemble(lay, tech, unmapped, cfg, logger):
    """De novo assembly of the pooled unmapped reads of one technology -> (fasta, info dict)."""
    log, T = lay.log("assemble"), cfg["threads"]
    adir = os.path.join(lay.retrieve_work, f"assembly_{tech}")
    if tech == "short":
        require("megahit")
        final = os.path.join(adir, "final.contigs.fa")
        if not os.path.isfile(final):
            if os.path.isdir(adir):
                shutil.rmtree(adir)
            p1 = [u[0] for u in unmapped if len(u) == 2]
            p2 = [u[1] for u in unmapped if len(u) == 2]
            se = [u[0] for u in unmapped if len(u) == 1]
            rd = (f"-1 {','.join(p1)} -2 {','.join(p2)} " if p1 else "") + (f"-r {','.join(se)}" if se else "")
            run(f"megahit -t {T} {rd} -o {adir} --min-contig-len {cfg['retrieve']['min_contig_len']} "
                f"{cfg['retrieve']['megahit_opts']}", log, logger)
        info = {}
        for h, _ in read_fasta(final):
            f = dict(x.split("=", 1) for x in h.split()[1:] if "=" in x)
            info[h.split()[0]] = dict(coverage=float(f.get("multi", "nan")), coverage_type="megahit_kmer_multiplicity",
                                      circular="unknown", circular_evidence="")
        return final, info, "megahit"
    require("flye")
    final = os.path.join(adir, "assembly.fasta")
    if not os.path.isfile(final):
        rd = " ".join(u[0] for u in unmapped)
        rc = run(f"flye {FLYE_MODE[tech]} {rd} --meta -t {T} -o {adir} {cfg['retrieve']['flye_opts']}",
                 log, logger, check=False)
        if rc != 0 or not os.path.isfile(final):
            logger.warning(f"[assemble:{lay.unit}] Flye produced no assembly for {tech} reads (too few reads?)")
            return None, {}, "flye"
    info = {}
    ai = os.path.join(adir, "assembly_info.txt")
    if os.path.isfile(ai):
        t = pd.read_csv(ai, sep="\t")
        for r in t.itertuples(index=False):
            info[r[0]] = dict(coverage=float(r[2]), coverage_type="flye_read_depth",
                              circular="yes" if str(r[3]).upper() == "Y" else "no",
                              circular_evidence="Flye circular contig" if str(r[3]).upper() == "Y" else "")
    return final, info, "flye"


def logan_contigs(lay, run_id, cfg, logger):
    """Logan contigs of a run (downloaded once per species, under a lock: several references may ask)."""
    from kontiguity.finalize import _Lock
    lg = cfg["logan"]
    with _Lock(os.path.join(lay.logan_dir, f".{run_id}.lock")):
        return logan.download(run_id, lg["url"], lay.logan_dir, lay.log("assemble"), logger,
                              cfg["reference"]["wget_tries"], cfg["reference"]["wget_timeout"])


def retrieve_assemble(lay, cfg, logger):
    """Logan contigs + read bins of every run part pooled per technology and assembled."""
    os.makedirs(lay.retrieve_dir, exist_ok=True)
    runs = reads.runs_of(lay, "wgs")
    if not runs:
        raise StepError(f"{lay.unit}: no WGS run")
    min_len, lg = cfg["retrieve"]["min_contig_len"], cfg["logan"]
    rows = []
    stats = dict(logan_runs=[], read_runs=[], mapped_bases={}, ref_length=0, assemblies={})
    stats["ref_length"] = sum(len(s) for _, s in read_fasta(lay.ref_fa))
    by_tech = {}
    with open(lay.raw_contigs + ".part", "w") as out:
        for r in runs:
            tech = reads.wgs_tech(r)
            aligned = reads.needs_alignment(r, cfg)
            bins, use_logan = [], False
            if aligned:
                for k in range(reads.parts(r)):
                    tg = reads.tag(r, k)
                    un, st, done = _bin_paths(lay, tg, r["layout"] == "PAIRED" and tech == "short")
                    if not os.path.isfile(done):
                        raise StepError(f"{lay.unit}: read bin of {tg} missing (job align-wgs {r['run']} part {k})")
                    d = json.load(open(done))
                    if d.get("logan"):
                        use_logan = True
                        break
                    stats["mapped_bases"][tech] = stats["mapped_bases"].get(tech, 0) + int(d.get("mapped_bases", 0))
                    if not all(os.path.isfile(f) for f in un):
                        raise StepError(f"{lay.unit}: read bin of {tg} deleted after a previous assembly: re-run its "
                                        f"alignment ('kontiguity run --from align_wgs --force', or the job "
                                        f"'kontiguity job align-wgs -u {lay.unit} --run {r['run']} --part {k} --force')")
                    if not _is_empty(un[0]):
                        bins.append(un)
                if not use_logan:
                    by_tech.setdefault(tech, []).extend(bins)
                    stats["read_runs"].append(r["run"])
            if lg["enabled"] and (use_logan or (r.get("logan") in ("available", "unknown") and
                                                (not aligned or not lg["skip_reads_if_available"]))):
                fa = logan_contigs(lay, r["run"], cfg, logger)
                if fa:
                    k_ = logan.extract(fa, out, min_len, f"logan_{r['run']}", rows)
                    stats["logan_runs"].append(r["run"])
                    logger.info(f"[assemble:{lay.unit}] {r['run']}: {k_} Logan contigs >= {min_len} bp")
                elif not aligned:
                    raise StepError(f"{lay.unit}: run {r['run']} was planned for Logan but its contigs could not be "
                                    f"downloaded: run 'kontiguity plan --refresh' then the align-wgs job of this run")
        for tech, unmapped in by_tech.items():
            if tech == "hifi" and cfg["retrieve"]["read_circles"]:
                from kontiguity.readcircles import find_circles
                circles = find_circles([u[0] for u in unmapped], cfg["retrieve"]["read_circle_min_len"])
                for j, cc in enumerate(circles):
                    cid = f"readcircle_{tech}_{j}"
                    write_record(out, cid, cc["seq"])
                    rows.append(dict(id=cid, source=f"readcircle_{tech}", original_name=f"period_{cc['period']}",
                                     length=len(cc["seq"]), gc=round(gc(cc["seq"]), 4), coverage=cc["copies"],
                                     coverage_type="read_copies", circular="yes",
                                     circular_evidence=f"tandem copies in {cc['support']} long reads (period {cc['period']} bp)"))
                logger.info(f"[assemble:{lay.unit}] {len(circles)} circular units found as tandem copies in {tech} reads")
            n_reads = sum(_count_fastq(u[0]) for u in unmapped)
            if n_reads < MIN_READS[tech]:
                logger.warning(f"[assemble:{lay.unit}] only {n_reads} unmapped {tech} reads: no assembly")
                continue
            fa, info, tool = assemble(lay, tech, unmapped, cfg, logger)
            stats["assemblies"][tech] = dict(tool=tool, unmapped_reads=n_reads, fasta=fa)
            if not fa:
                continue
            k = 0
            for h, seq in read_fasta(fa):
                if len(seq) < min_len:
                    continue
                name = h.split()[0]
                cid = f"{tool}_{tech}_{k}"
                k += 1
                write_record(out, cid, seq)
                meta = info.get(name, dict(coverage=float("nan"), coverage_type="", circular="unknown", circular_evidence=""))
                rows.append(dict(id=cid, source=f"{tool}_{tech}", original_name=name, length=len(seq), gc=round(gc(seq), 4),
                                 **meta))
            logger.info(f"[assemble:{lay.unit}] {tool} ({tech}): {k} contigs >= {min_len} bp from {n_reads} unmapped reads")
    os.replace(lay.raw_contigs + ".part", lay.raw_contigs)
    pd.DataFrame(rows, columns=["id", "source", "original_name", "length", "gc", "coverage", "coverage_type",
                                "circular", "circular_evidence"]).to_csv(lay.raw_info, sep="\t", index=False)
    stats["host_read_depth"] = {t: b / stats["ref_length"] for t, b in stats["mapped_bases"].items() if stats["ref_length"]}
    with open(os.path.join(lay.retrieve_dir, "stats.json"), "w") as fh:
        json.dump(stats, fh, indent=1)
    if not cfg["keep_tmp"]:
        for p in (glob.glob(os.path.join(lay.retrieve_work, "*.mmi")) + glob.glob(os.path.join(lay.retrieve_work, "*.sri"))
                  + glob.glob(os.path.join(lay.bins_dir, "*.fq.gz"))):
            os.remove(p)
        for a in glob.glob(os.path.join(lay.retrieve_work, "assembly_*")):
            for sub in ("intermediate_contigs", "00-assembly", "10-consensus", "20-repeat", "30-contigger", "40-polishing"):
                shutil.rmtree(os.path.join(a, sub), ignore_errors=True)
    logger.info(f"[assemble:{lay.unit}] {len(rows)} raw contigs")
    return len(rows)
