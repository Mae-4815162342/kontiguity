"""Hi-C contact map on the new reference: steps 'index' (job contigs), 'align_hic' (one job per Hi-C run
part) and 'map' (job analyse).

* index      minimap2 index (-x sr) of contigs/genome.fa (reference + recovered contigs), restriction fragments
             and contig table of hicstuff;
* align_hic  the run is downloaded once (download.py); its two mates are aligned separately with minimap2
             -x sr (single-end, as hicstuff does), each read being first cut at its first ligation junction (the 5' part, its own
             restriction fragment, is kept: the role of hicstuff's iterative / cutsite modes, at the cost of
             one awk pass). Reads are renamed <run>.<i> (12 digits: sorted by name), so the two BAM files (MAPQ >=
             align.min_mapq only) are in the same name order and hicstuff reads them as they are:
                 hicstuff.pipeline.bam2pairs -> hicstuff.digest.attribute_fragments -> pairs sorted by
                 coordinates (chr1, pos1, chr2, pos2, as hicstuff sorts them)
             The BAM files are deleted once the pairs are written.
* map        the sorted pairs of every run part are merged (sort -m), [spurious events filtered (hicstuff
             --filter)], PCR duplicates removed on the merged stream (same rule as hicstuff filter_pcr_dup: a
             pair identical to the previous kept pair on every column but readID), then cooler builds the
             base matrix and the balanced multi-resolution .mcool.
"""
import json
import os
import shutil
import time

from kontiguity import download, reads
from kontiguity.utils.runner import run, require, StepError

SORT_KEYS = "-k2,2V -k3,3n -k4,4V -k5,5n"     # hicstuff.io.sort_pairs keys (chr1, pos1, chr2, pos2)
NO_SITE_CHUNK = 1000                         # dnase / mnase: hicstuff fragments of fixed size


def _enzyme(lay, cfg):
    m = cfg["map"]
    return str(m["enzymes"] if m["enzymes"] not in ("auto", "", None) else (lay.row.get("enzymes") or "DpnII,HinfI"))


def _hicstuff_enzyme(enz):
    """hicstuff value: list of enzymes, or a fragment size for protocols without restriction site."""
    if enz.lower() in ("dnase", "mnase"):
        return NO_SITE_CHUNK
    if enz.isdigit():
        return int(enz)
    return enz.split(",") if "," in enz else enz


def _paths(lay):
    w = lay.hic_work
    return dict(index_dir=os.path.join(w, "index"), mmi=os.path.join(w, "index", "genome.sr.mmi"),
                frags=os.path.join(w, "fragments_list.txt"), contigs=os.path.join(w, "info_contigs.txt"),
                stamp=os.path.join(w, "index", "genome.stamp"), tmp=os.path.join(w, "tmp"))


_LOGGED = set()


def _hicstuff_log(path):
    """hicstuff's own messages (pairs, duplicates...) go to the log of the step."""
    if path not in _LOGGED:
        import hicstuff.log as hcl
        hcl.set_file_handler(path)
        _LOGGED.add(path)


# ------------------------------------------------------------------ index (job contigs)
def hic_index(lay, cfg, logger):
    require("minimap2")
    log, T = lay.log("index"), cfg["threads"]
    if not os.path.isfile(lay.genome_fa):
        raise StepError(f"{lay.genome_fa} missing: the 'filter' step is not done")
    p = _paths(lay)
    os.makedirs(p["index_dir"], exist_ok=True)
    st = os.stat(lay.genome_fa)
    enz = _enzyme(lay, cfg)
    stamp = f"{st.st_size}:{int(st.st_mtime)}:minimap2-sr:{enz}"
    if os.path.isfile(p["stamp"]) and open(p["stamp"]).read() == stamp and os.path.isfile(p["mmi"]) \
            and os.path.isfile(p["frags"]):
        logger.info(f"[index:{lay.unit}] index and fragments already prepared")
        return 0
    run(f"minimap2 -t {T} -x sr -d {p['mmi']}.part {lay.genome_fa} && mv {p['mmi']}.part {p['mmi']}", log, logger)
    import hicstuff.digest as hcd
    _hicstuff_log(log)
    hcd.write_frag_info(lay.genome_fa, _hicstuff_enzyme(enz), min_size=0, circular=False,
                        output_contigs=p["contigs"], output_frags=p["frags"])
    with open(p["stamp"], "w") as fh:
        fh.write(stamp)
    motifs = reads.ligation_motifs(enz)
    logger.info(f"[index:{lay.unit}] minimap2 index and restriction fragments ({enz}) ready; ligation junctions: "
                f"{', '.join(motifs) or 'none (reads aligned uncut)'}")
    return 1


# ------------------------------------------------------------------ one run part (job align-hic)
def _minimap2_reads(log):
    """Reads given to minimap2: the sum of its '[M::worker_pipeline...] mapped N sequences' lines."""
    import re
    return sum(int(x) for x in re.findall(r"mapped (\d+) sequences", open(log).read())) if os.path.isfile(log) else 0

def _pairs_files(lay, tg):
    return [os.path.join(lay.pairs_dir, f"{tg}.{x}") for x in ("body", "header", "done")]


def align_hic(lay, run_row, part, cfg, logger, force=False):
    """Aligns the two mates of one part of a Hi-C run (downloaded once) with minimap2, then hicstuff from the
    BAM files -> sorted pairs of the part. Returns the number of pairs."""
    require("minimap2", "samtools")
    import hicstuff.digest as hcd
    import hicstuff.pipeline as hpl
    import hicstuff.io as hio
    from Bio import SeqIO
    r = reads.resolve(run_row, cfg)
    if r["layout"] == "SINGLE" or (r["source"] == "local" and len(r["files"].split(":")) != 2):
        raise StepError(f"Hi-C run {r['run']} is single-end: Hi-C needs paired reads")
    a, T, log = cfg["align"], max(2, int(cfg["threads"])), lay.log("align_hic")
    n, tg = reads.parts(r), reads.tag(r, part)
    p = _paths(lay)
    if not os.path.isfile(p["stamp"]):
        raise StepError(f"{lay.unit}: the 'index' step is not done (job contigs)")
    body, header, done = _pairs_files(lay, tg)
    if os.path.isfile(done) and not force:
        d = json.load(open(done))
        if not d["pairs"] or os.path.isfile(body):
            return d["pairs"]
    _hicstuff_log(log)
    enz = _enzyme(lay, cfg)
    motifs = reads.ligation_motifs(enz) if a["hic_trim"] else []
    preset = a["presets"]["short"]
    t0 = time.time()
    files = download.fetch(lay, r, cfg, logger, log)
    if len(files) != 2:
        raise StepError(f"{lay.unit}: Hi-C run {r['run']} has {len(files)} file(s), 2 needed (paired reads)")
    t_download = time.time() - t0
    tmp = os.path.join(p["tmp"], tg)
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    os.makedirs(lay.pairs_dir, exist_ok=True)
    awk_f = reads.write_awk(os.path.join(lay.hic_work, "scripts"), "hic_reads.awk", reads.HIC_READS_AWK)
    bams, metrics, cmds = [], [], []
    for mate in (1, 2):
        bam, met = os.path.join(tmp, f"mate{mate}.bam"), os.path.join(tmp, f"mate{mate}.minimap2.log")
        bams.append(bam)
        metrics.append(met)
        # minimap2 writes its records in the order of its input: the two BAM files go together read by read
        cmds.append(f"{reads.gzcat(files[mate - 1])} "
                    f"| {reads.awk()} -v N={n} -v K={part} -v PREFIX={r['run']} -v MOTIFS='{','.join(motifs)}' "
                    f"-v MINLEN={a['hic_trim_min_len']} -f {awk_f} "
                    f"| minimap2 -t {max(1, T // 2)} -ax {preset} {a['minimap2_opts']} {p['mmi']} - 2> {met} "
                    f"| samtools view -b -q {a['min_mapq']} -F 0x904 -o {bam} -")
    t0 = time.time()
    # both mates at once (two streams, half of the threads each); the job fails if either fails
    run(f"( {cmds[0]} ) & p1=$!; ( {cmds[1]} ) & p2=$!; wait $p1; r1=$?; wait $p2; r2=$?; "
        f"[ $r1 -eq 0 ] && [ $r2 -eq 0 ]", log, logger)
    t_align = time.time() - t0
    nreads = [_minimap2_reads(m) for m in metrics]
    if nreads[0] != nreads[1]:
        raise StepError(f"{lay.unit}: {r['run']} part {part}: {nreads[0]} reads in mate 1 but {nreads[1]} in mate 2 "
                        f"(truncated stream?)")
    # hicstuff from the BAM files (already in the same read-name order: no sort)
    pairs, pairs_idx = os.path.join(tmp, "valid.pairs"), os.path.join(tmp, "valid_idx.pairs")
    import inspect
    extra = {k: v for k, v in dict(tmp_dir=tmp, threads=T).items()          # hicstuff >= 4 only
             if k in inspect.signature(hpl.bam2pairs).parameters}
    hpl.bam2pairs(bams[0], bams[1], pairs, p["contigs"], min_qual=a["min_mapq"], **extra)
    for b in bams:
        os.remove(b)
    restrict = {rec.id: hcd.get_restriction_table(rec.seq, _hicstuff_enzyme(enz), circular=False)
                for rec in SeqIO.parse(hio.read_compressed(lay.genome_fa), "fasta")}
    hcd.attribute_fragments(pairs, pairs_idx, restrict)
    os.remove(pairs)
    # (hicstuff writes \r\n line ends here; normalised as in the files of 'hicstuff pipeline')
    run(f"grep '^#' {pairs_idx} | tr -d '\\r' > {header} || true", log, logger)
    run(f"grep -v '^#' {pairs_idx} | tr -d '\\r' | LC_ALL=C sort {SORT_KEYS} -S {cfg['map']['sort_memory']} "
        f"--parallel={T} -T {tmp} > {body}.part && mv {body}.part {body}", log, logger)
    npairs = sum(1 for _ in open(body))
    json.dump(dict(pairs=npairs, reads_per_mate=nreads[0], min_mapq=a["min_mapq"], preset=preset,
                   download_seconds=round(t_download),
                   ligation_motifs=motifs, align_seconds=round(t_align), seconds=round(time.time() - t0)),
              open(done, "w"))
    shutil.rmtree(tmp, ignore_errors=True)
    logger.info(f"[align_hic:{lay.unit}] {tg}: {nreads[0]:,} read pairs -> {npairs:,} pairs with MAPQ >= "
                f"{a['min_mapq']} ({100 * npairs / max(nreads[0], 1):.1f}%; alignment {t_align / 60:.0f} min, "
                f"total {(time.time() - t0) / 60:.0f} min)")
    return npairs


# ------------------------------------------------------------------ merge (job analyse)
DEDUP_AWK = r"""awk -v OFS='\t' -v STATS={stats} '
/^#/ { print; next }
{ n++; key = $2 FS $3 FS $4 FS $5 FS $6 FS $7 FS $8 FS $9
  if (key == prev) { dup++; next }
  prev = key; print }
END { print n + 0, dup + 0 > STATS }'"""


def build_map(lay, cfg, logger):
    require("cooler")
    m, T, log = cfg["map"], cfg["threads"], lay.log("map")
    p = _paths(lay)
    os.makedirs(lay.hic_dir, exist_ok=True)
    prefix = f"{lay.row['species']}.{lay.row['ref_slug']}"
    bodies, header, per_part, missing, read_pairs = [], None, {}, [], 0
    for r in reads.runs_of(lay, "hic"):
        for k in range(reads.parts(r)):
            tg = reads.tag(r, k)
            body, head, done = _pairs_files(lay, tg)
            if not os.path.isfile(done):
                missing.append(tg)
                continue
            dj = json.load(open(done))
            per_part[tg] = dj["pairs"]
            read_pairs += int(dj.get("reads_per_mate", 0))
            if per_part[tg]:
                if not os.path.isfile(body):
                    missing.append(tg)
                    continue
                bodies.append(body)
                header = header or head
    if missing:
        raise StepError(f"{lay.unit}: pairs of {len(missing)} Hi-C run part(s) missing (deleted after a previous map? "
                        f"'kontiguity run --from align_hic --force', or the align-hic jobs with --force): {missing[:3]}")
    if not bodies:
        raise StepError(f"{lay.unit}: no Hi-C pair in any run")
    tmp = os.path.join(p["tmp"], "merge")
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    if m.get("distance_law", True):
        try:
            import hicstuff.distance_law as hcdl
            _hicstuff_log(log)
            srt = os.path.join(tmp, "first.pairs")
            run(f"(cat {header}; head -n {int(m['distance_law_pairs'])} {bodies[0]}) > {srt}", log, logger)
            hcdl.get_distance_law(srt, p["frags"], base=1.1, out_file=os.path.join(lay.hic_dir, "distance_law.txt"))
            os.remove(srt)
        except Exception as e:   # noqa: BLE001 - informative only
            logger.warning(f"[map:{lay.unit}] distance law not computed ({e})")
    merged_sorted = f"LC_ALL=C sort -m {SORT_KEYS} -S {m['sort_memory']} -T {tmp} --batch-size=64 {' '.join(bodies)}"
    stats = os.path.join(tmp, "dedup.stats")
    cs = os.path.join(lay.hic_dir, "chrom.sizes")
    run(f"grep '^#chromsize' {header} | awk '{{print $2\"\\t\"$3}}' > {cs}", log, logger)
    res = sorted(int(x) for x in m["resolutions"])
    base = res[0]
    cool = os.path.join(lay.hic_work, f"{prefix}.{base}.cool")
    cload = f"cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 {cs}:{base} - {cool}.part"
    if m["filter_events"]:   # hicstuff --filter: needs the merged file (thresholds estimated on it)
        import hicstuff.filter as hcf
        _hicstuff_log(log)
        merged, filtered = os.path.join(tmp, "merged.pairs"), os.path.join(tmp, "filtered.pairs")
        run(f"(cat {header}; {merged_sorted}) > {merged}", log, logger)
        uncut, loop = hcf.get_thresholds(merged, plot_events=False)
        hcf.filter_events(merged, filtered, uncut, loop, plot_events=False)
        os.remove(merged)
        source = f"cat {filtered}"
    else:
        source = f"(cat {header}; {merged_sorted})"
    dedup = DEDUP_AWK.replace("{stats}", stats) if m["duplicates"] else "cat"
    run(f"{source} | {dedup} | {cload} && mv {cool}.part {cool}", log, logger)
    tot, dup = (int(x) for x in open(stats).read().split()) if m["duplicates"] else (sum(per_part.values()), 0)
    with open(os.path.join(lay.hic_dir, "hic_stats.json"), "w") as fh:
        json.dump(dict(read_pairs=read_pairs, pairs_per_run_part=per_part, pairs=tot, pcr_duplicates=dup, pairs_used=tot - dup,
                       min_mapq=cfg["align"]["min_mapq"], filter_events=bool(m["filter_events"])), fh, indent=1)
    logger.info(f"[map:{lay.unit}] {tot:,} pairs from {len(bodies)} run part(s), {dup:,} PCR duplicates "
                f"({100 * dup / max(tot, 1):.1f}%) removed")

    zres = ",".join(str(r) for r in res if r % base == 0)
    store = lay.mcool if m.get("keep_mcool", True) else lay.mcool_store
    if os.path.islink(lay.mcool):
        os.remove(lay.mcool)
    os.makedirs(os.path.dirname(store), exist_ok=True)
    rc = run(f"cooler zoomify -p {T} -r {zres} {'--balance' if m['balance'] else ''} -o {store}.part {cool} "
             f"&& mv {store}.part {store}", log, logger, check=False)
    if rc != 0:   # balancing can fail on very sparse maps: keep raw counts (classification uses raw counts)
        logger.warning(f"[map:{lay.unit}] balanced zoomify failed, writing an unbalanced mcool")
        run(f"cooler zoomify -p {T} -r {zres} -o {store}.part {cool} && mv {store}.part {store}", log, logger)
    if store != lay.mcool:   # --tmp-dir: the output tree links to the map stored in the temporary space
        if os.path.lexists(lay.mcool):
            os.remove(lay.mcool)
        os.symlink(store, lay.mcool)
    shutil.rmtree(tmp, ignore_errors=True)
    if not cfg["keep_tmp"]:
        os.remove(cool)
        for b in bodies:
            os.remove(b)
    logger.info(f"[map:{lay.unit}] contact map {lay.mcool} (resolutions {zres})")
    return lay.mcool
