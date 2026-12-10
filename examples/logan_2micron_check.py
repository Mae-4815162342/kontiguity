#!/usr/bin/env python3
"""Logan contigs of a S. cerevisiae run aligned on the 2-micron plasmid, with their circularity.

    python logan_2micron_check.py GSM8741258 -o check_2micron
    python logan_2micron_check.py SRR12345678 -o check_2micron          # a run directly
    python logan_2micron_check.py X --contigs SRRx.contigs.fa --ref 2micron.fa -o out   # local files

1. accession -> SRA run(s): a GEO sample (GSM...), an experiment/sample/study (SRX, SRS, SRP, PRJNA,
   ERX...) or a run (SRR/ERR/DRR). GEO and SRA accessions are resolved with NCBI E-utilities (ENA as
   fallback); the first run that has Logan contigs is used (or --run).
2. Logan contigs: https://s3.amazonaws.com/logan-pub/c/<RUN>/<RUN>.contigs.fa.zst (wget + zstd).
3. 2-micron: J01347.1 (ENA, NCBI as fallback) or --ref; minimap2 of the contigs on it.
4. Outputs, in -o:
     contigs_vs_2micron.tsv   every contig aligned on the 2-micron: length, Logan k-mer abundance (and
                              relative to the median of all contigs ~ copy number), aligned 2-micron
                              interval, identity, and three views of circularity (below)
     2micron_headers.txt      the raw Logan headers of these contigs (to check their format by eye)
     2micron_contigs.fa       their sequences
     summary.txt              header format of the file, 2-micron coverage, verdict

Circularity is assessed three independent ways:
  * logan_selfloop  : kontiguity's reading of the header (a link L:+:<n>:+ from contig <n> to itself),
                      via kontiguity.logan.parse_header when kontiguity is installed;
  * ends_overlap    : the sequence itself: its last k-1 bases (30 for Logan, k = 31) equal its first
                      k-1 bases (what a self-loop means in a de Bruijn graph), checked from the sequence;
  * cycle_in_graph  : the 2-micron contigs and their L: links form a closed walk (the 2-micron has two
                      599-bp inverted repeats, so in a de Bruijn graph it is usually split into several
                      contigs: no single contig is circular, but together they close a cycle).
"""
import argparse
import csv
import gzip
import io
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import time
import urllib.parse
import urllib.request

LOGAN = "https://s3.amazonaws.com/logan-pub/c/{acc}/{acc}.contigs.fa.zst"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_FASTA = "https://www.ebi.ac.uk/ena/browser/api/fasta/{acc}"
NCBI_FASTA = EUTILS + "/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
RUN = re.compile(r"^[SED]RR\d+$")
LINK = re.compile(r"^L:([+-]):(\d+):([+-])$")
K = 31


# ------------------------------------------------------------------ network helpers
def get(url, tries=4, timeout=60):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "kontiguity-check"}),
                                        timeout=timeout) as r:
                return r.read()
        except Exception as e:   # noqa: BLE001
            if i == tries - 1:
                raise RuntimeError(f"{url}: {e}") from None
            time.sleep(2 * (i + 1))


def exists(url):
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "kontiguity-check"})
        with urllib.request.urlopen(req, timeout=60) as r:
            return r.status == 200
    except Exception:   # noqa: BLE001
        return False


def runs_of(acc):
    """SRA runs of any accession (GSM, SRX, SRS, SRP, PRJ..., SRR)."""
    if RUN.match(acc):
        return [acc]
    runs = []
    try:   # NCBI: esearch in SRA (GEO sample accessions are indexed there) + runinfo
        q = urllib.parse.urlencode(dict(db="sra", term=acc, retmax=200, retmode="json"))
        ids = json.loads(get(f"{EUTILS}/esearch.fcgi?{q}"))["esearchresult"]["idlist"]
        if ids:
            txt = get(f"{EUTILS}/efetch.fcgi?db=sra&id={','.join(ids)}&rettype=runinfo&retmode=text").decode()
            runs = [r["Run"] for r in csv.DictReader(io.StringIO(txt)) if r.get("Run", "").strip()]
    except RuntimeError as e:
        print(f"  NCBI: {e}", file=sys.stderr)
    if not runs:   # ENA: the accession itself, or a GEO alias
        for q in (f"accession={acc}", None):
            try:
                if q:
                    txt = get(f"{ENA}?{q}&result=read_run&fields=run_accession&format=tsv").decode()
                else:
                    sq = urllib.parse.urlencode(dict(result="read_run", query=f'sample_alias="{acc}"',
                                                     fields="run_accession", format="tsv"))
                    txt = get(f"https://www.ebi.ac.uk/ena/portal/api/search?{sq}").decode()
                runs = [line.split("\t")[0] for line in txt.splitlines()[1:] if line.strip()]
                if runs:
                    break
            except RuntimeError as e:
                print(f"  ENA: {e}", file=sys.stderr)
    return sorted(dict.fromkeys(runs))


def fetch_logan(run, outdir):
    fa = os.path.join(outdir, f"{run}.contigs.fa")
    if os.path.isfile(fa) and os.path.getsize(fa):
        return fa
    zst = fa + ".zst"
    url = LOGAN.format(acc=run)
    print(f"  downloading {url}")
    if shutil.which("wget"):
        subprocess.run(["wget", "-q", "-c", "--tries=5", "-O", zst + ".part", url], check=True)
        os.replace(zst + ".part", zst)
    else:
        with open(zst, "wb") as fh:
            fh.write(get(url, timeout=600))
    subprocess.run(["zstd", "-d", "-q", "-f", "--rm", "-o", fa, zst], check=True)
    return fa


def fetch_ref(acc, outdir):
    fa = os.path.join(outdir, f"{acc}.fa")
    if not os.path.isfile(fa):
        for url in (ENA_FASTA.format(acc=acc), NCBI_FASTA.format(acc=acc)):
            try:
                data = get(url)
                if data.startswith(b">"):
                    open(fa, "wb").write(data)
                    break
            except RuntimeError as e:
                print(f"  {e}", file=sys.stderr)
        else:
            sys.exit(f"could not download {acc}: give the 2-micron sequence with --ref")
    return fa


# ------------------------------------------------------------------ fasta / headers
def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    h, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(seq)
                h, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if h is not None:
        yield h, "".join(seq)


def parse(header):
    f = header.split()
    name = f[0]
    idx = name.rsplit("_", 1)[-1]
    ka = next((float(x.split(":")[2]) for x in f[1:] if x.startswith(("ka:f:", "km:f:"))), float("nan"))
    links = [LINK.match(x).groups() for x in f[1:] if LINK.match(x)]
    return name, idx, ka, links


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def has_cycle(nodes, links):
    """Closed walk in the bidirected graph of the contigs `nodes` (links: idx -> [(s1, t, s2)])."""
    adj = {}
    for i in nodes:
        for s1, t, s2 in links[i]:
            if t in nodes:
                adj.setdefault((i, s1), set()).add((t, s2))
                # the same overlap read on the other strand
                adj.setdefault((t, "-" if s2 == "+" else "+"), set()).add((i, "-" if s1 == "+" else "+"))
    color = {}

    def dfs(u):
        color[u] = 1
        for v in adj.get(u, ()):
            if color.get(v) == 1 or (v not in color and dfs(v)):
                return True
        color[u] = 2
        return False
    return any(u not in color and dfs(u) for u in list(adj))


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("accession", help="GSM, SRX, SRS, SRP, PRJ... or a run (SRR/ERR/DRR)")
    ap.add_argument("-o", "--outdir", default="logan_2micron")
    ap.add_argument("--run", help="use this run of the accession (default: the first one with Logan contigs)")
    ap.add_argument("--contigs", help="local Logan contigs (.fa / .fa.gz): no download")
    ap.add_argument("--ref", help="2-micron FASTA (default: J01347.1 downloaded)")
    ap.add_argument("--ref-acc", default="J01347.1")
    ap.add_argument("--min-identity", type=float, default=0.9)
    ap.add_argument("--min-aligned", type=int, default=50, help="minimal aligned length (bp)")
    ap.add_argument("-t", "--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    for tool in ("minimap2",) + (() if a.contigs else ("zstd",)):
        if not shutil.which(tool):
            sys.exit(f"{tool} not found in PATH (it is in the kontiguity conda environment)")

    # 1-2. run and Logan contigs
    if a.contigs:
        run, fa = a.run or a.accession, a.contigs
    else:
        runs = [a.run] if a.run else runs_of(a.accession)
        print(f"{a.accession}: run(s) {', '.join(runs) or 'none found'}")
        if not runs:
            sys.exit("no SRA run found for this accession: give a run with --run")
        run = next((r for r in runs if exists(LOGAN.format(acc=r))), None)
        if run is None:
            sys.exit(f"none of these runs has Logan contigs ({', '.join(runs)}): try another sample")
        print(f"using run {run}")
        fa = fetch_logan(run, a.outdir)
    ref = a.ref or fetch_ref(a.ref_acc, a.outdir)

    # all headers: format statistics, abundances, links
    info, links, n, n_ka, n_links, kas, n_self = {}, {}, 0, 0, 0, [], 0
    try:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
        from kontiguity.logan import parse_header as kt_parse
    except ImportError:
        kt_parse = None
    examples = []
    for h, s in read_fasta(fa):
        name, idx, ka, lk = parse(h)
        n += 1
        n_ka += ka == ka
        n_links += bool(lk)
        if ka == ka:
            kas.append(ka)
        self_loop = any(t == idx and s1 == s2 for s1, t, s2 in lk)
        n_self += self_loop
        links[idx] = lk
        info[name] = dict(idx=idx, header=h, ka=ka, links=lk, self_loop=self_loop, length=len(s),
                          kt=(kt_parse(h)["circular"] if kt_parse else None))
        if len(examples) < 5:
            examples.append(h)
    med = statistics.median(kas) if kas else float("nan")

    # 3. alignment on the 2-micron
    paf = os.path.join(a.outdir, "contigs_vs_2micron.paf")
    with open(paf, "w") as out:
        subprocess.run(["minimap2", "-c", "-x", "asm20", "--secondary=yes", "-t", str(a.threads), ref, fa],
                       stdout=out, stderr=subprocess.DEVNULL, check=True)
    hits = {}
    for line in open(paf):
        f = line.split("\t")
        q, qlen, qs, qe, strand, t, tlen, ts, te, match, block = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], \
            int(f[6]), int(f[7]), int(f[8]), int(f[9]), int(f[10])
        ident = match / max(block, 1)
        if ident < a.min_identity or block < a.min_aligned:
            continue
        hits.setdefault(q, []).append((ts, te, qs, qe, strand, ident, t, tlen))

    seqs = {h.split()[0]: s for h, s in read_fasta(fa) if h.split()[0] in hits}
    rows, covered, tlen = [], [], None
    for q, hs in sorted(hits.items(), key=lambda kv: min(x[0] for x in kv[1])):
        s = seqs[q]
        m = info[q]
        tlen = hs[0][7]
        covered += [(x[0], x[1]) for x in hs]
        k1 = K - 1
        ends = len(s) > k1 and s[-k1:] == s[:k1]
        rows.append(dict(
            contig=q, length=len(s), logan_kmer_abundance=m["ka"],
            relative_abundance=round(m["ka"] / med, 1) if med == med and m["ka"] == m["ka"] else "",
            twomicron_intervals=";".join(f"{x[0]}-{x[1]}({x[4]})" for x in sorted(hs)),
            identity=round(max(x[5] for x in hs), 4),
            contig_aligned_frac=round(sum(x[3] - x[2] for x in hs) / len(s), 3),
            logan_links=" ".join(f"L:{x}:{y}:{z}" for x, y, z in m["links"]) or "none",
            logan_selfloop="yes" if m["self_loop"] else "no",
            kontiguity_circular={True: "yes", False: "no", None: "n/a"}[m["kt"]],
            ends_overlap_30bp="yes" if ends else "no",
            hairpin_link="yes" if any(t == m["idx"] and s1 != s2 for s1, t, s2 in m["links"]) else "no"))
    cols = list(rows[0]) if rows else ["contig"]
    with open(os.path.join(a.outdir, "contigs_vs_2micron.tsv"), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(a.outdir, "2micron_headers.txt"), "w") as fh:
        fh.write("\n".join(info[r["contig"]]["header"] for r in rows) + "\n")
    with open(os.path.join(a.outdir, "2micron_contigs.fa"), "w") as fh:
        for r in rows:
            fh.write(f">{info[r['contig']]['header']}\n{seqs[r['contig']]}\n")

    # 4. summary
    cov = 0
    if covered and tlen:
        mask = bytearray(tlen)
        for s0, e0 in covered:
            mask[s0:e0] = b"\x01" * (e0 - s0)
        cov = sum(mask) / tlen
    nodes = {info[r["contig"]]["idx"] for r in rows}
    cyc = has_cycle(nodes, links) if nodes else False
    lines = [
        f"accession: {a.accession}   run: {run}   Logan file: {fa}",
        f"contigs in the file: {n:,}; with a k-mer abundance field (ka:f/km:f): {n_ka:,}; with at least one link "
        f"(L:s:n:s): {n_links:,}; linked to themselves on the same strand (circular for kontiguity): {n_self:,}",
        f"median k-mer abundance of all contigs: {med:.1f}",
        "first headers of the file:", *[f"    >{h}" for h in examples], "",
        f"2-micron ({a.ref_acc}, {tlen or '?'} bp): {len(rows)} contig(s) aligned (identity >= {a.min_identity}, "
        f">= {a.min_aligned} bp), {cov:.1%} of the plasmid covered",
    ]
    for r in rows:
        lines.append(f"    {r['contig']:<20} {r['length']:>6} bp  abundance x{r['relative_abundance']:<6} "
                     f"self-loop {r['logan_selfloop']:<3} ends overlap {r['ends_overlap_30bp']:<3} "
                     f"2micron {r['twomicron_intervals']}  links {r['logan_links']}")
    if n_links == 0:
        verdict = ("the headers of this file carry NO link: circularity cannot be read from Logan contigs "
                   "(kontiguity 0.3.2 then reports 'unknown').")
    elif any(r["logan_selfloop"] == "yes" for r in rows):
        agree = all(r["logan_selfloop"] == r["ends_overlap_30bp"] for r in rows)
        verdict = ("a 2-micron contig is circular according to its Logan links; the sequence "
                   + ("confirms it (ends overlap by k-1)." if agree else "does NOT always agree (see the table)."))
    elif cyc:
        verdict = ("no single contig is circular, but the 2-micron contigs and their Logan links close a cycle "
                   "(expected: its inverted repeats split it in the de Bruijn graph). kontiguity's per-contig "
                   "reading misses this case.")
    else:
        verdict = "the 2-micron contigs neither are circular nor close a cycle through their Logan links."
    disagree = [r["contig"] for r in rows if r["logan_selfloop"] != r["ends_overlap_30bp"]]
    lines += ["", f"cycle through the links of the 2-micron contigs: {'yes' if cyc else 'no'}",
              f"self-loop and sequence disagree for: {', '.join(disagree) if disagree else 'none'}",
              f"VERDICT: {verdict}"]
    txt = "\n".join(lines)
    open(os.path.join(a.outdir, "summary.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
