"""End-to-end test of the download code paths against a local mock server (no internet needed), run through
the Snakemake workflow on this machine.

  * reference GCA_TEST000001.1  -> mock ENA fasta API (ENA-style headers)
  * WGS run SRR0000001          -> mock Logan bucket: contigs exist, so the run gets NO alignment job
  * WGS run ERR9000003          -> mock ENA fastq, base_count above --max-gb-per-job: aligned in 2 parts
                                   (downloaded once with aria2c, read i -> part i % 2)
  * WGS run ERR9000004 (HiFi)   -> mock ENA fastq, one part (aria2c, minimap2 -x map-hifi)
  * Hi-C run ERR9000001         -> absent from ENA: fasterq-dump (a fake fasterq-dump here, writing the
                                   first half of the simulated Hi-C reads as ACC_1.fastq / ACC_2.fastq)
  * Hi-C run ERR9000002         -> mock ENA fastq (second half of the Hi-C reads), aria2c
The ENA filereports carry the real MD5 of every file (checked by aria2c). The downloads are deleted once the
read bins are assembled (WGS) and the pairs merged (Hi-C).

    python tests/mock_network_run.py SIM_DIR OUTDIR
"""
import functools
import glob
import gzip
import hashlib
import http.server
import os
import shutil
import subprocess
import sys
import threading

import pandas as pd

SIM, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
SRV, BIN = OUT + "_server", OUT + "_bin"
shutil.rmtree(OUT, ignore_errors=True)
for d in (SRV, BIN):
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)

# --------------------------------------------------------------- served tree
os.makedirs(f"{SRV}/logan/c/SRR0000001")
shutil.copy(f"{SIM}/logan/c/SRR0000001/SRR0000001.contigs.fa.zst", f"{SRV}/logan/c/SRR0000001/")
os.makedirs(f"{SRV}/ena/fasta")
names = {"NC_001133.9": "chromosome: I", "NC_001134.8": "chromosome: II", "NC_001135.5": "chromosome: III",
         "NC_001138.5": "chromosome: VI", "NC_001224.1": "mitochondrion"}
with open(f"{SIM}/reference.fa") as fh, gzip.open(f"{SRV}/ena/fasta/GCA_TEST000001.1.fa.gz", "wt") as out:
    for line in fh:
        if line.startswith(">"):
            acc = line[1:].split()[0]
            out.write(f">ENA|{acc.split('.')[0]}|{acc} Saccharomyces simulatus genome assembly, {names[acc]}\n")
        else:
            out.write(line)
os.makedirs(f"{SRV}/ena/files")
halves = {}
for r in (1, 2):
    with gzip.open(f"{SIM}/hic_R{r}.fq.gz", "rt") as fh:
        lines = fh.readlines()
    n = len(lines) // 8 * 4
    halves[r] = lines[:n]
    with gzip.open(f"{SRV}/ena/files/ERR9000002_{r}.fastq.gz", "wt") as out:      # ENA names: ACC.i
        for i in range(n, len(lines), 4):
            out.write(f"@ERR9000002.{(i - n) // 4 + 1} {r}\n{lines[i + 1]}+\n{lines[i + 3]}")
    shutil.copy(f"{SIM}/wgs_R{r}.fq.gz", f"{SRV}/ena/files/ERR9000003_{r}.fastq.gz")
shutil.copy(f"{SIM}/hifi.fq.gz", f"{SRV}/ena/files/ERR9000004.fastq.gz")
# first half of the Hi-C reads as 'fasterq-dump --split-files' writes them (ACC_1.fastq, ACC_2.fastq)
for r in (1, 2):
    L = halves[r]
    with open(f"{SRV}/ERR9000001_{r}.fastq", "w") as out:
        for i in range(0, len(L), 4):
            out.write(f"@ERR9000001.{i // 4 + 1} c{i // 4} length={len(L[i + 1]) - 1}\n{L[i + 1]}+\n{L[i + 3]}")
with open(f"{BIN}/fasterq-dump", "w") as fh:
    fh.write(f"#!/bin/sh\n# fake fasterq-dump --split-files ... -O DIR ACC\necho \"fasterq-dump $*\" >> {BIN}/calls.log\n"
             f"while [ $# -gt 1 ]; do [ \"$1\" = -O ] && dir=$2; shift; done\n"
             f"cp {SRV}/$1_1.fastq {SRV}/$1_2.fastq \"$dir\"/\n")
os.chmod(f"{BIN}/fasterq-dump", 0o755)

# --------------------------------------------------------------- server
class Quiet(http.server.SimpleHTTPRequestHandler):
    """Static files, and the ENA portal API (filereport?accession=ACC...) as asked by kontiguity."""
    def log_message(self, *a):
        pass

    def translate_path(self, path):
        if "/filereport?" in path:
            acc = path.split("accession=")[1].split("&")[0]
            path = f"/ena/filereport_{acc}.tsv"
        return super().translate_path(path)


handler = functools.partial(Quiet, directory=SRV)
class Server(http.server.ThreadingHTTPServer):
    def handle_error(self, request, client_address):   # aria2c closes the connections it no longer needs
        pass


httpd = Server(("127.0.0.1", 0), handler)
port = httpd.server_address[1]
threading.Thread(target=httpd.serve_forever, daemon=True).start()
base = f"http://127.0.0.1:{port}"
head = ("run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\tlibrary_layout\tinstrument_platform\tread_count"
        "\tbase_count\n")


def files(acc, *names):
    """fastq_ftp, fastq_md5 and fastq_bytes of served files."""
    paths = [f"{SRV}/ena/files/{n}" for n in names]
    return (";".join(f"{base}/ena/files/{n}" for n in names) + "\t" +
            ";".join(hashlib.md5(open(p, "rb").read()).hexdigest() for p in paths) + "\t" +
            ";".join(str(os.path.getsize(p)) for p in paths))


reports = {
    "SRR0000001": "SRR0000001\t\t\t\tSINGLE\tPACBIO_SMRT\t\t\n",
    "ERR9000003": f"ERR9000003\t{files('ERR9000003', 'ERR9000003_1.fastq.gz', 'ERR9000003_2.fastq.gz')}"
                  f"\tPAIRED\tILLUMINA\t60000\t30000000\n",
    "ERR9000004": f"ERR9000004\t{files('ERR9000004', 'ERR9000004.fastq.gz')}\tSINGLE\tPACBIO_SMRT\t2661\t15000000\n",
    "ERR9000001": "",                                                                 # not at ENA
    "ERR9000002": f"ERR9000002\t{files('ERR9000002', 'ERR9000002_1.fastq.gz', 'ERR9000002_2.fastq.gz')}"
                  f"\tPAIRED\tILLUMINA\t175000\t17500000\n",
}
for acc, row in reports.items():
    with open(f"{SRV}/ena/filereport_{acc}.tsv", "w") as fh:
        fh.write(head + row)
cfg = f"{OUT}_config.yaml"
with open(cfg, "w") as fh:
    fh.write(f"urls:\n  ena_fasta: '{base}/ena/fasta/{{acc}}.fa.gz'\n"
             f"  ena_filereport: '{base}/ena/portal/api/filereport?accession={{acc}}&result=read_run&format=tsv'\n"
             f"logan:\n  url: '{base}/logan/c/{{acc}}/{{acc}}.contigs.fa.zst'\n")

env = dict(os.environ, PATH=f"{BIN}:{os.environ['PATH']}")
common = ["-o", OUT, "-n", "Saccharomyces simulatus", "-r", "GCA_TEST000001.1", "--wgs", "SRR0000001,ERR9000003,ERR9000004",
          "--wgs-tech", "hifi,short,hifi", "--hic", "ERR9000001,ERR9000002", "--hic-protocol", "Arima v2",
          "--config", cfg, "--max-gb-per-job", "0.02", "--known", f"{SIM}/truth.fa"]
small = sum((["--res", f"{j}=2,4,1"] for j in ("align-wgs", "contigs", "align-hic", "analyse")), [])
subprocess.run(["kontiguity", "workflow"] + common + small, check=True, env=env)

runs = pd.read_csv(f"{OUT}/runs.tsv", sep="\t", dtype=str, keep_default_na=False)
jobs = pd.read_csv(f"{OUT}/jobs.tsv", sep="\t", dtype=str, keep_default_na=False)
print(runs[["kind", "run", "source", "layout", "bases", "parts", "logan"]].to_string(index=False))
print(jobs[["job_id", "after"]].to_string(index=False))
assert set(runs.set_index("run").source.items()) == {("SRR0000001", "sra"), ("ERR9000003", "ena"),
                                                      ("ERR9000004", "ena"), ("ERR9000001", "sra"),
                                                      ("ERR9000002", "ena")}, runs
assert all(len(m) == 32 for m in ";".join(runs[runs.source == "ena"].md5).split(";")), runs.md5
assert runs.set_index("run").at["SRR0000001", "logan"] == "available"
aw = jobs[jobs.job == "align-wgs"]
assert sorted(aw.run + "." + aw.part) == ["ERR9000003.0", "ERR9000003.1", "ERR9000004.0"], aw   # none for Logan
assert sorted(jobs[jobs.job == "align-hic"].run) == ["ERR9000001", "ERR9000002"]

W = f"{OUT}/workflow"
rc = subprocess.run(["snakemake", "-s", f"{W}/Snakefile", "--configfile", f"{W}/config.yaml", "--profile",
                     f"{W}/profiles/local", "--cores", "2", "-q", "progress"], env=env).returncode
subprocess.run(["kontiguity", "status", "-o", OUT], env=env)
assert rc == 0, "workflow failed"
calls = open(f"{BIN}/calls.log").read().splitlines()
print("fasterq-dump calls:", *calls, sep="\n  ")
assert len(calls) == 1 and "--split-files" in calls[0] and calls[0].endswith("ERR9000001"), calls  # once per run
log = open(f"{OUT}/logs/kontiguity.log").read()
assert "SRR0000001: " in log and "Logan contigs" in log
for acc in ("ERR9000001", "ERR9000002"):      # each Hi-C run has half of the simulated pairs (mates selected)
    assert f"{acc}: 175,000 read pairs" in log, acc
assert log.count("[download:") == 4 and "ERR9000003: " in log and "MD5 checked" in log, "downloads"
assert "downloaded reads deleted" in log and not glob.glob(f"{OUT}/**/downloads/*/*.fastq.gz", recursive=True)
st = pd.read_csv(f"{OUT}/Saccharomyces_simulatus/Saccharomyces_simulatus.classification.tsv", sep="\t")
print(st[["id", "length", "call", "hic_trans_contacts"]].head(6).to_string(index=False))
print("mock download test: OK")
httpd.shutdown()
