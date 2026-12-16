"""Read downloads: every run that is not a local file is downloaded once to the temporary space, aligned from
there, and deleted when no step needs it any more.

    ENA runs   aria2c, several connections (download.connections), resumed after a dropped connection (-c),
               MD5 of ENA (fastq_md5) checked at the end. A server that answers a resumed request with other
               bytes than the ones asked for (seen at ENA) makes aria2c stop ("Invalid range header", or a
               checksum error): the partial file is then deleted and downloaded again on one connection.
    SRA runs   (not at ENA) fasterq-dump --split-files, then pigz.

Files: <tmp>/<species>/downloads/<run>/ (shared by the parts of a run and by the references of a species; one
job downloads, the others wait for it). Deleted once every reference of the species has assembled its read
bins (WGS) or merged its Hi-C pairs (Hi-C), unless keep_tmp / download.keep.
"""
import glob
import json
import os
import shlex
import shutil
import threading
import time

from kontiguity.utils.runner import run, require, StepError

ARIA2_RANGE_OR_CHECKSUM = (8, 32)        # "Invalid range header", "Checksum error detected"


def run_dir(lay, run_id):
    return os.path.join(lay.species_tmp, "downloads", run_id)


class _HeartbeatLock:
    """A lock folder whose time stamp is refreshed every minute while held: a download may take hours, and a
    lock left by a killed job is taken over once it has not been refreshed for `stale` seconds."""

    def __init__(self, path, stale=900):
        self.path, self.stale, self._stop = path, stale, threading.Event()

    def __enter__(self):
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        while True:
            try:
                os.mkdir(self.path)
                break
            except FileExistsError:
                try:
                    if time.time() - os.path.getmtime(self.path) > self.stale:
                        os.rmdir(self.path)
                        continue
                except FileNotFoundError:
                    continue
                time.sleep(10)
        self._t = threading.Thread(target=self._beat, daemon=True)
        self._t.start()
        return self

    def _beat(self):
        while not self._stop.wait(60):
            try:
                os.utime(self.path)
            except FileNotFoundError:
                return

    def __exit__(self, *a):
        self._stop.set()
        try:
            os.rmdir(self.path)
        except FileNotFoundError:
            pass


def _aria2(url, md5, d, name, cfg, log, logger, who):
    """Downloads url to d/name with aria2c (resumed, MD5 checked); retried up to download.attempts times."""
    dl = cfg["download"]
    attempts, conns = int(dl["attempts"]), int(dl["connections"])
    target = os.path.join(d, name)
    for i in range(1, attempts + 1):
        cmd = (f"aria2c -x {conns} -s {conns} -k 1M -c --file-allocation=none --auto-file-renaming=false "
               f"--allow-overwrite=true --console-log-level=warn --summary-interval=600 "
               f"--max-tries={dl['tries']} --retry-wait={dl['retry_wait']} --timeout={dl['timeout']} "
               f"--connect-timeout={dl['timeout']} --lowest-speed-limit={dl['lowest_speed']} "
               + (f"--checksum=md5={md5} " if md5 else "")
               + f"-d {shlex.quote(d)} -o {shlex.quote(name)} {shlex.quote(url)}")
        rc = run(cmd, log, logger, check=False)
        if rc == 0:
            return target
        if rc in ARIA2_RANGE_OR_CHECKSUM:
            # the server sent other bytes than the ones asked for: start again, one connection
            for f in (target, target + ".aria2"):
                if os.path.exists(f):
                    os.remove(f)
            conns = 1
            why = "the server answered a resumed request with other bytes" if rc == 8 else "MD5 differs from ENA's"
        else:
            why = f"aria2c exit {rc} (network), resumed"
        logger.warning(f"[download:{who}] {name}: {why}; attempt {i}/{attempts}")
        if i < attempts:
            time.sleep(min(600, 30 * i))
    raise StepError(f"{who}: {url}: download failed {attempts} times (see {log})")


def _fasterq(acc, paired, d, cfg, log, logger, who):
    """A run that is not at ENA: fasterq-dump (SRA), then pigz."""
    require("fasterq-dump")
    T = max(1, int(cfg["threads"]))
    tmp = os.path.join(d, "fasterq_tmp")
    os.makedirs(tmp, exist_ok=True)
    run(f"fasterq-dump --split-files --skip-technical -e {T} -t {shlex.quote(tmp)} -O {shlex.quote(d)} "
        f"{shlex.quote(acc)}", log, logger)
    shutil.rmtree(tmp, ignore_errors=True)
    fq = sorted(glob.glob(os.path.join(d, f"{acc}*.fastq")))
    mates = [f for f in fq if f.endswith(("_1.fastq", "_2.fastq"))]
    if paired:
        if len(mates) != 2:
            raise StepError(f"{who}: fasterq-dump {acc}: paired run but files {', '.join(map(os.path.basename, fq))}")
        fq = mates
    else:
        fq = [f for f in fq if f not in mates] or mates[:1]
    for f in glob.glob(os.path.join(d, f"{acc}*.fastq")):
        if f not in fq:
            os.remove(f)
    z = "pigz -p %d" % T if shutil.which("pigz") else "gzip"
    run(f"{z} -f {' '.join(shlex.quote(f) for f in fq)}", log, logger)
    return [f + ".gz" for f in fq]


def fetch(lay, r, cfg, logger, log):
    """Local FASTQ files of a run (1 file, or 2 for paired reads): the files given by the user, or the run
    downloaded once (ENA: aria2c; SRA: fasterq-dump)."""
    if r["source"] == "local":
        return [f for f in r["files"].split(":") if f]
    d = run_dir(lay, r["run"])
    complete = os.path.join(d, "complete.json")
    who = f"{lay.unit} {r['run']}"

    def ready():
        if os.path.isfile(complete):
            files = json.load(open(complete))["files"]
            if all(os.path.isfile(f) for f in files):
                return files
        return None

    files = ready()
    if files:
        return files
    with _HeartbeatLock(d + ".lock"):
        files = ready()                       # downloaded by another job while this one waited
        if files:
            return files
        os.makedirs(d, exist_ok=True)
        t0 = time.time()
        paired = r.get("layout") == "PAIRED" or r.get("kind") == "hic"
        if r["source"] == "ena":
            require("aria2c")
            urls = [u for u in r["urls"].split(";") if u]
            sums = (r.get("md5") or "").split(";")
            sums = sums if len(sums) == len(urls) else [""] * len(urls)
            files = [_aria2(u, m, d, os.path.basename(u), cfg, log, logger, who) for u, m in zip(urls, sums)]
        elif r["source"] == "sra":
            files = _fasterq(r["run"], paired, d, cfg, log, logger, who)
        else:
            raise StepError(f"{who}: unknown read source '{r['source']}'")
        size = sum(os.path.getsize(f) for f in files)
        json.dump(dict(files=files, bytes=size, seconds=round(time.time() - t0)), open(complete, "w"))
        logger.info(f"[download:{lay.unit}] {r['run']}: {size / 1e9:.2f} GB in {time.time() - t0:.0f} s "
                    f"({r['source']}{', MD5 checked' if r['source'] == 'ena' and r.get('md5') else ''})")
        return files


def remove(lay, run_ids, logger):
    """Deletes the downloads of these runs (the caller checks that no reference of the species needs them)."""
    gone = 0
    for rid in run_ids:
        d = run_dir(lay, rid)
        if os.path.isdir(d):
            gone += sum(os.path.getsize(f) for f in glob.glob(os.path.join(d, "*")) if os.path.isfile(f))
            shutil.rmtree(d, ignore_errors=True)
    if gone:
        logger.info(f"[cleanup:{lay.unit}] downloaded reads deleted ({gone / 1e9:.1f} GB): {', '.join(run_ids)}")
