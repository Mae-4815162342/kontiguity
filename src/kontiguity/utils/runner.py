"""Paths, external commands and step bookkeeping shared by every step."""
import datetime
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import logging
import time


class StepError(RuntimeError):
    pass


def atomic_write(path, text):
    """Writes a file that other jobs may read or write at the same time: a unique temporary file in the
    same directory, then an atomic rename (readers see the old or the new file, never a partial one)."""
    import tempfile
    d = os.path.dirname(os.path.abspath(path))
    os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=d, prefix="." + os.path.basename(path) + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
        mask = os.umask(0)
        os.umask(mask)
        os.chmod(tmp, 0o666 & ~mask)          # mkstemp creates 0600 files: usual permissions instead
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def remove_quietly(path):
    """os.remove that tolerates a file already removed by a concurrent job."""
    try:
        os.remove(path)
    except FileNotFoundError:
        pass


# bulky intermediate files (reads, read bins, assemblies, Hi-C alignments, contact maps) can live in a
# separate space (--tmp-dir); registered per output directory, set from the configuration
_TMP = {}


def set_tmp_dir(outdir, tmp_dir):
    """Registers the temporary space of an output directory ('$VAR' and '~' are expanded at run time,
    so '$SCRATCH/kontiguity' works inside SLURM jobs). None: intermediates stay in the output tree."""
    outdir = os.path.abspath(outdir)
    if not tmp_dir:
        _TMP.pop(outdir, None)
        return None
    root = os.path.abspath(os.path.expanduser(os.path.expandvars(str(tmp_dir))))
    if "$" in root:
        raise StepError(f"--tmp-dir {tmp_dir}: environment variable not defined here. Give a plain path, define the "
                        f"variable before running (export SCRATCH=/path), or drop the temporary space with "
                        f"--tmp-dir '' (the option is remembered in kontiguity_config.yaml)")
    tag = hashlib.sha1(outdir.encode()).hexdigest()[:6]
    _TMP[outdir] = os.path.join(root, f"kontiguity_{os.path.basename(outdir)}_{tag}")
    return _TMP[outdir]


def tmp_root(outdir):
    return _TMP.get(os.path.abspath(outdir))


_NREFS = {}


def _n_refs(outdir, species):
    """Number of references of a species in <outdir>/samples.tsv (1 when unknown)."""
    p = os.path.join(outdir, "samples.tsv")
    try:
        key = (p, os.path.getmtime(p))
    except OSError:
        return 1
    if key not in _NREFS:
        # only the 'species' column (other columns, e.g. the run lists of DToL species, can be very large)
        import pandas as pd
        try:
            sp = pd.read_csv(p, sep="\t", usecols=["species"], dtype=str, keep_default_na=False).species
            _NREFS[key] = sp.value_counts().to_dict()
        except (ValueError, OSError):
            _NREFS[key] = {}
    return max(1, _NREFS[key].get(species, 1))


class Layout:
    """Output tree of one unit (species x reference).

    <outdir>/
      samples.tsv, runs.tsv, kontiguity_config.yaml, logs/, workflow/
      species_summary.tsv, strong_candidates.tsv        all species (updated when a species is finalized)
      <species>/                                        RESULTS (what is kept and shared)
        <species>.log                                   every log of the species, in step order
        <P>.reference.fa                                reference used
        <P>.contigs.fa, <P>.contigs.tsv                 recovered contigs and their characteristics
        <P>.mcool                                       Hi-C map on reference + contigs (map.keep_mcool)
        <P>.classification.tsv                          one table: call, score, features, known plasmids
        figures/profiles/  figures/describe/            classification profiles, describe figures (PNG)
        .kontiguity/                                    small bookkeeping files (step markers, chromosome tables)
        work/                                           intermediate files, deleted at the end (finalize)
          logan/  <reference>/ reference/ retrieve/ contigs/ hic/ classification/ describe/ logs/
      <P> = <species>, or <species>.<reference> when a species has several references
            (figures/<reference>/... then).

    Reads are never written: they are streamed from ENA (or the local files) into the aligners.
    With --tmp-dir, logan/, the retrieve working files (read bins, assemblies), the Hi-C working files
    (BAM, pairs) and the .mcool go to <tmp-dir>/kontiguity_<outdir name>_<hash>/<species>/[<reference>/].

    Trees made by kontiguity < 0.4 (<species>/<reference>/... with .status/ folders) are still read
    ('legacy'); 'kontiguity finalize' converts them.
    """

    def __init__(self, outdir, row):
        self.outdir = os.path.abspath(outdir)
        self.row = row
        self.species = row["species"]
        self.unit = row["unit"]
        self.ref_slug = row["ref_slug"]
        self.species_dir = os.path.join(self.outdir, row["species"])
        self.meta_dir = os.path.join(self.species_dir, ".kontiguity")
        self.legacy = (not os.path.isdir(self.meta_dir)) and (
            os.path.isdir(os.path.join(self.species_dir, ".status")) or
            os.path.isdir(os.path.join(self.species_dir, row["ref_slug"], ".status")))
        self.work_species = self.species_dir if self.legacy else os.path.join(self.species_dir, "work")
        self.unit_dir = os.path.join(self.work_species, row["ref_slug"])
        # bulky files: in the temporary space when --tmp-dir is given, otherwise in the work tree
        self.tmp = tmp_root(self.outdir)
        self.species_tmp = os.path.join(self.tmp, row["species"]) if self.tmp else self.work_species
        self.unit_tmp = os.path.join(self.species_tmp, row["ref_slug"]) if self.tmp else self.unit_dir
        self.logan_dir = os.path.join(self.species_tmp, "logan")
        self.ref_dir = os.path.join(self.unit_dir, "reference")
        self.retrieve_dir = os.path.join(self.unit_dir, "retrieve")
        self.contigs_dir = os.path.join(self.unit_dir, "contigs")
        self.hic_dir = os.path.join(self.unit_dir, "hic")
        self.class_dir = os.path.join(self.unit_dir, "classification")
        self.describe_dir = os.path.join(self.unit_dir, "describe")
        # read bins, indexes, assemblies; Hi-C BAM files and pairs
        self.retrieve_work = os.path.join(self.unit_tmp, "retrieve") if self.tmp else self.retrieve_dir
        self.hic_work = os.path.join(self.unit_tmp, "hic", "hicstuff") if self.tmp else os.path.join(self.hic_dir, "hicstuff")
        self.filter_work = os.path.join(self.unit_tmp, "filter") if self.tmp else os.path.join(self.contigs_dir, "tmp")
        # results
        self.multi_ref = _n_refs(self.outdir, self.species) > 1
        self.prefix = f"{self.species}.{self.ref_slug}" if self.multi_ref else self.species
        self.fig_dir = os.path.join(self.species_dir, "figures", *( [self.ref_slug] if self.multi_ref else []))
        self.unit_meta = os.path.join(self.meta_dir, self.ref_slug)

    def res(self, what):
        """Path of a result file: res('reference.fa') -> <species>/<P>.reference.fa"""
        return os.path.join(self.species_dir, f"{self.prefix}.{what}")

    @property
    def species_log(self): return os.path.join(self.species_dir, f"{self.species}.log")

    # files -------------------------------------------------------------
    @property
    def ref_fa(self): return os.path.join(self.ref_dir, "ref.fa")
    @property
    def ref_chroms(self): return os.path.join(self.ref_dir, "chromosomes.tsv")
    @property
    def raw_contigs(self): return os.path.join(self.retrieve_dir, "contigs_raw.fa")
    @property
    def raw_info(self): return os.path.join(self.retrieve_dir, "contigs_raw.tsv")
    @property
    def contigs_fa(self): return os.path.join(self.contigs_dir, "contigs.fa")
    @property
    def contigs_info(self): return os.path.join(self.contigs_dir, "contigs_info.tsv")
    @property
    def genome_fa(self): return os.path.join(self.contigs_dir, "genome.fa")
    @property
    def genome_chroms(self): return os.path.join(self.contigs_dir, "genome_chromosomes.tsv")
    @property
    def mcool(self):
        """The contact map as seen by classify/describe (a link to mcool_store when --tmp-dir is used)."""
        return os.path.join(self.hic_dir, f"{self.row['species']}.{self.row['ref_slug']}.mcool")
    @property
    def mcool_store(self):
        """Where 'map' writes the contact map."""
        return os.path.join(os.path.join(self.unit_tmp, "hic") if self.tmp else self.hic_dir,
                            f"{self.row['species']}.{self.row['ref_slug']}.mcool")
    @property
    def report(self): return os.path.join(self.class_dir, "contigs_report.tsv")

    def step_dir(self, step):
        """Logs of the unit (old trees: 'load' logs per species)."""
        return self.work_species if step.split(".")[0] == "load" else self.unit_dir

    def status_dir(self, step):
        """Step markers: kept in <species>/.kontiguity/<reference>/status/ (survive the deletion of work/)."""
        if self.legacy:
            return os.path.join(self.step_dir(step), ".status")
        if step.split(".")[0] == "load":
            return os.path.join(self.meta_dir, "status")
        return os.path.join(self.unit_meta, "status")

    @property
    def bins_dir(self):
        """Read bins of the WGS runs (one per run part)."""
        return os.path.join(self.retrieve_work, "unmapped")

    @property
    def pairs_dir(self):
        """Sorted pairs of the Hi-C runs (one per run part)."""
        return os.path.join(self.hic_work, "pairs")

    def marker(self, step, state="done"):
        return os.path.join(self.status_dir(step), f"{step}.{state}")

    def is_done(self, step):
        """Done, and not invalidated (<step>.stale: e.g. describe after classify was run again)."""
        return os.path.isfile(self.marker(step)) and not self.is_stale(step)

    def is_stale(self, step):
        return os.path.isfile(self.marker(step.split(".")[0], "stale"))

    def mark_stale(self, step, why=""):
        """Invalidates a step that was done (its results are out of date) without removing its markers."""
        os.makedirs(self.status_dir(step), exist_ok=True)
        atomic_write(self.marker(step, "stale"),
                     json.dumps(dict(time=datetime.datetime.now().isoformat(timespec="seconds"), why=why), indent=1))

    def mark(self, step, state="done", info=None):
        d = os.path.dirname(self.marker(step))
        os.makedirs(d, exist_ok=True)
        # chunk jobs of a same step can mark it at the same moment: atomic write, tolerant removal
        atomic_write(self.marker(step, state),
                     json.dumps(dict(time=datetime.datetime.now().isoformat(timespec="seconds"), **(info or {})), indent=1))
        for s in ("done", "failed", "running"):
            if s != state:
                remove_quietly(self.marker(step, s))
        if state == "done" and "." not in step:
            remove_quietly(self.marker(step, "stale"))

    def log(self, step):
        d = os.path.join(self.step_dir(step), "logs")
        os.makedirs(d, exist_ok=True)
        # runs aligned in parallel write their own log: logs/align_hic.ERR123.part0.log
        name = step.split(".")[0] + (f".{self.task}" if getattr(self, "task", None) else "")
        return os.path.join(d, f"{name}.log")


def pipeline_names(cmd):
    """Program names of the commands of the last pipeline of a shell command line (best effort: quotes,
    $(...) and >(...) are skipped), e.g. 'a x | b -y | c' -> ['a', 'b', 'c']."""
    parts, cur, q, depth, i = [], "", None, 0, 0
    while i < len(cmd):
        ch = cmd[i]
        if q:
            q = None if ch == q else q
        elif ch in "'\"":
            q = ch
        elif ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        elif depth == 0 and cmd.startswith(("&&", "||"), i):
            parts, cur, i = [], "", i + 2           # a new pipeline starts
            continue
        elif depth == 0 and ch in ";\n":
            parts, cur = [], ""
            i += 1
            continue
        elif depth == 0 and ch == "|":
            parts.append(cur)
            cur = ""
            i += 1
            continue
        cur += ch
        i += 1
    parts.append(cur)
    names = []
    for p in parts:
        w = [x for x in p.split() if "=" not in x.split("/")[0]] or ["?"]
        prog = os.path.basename(w[0])
        if prog.startswith("python") and len(w) > 2 and w[1] == "-m":
            prog = w[2]
        names.append(prog)
    return names


def _tail(path, n=15):
    try:
        with open(path, errors="replace") as fh:
            return "".join(fh.readlines()[-n:])
    except OSError:
        return ""


def run(cmd, log_path, logger=None, cwd=None, env=None, check=True):
    """Runs a shell command (bash, pipefail), appending its output to log_path. On failure, the error names
    the commands of the pipeline that failed (exit status of each) and shows the end of the log, and of the
    side logs (log_path + '.<tool>', e.g. the minimap2 log) written by the command."""
    logger = logger or logging.getLogger("kontiguity")
    os.makedirs(os.path.dirname(log_path) or ".", exist_ok=True)
    logger.info(f"$ {cmd}")
    t0 = time.time()
    status = log_path + ".status"
    # exit status of every command of the (last) pipeline, taken right after it, before anything else
    wrapped = (f"{cmd}\nrc=$? st=\"${{PIPESTATUS[*]}}\"\n"
               f"[ $rc = 0 ] || echo \"$st\" > {shlex.quote(status)}\nexit $rc")
    with open(log_path, "a") as log:
        log.write(f"\n# {datetime.datetime.now():%Y-%m-%d %H:%M:%S}  $ {cmd}\n")
        log.flush()
        p = subprocess.run(["bash", "-o", "pipefail", "-c", wrapped], stdout=log, stderr=subprocess.STDOUT,
                           cwd=cwd, env=env)
    if p.returncode != 0 and check:
        failed = ""
        if os.path.isfile(status):
            codes = open(status).read().split()
            os.remove(status)
            names = pipeline_names(cmd)
            if len(codes) > 1:
                if len(names) != len(codes):
                    names = [f"command {i + 1}" for i in range(len(codes))]
                bad = [f"{n} (exit {c}{', killed: out of memory?' if c in ('137', '9') else ''})"
                       for n, c in zip(names, codes) if c != "0"]
                failed = "failed in the pipeline: " + ", ".join(bad) + "\n"
                if all(c in ("0", "141") for c in codes):   # 141: SIGPIPE, a reader stopped early
                    failed = ""
        side = ""
        d, base = os.path.split(log_path)
        for f in sorted(os.listdir(d or ".")):
            fp = os.path.join(d, f)
            if f.startswith(base + ".") and f != os.path.basename(status) and os.path.getmtime(fp) >= t0 - 1:
                side += f"--- last lines of {fp} ---\n{_tail(fp, 10)}"
        raise StepError(f"command failed (exit {p.returncode}) after {time.time() - t0:.0f}s: {cmd}\n{failed}"
                        f"--- last lines of {log_path} ---\n{_tail(log_path)}{side}")
    return p.returncode


def require(*tools):
    missing = [t for t in tools if shutil.which(t) is None]
    if missing:
        import sys
        raise StepError(f"missing executable(s) in PATH: {', '.join(missing)} (Python used: {sys.executable}; "
                        f"PATH: {os.environ.get('PATH', '')}). Install them in the environment of this Python "
                        f"(environment.yml); in a workflow job, check that the job activates the environment")


def gz_writer_cmd(threads=4):
    return f"pigz -p {threads}" if shutil.which("pigz") else "gzip"
