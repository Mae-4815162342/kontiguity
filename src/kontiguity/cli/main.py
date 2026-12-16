"""kontiguity command-line interface.

    kontiguity dtol         build a sample table from the Darwin Tree of Life portal
    kontiguity run          the whole pipeline (or a --from/--to range) on this machine, job after job
    kontiguity workflow     write the Snakemake workflow (and SLURM profile) that runs the jobs on a cluster
    kontiguity plan         list the jobs (runs.tsv, jobs.tsv), for any other job manager
    kontiguity job          run one job (what every job of the workflow runs)
    kontiguity classify     classify again (e.g. new parameters), or classify the contigs of any .mcool
    kontiguity describe     describe again
    kontiguity status       progress of every unit
    kontiguity finalize     export the results of finished species, delete the intermediate files
    kontiguity centromeres  centromeres of the chromosomes of any .mcool (detected from the Hi-C map)
"""
import copy
import os
import shlex
import shutil
import sys

import click

from kontiguity import __version__

# the external tools (aria2c, minimap2, hicstuff...) are installed next to this Python by environment.yml:
# make them visible even when the environment is not activated (workflow jobs run kontiguity by its
# absolute path)
_ENV_BIN = os.path.dirname(sys.executable)
if _ENV_BIN not in os.environ.get("PATH", "").split(os.pathsep):
    os.environ["PATH"] = _ENV_BIN + os.pathsep + os.environ.get("PATH", "")
from kontiguity.settings import STEPS, JOBS, load_config, save_config     # noqa: E402
from kontiguity.samples import resolve_samples, load_samples, select_units  # noqa: E402
from kontiguity.utils.logging_setup import get_logger                       # noqa: E402


class CSV(click.ParamType):
    name = "a,b,c"

    def __init__(self, cast=str):
        self.cast = cast

    def convert(self, value, param, ctx):
        if isinstance(value, (list, tuple)):
            return list(value)
        try:
            return [self.cast(v) for v in str(value).split(",") if v != ""]
        except ValueError:
            self.fail(f"{value!r} is not a comma-separated list of {self.cast.__name__}", param, ctx)


def _opts(*decorators):
    def deco(f):
        for d in reversed(decorators):
            f = d(f)
        return f
    return deco


# ------------------------------------------------------------------ shared option groups
outdir_option = click.option("-o", "--outdir", required=True, type=click.Path(file_okay=False),
                             help="Output directory (created if needed).")
input_options = _opts(
    outdir_option,
    click.option("--table", type=click.Path(exists=True, dir_okay=False),
                 help="Sample table (CSV/TSV) with Darwin Tree of Life headers: name, ref, wgs, hic "
                      "[+ layout_WGS, protocol_WGS, layout_Hi-C, protocol_Hi-C, chroms, enzymes, wgs_tech]. See README."),
    click.option("-n", "--name", help="Species / experiment name (direct input)."),
    click.option("-r", "--ref", help="Reference(s): assembly accession(s) (GCA_...) or FASTA path(s), comma-separated."),
    click.option("--wgs", help="WGS ('assembly') runs: SRA/ENA run accessions or local FASTQ, comma-separated; "
                               "paired local files joined by ':' (R1.fq.gz:R2.fq.gz)."),
    click.option("--hic", help="Hi-C runs: run accessions or local paired FASTQ 'R1.fq.gz:R2.fq.gz', comma-separated."),
    click.option("--wgs-tech", help="Technology of the --wgs runs (comma-separated, one per run or one for all): "
                                    "hifi | clr | ont | short | auto [auto]."),
    click.option("--hic-protocol", help="Hi-C protocol of the --hic runs (e.g. 'Arima v2', 'Omni-C'), used to choose the enzymes."),
    click.option("--chroms", type=click.Path(exists=True, dir_okay=False),
                 help="Sequence table of a local reference (CSV/TSV: id, sequence_type[, sequence_name]); "
                      "sequence_type: chromosome | organelle | unplaced | ..."),
    click.option("-u", "--unit", "units", multiple=True,
                 help="Restrict to these units ('Species_name/REF'), species or names (repeatable)."),
)
common_options = _opts(
    click.option("-t", "--threads", type=int, help="Threads [8]; in a workflow, the threads of each job."),
    click.option("--config", "user_config", type=click.Path(exists=True, dir_okay=False),
                 help="YAML file overriding any default parameter (see README, 'Configuration')."),
    click.option("--keep-tmp", is_flag=True, default=None, help="Keep intermediate files (read bins, assemblies, pairs...)."),
    click.option("--tmp-dir", help="Space for the bulky files (Logan contigs, read bins, assemblies, Hi-C BAM and "
                                    "pairs, .mcool), e.g. '$SCRATCH/kontiguity'; must be visible from every node. "
                                    "--tmp-dir '' goes back to the output tree."),
    click.option("--keep-mcool/--no-keep-mcool", default=None,
                 help="Keep the .mcool (<species>/<species>.mcool) in the results, even with --tmp-dir / --no-tmp [keep]."),
    click.option("--keep-work/--no-keep-work", default=None,
                 help="At the end of a species, keep <species>/work/ [no-keep-work]. Remembered for the next commands."),
    click.option("--finalize/--no-finalize", "finalize", default=None,
                 help="Finalize the species after describe (export to <species>/, delete work/) [finalize]. "
                      "Remembered for the next commands."),
    click.option("--no-tmp", is_flag=True, default=None,
                 help="Delete the read bins, Hi-C pairs and the .mcool as soon as no later step needs them."),
    click.option("--force", is_flag=True, help="Redo steps already marked as done."),
    click.option("-v", "--verbose", is_flag=True, help="Also print the log on the terminal."),
)
reads_options = _opts(
    click.option("--no-logan", is_flag=True, default=None, help="Do not use Logan: always align and assemble the WGS reads."),
    click.option("--logan-keep-reads", is_flag=True, default=None,
                 help="Align and assemble the reads even when Logan contigs exist (both are used)."),
    click.option("--logan-url", help="Logan contigs URL template [{acc} placeholder]."),
    click.option("--max-gb-per-job", type=float,
                 help="Runs with more bases are aligned in several jobs (parts), so that each stays under 24 h [200]."),
    click.option("--download-connections", type=int, help="aria2c connections per downloaded file [8]."),
    click.option("--keep-downloads", is_flag=True, default=None,
                 help="Keep the downloaded reads (deleted by default once no step needs them)."),
)
align_options = _opts(
    click.option("--min-mapq", type=int, help="Minimal MAPQ of both Hi-C mates [10] (30 in kontiguity < 0.6)."),
    click.option("--no-hic-trim", is_flag=True, default=None,
                 help="Do not cut the Hi-C reads at their ligation junction."),
    click.option("--minimap2-opts", help="Extra minimap2 options of the read alignments (WGS and Hi-C), quoted."),
)
retrieve_options = _opts(
    click.option("--min-contig-len", type=int, help="Minimal contig length in bp [1000]."),
    click.option("--megahit-opts", help="Extra MEGAHIT options (short reads), quoted."),
    click.option("--flye-opts", help="Extra Flye options (long reads), quoted."),
)
filter_options = _opts(
    click.option("--contigs", type=click.Path(exists=True, dir_okay=False),
                 help="Use your own contigs (FASTA) as candidates instead of assembling them."),
    click.option("--max-ref-cov", type=float, help="Keep contigs with less than this fraction aligned to the reference [0.5]."),
    click.option("--min-identity", type=float, help="Minimal identity of a reference alignment to count [0.90]."),
    click.option("--max-contig-len", type=int, help="Maximal contig length in bp [2000000]."),
    click.option("--no-dedup", is_flag=True, default=None, help="Do not remove redundant contigs."),
    click.option("--minimap2-preset", help="minimap2 preset for contig re-alignment [asm20]."),
)
map_options = _opts(
    click.option("--genome", type=click.Path(exists=True, dir_okay=False),
                 help="Use your own (augmented) reference FASTA instead of the 'filter' output; sequence types from "
                      "--chroms, otherwise sequences >= host-min-len are chromosomes."),
    click.option("--enzymes", help="Hi-C enzymes ('DpnII,HinfI', 'dnase', ...) [auto: from the protocol]."),
    click.option("--hic-filter", is_flag=True, default=None, help="hicstuff --filter (removes loops/uncuts; kills intra contacts of small contigs)."),
    click.option("--no-duplicates", is_flag=True, default=None, help="Keep PCR duplicates."),
    click.option("--resolutions", type=CSV(int), help="mcool resolutions, the first one is the base [5000,10000,50000,100000]."),
    click.option("--no-balance", is_flag=True, default=None, help="Do not balance the matrices."),
)
classify_options = _opts(
    click.option("--mcool", type=click.Path(exists=True, dir_okay=False),
                 help="Classify the contigs of an existing .mcool (sequence types from --chroms or by length)."),
    click.option("--mcool-fasta", type=click.Path(exists=True, dir_okay=False),
                 help="With --mcool: FASTA of the sequences of the .mcool (palindromes, GC)."),
    click.option("--model", help="Classifier JSON [builtin]."),
    click.option("--threshold", type=float, help="Probability threshold [0.5]."),
    click.option("--min-depth", type=int, help="Minimal trans Hi-C contacts to evaluate a contig [5000]."),
    click.option("--min-effect", type=float, help="Minimal signal amplitude of a strong candidate [0.30]."),
    click.option("--min-copies", type=float, help="Minimal copy number of a strong candidate (WGS coverage, else Hi-C) "
                                                   "[5]; 0 disables the copy-number rule."),
    click.option("--max-chrom-share", type=float, help="Share of the excess contacts on one chromosome above which "
                                                       "(with --max-chrom-oe) a contig is a chromosomal fragment [0.4]."),
    click.option("--max-chrom-oe", type=float, help="Enrichment of the best chromosome vs the others [2.0]."),
    click.option("--centro-peak-frac", type=float, help="Share of the chromosomes with a strong peak for "
                                                        "CENTROMERE_LIKE [0.75]."),
    click.option("--centro-peak-share", type=float, help="Share of the excess in those peaks for CENTROMERE_LIKE [0.3]."),
    click.option("--resolution", type=int, help="Resolution used for the profiles [5000, the training resolution]."),
    click.option("--host-min-len", type=int, help="Minimal host chromosome length [100000]."),
    click.option("--recovered-only", is_flag=True, default=None, help="Classify only recovered contigs (not reference scaffolds/organelles)."),
    click.option("--contig-files", is_flag=True, default=None,
                 help="Also write one JSON file per contig (off by default: thousands of files; the report has it all)."),
    click.option("--no-palindromes", is_flag=True, default=None, help="Do not search palindromes in the contigs."),
    click.option("--no-molecules", is_flag=True, default=None,
                 help="Do not classify / describe the molecules (several contigs of one small Hi-C community) on their "
                      "pooled contacts, only the contigs."),
    click.option("--plots", type=click.Choice(["none", "candidates", "all"]), help="Contact-profile plots [candidates]."),
)
describe_options = _opts(
    click.option("--known", type=click.Path(exists=True, dir_okay=False),
                 help="FASTA of known sequences (e.g. the 2-micron plasmid) to look for among the recovered contigs."),
    click.option("--describe-contigs", type=click.Choice(["candidates", "strong", "all", "recovered"]),
                 help="Contigs drawn by describe [candidates: every contig scored by the classifier, whatever its "
                      "call; strong: STRONG_CANDIDATE, WEAK_SIGNAL and NUCLEAR_UNANCHORED only; all: every non-chromosome sequence]."),
    click.option("--describe-max", type=int, help="Maximal number of contigs drawn, best calls/scores first "
                                                  "(0 = no limit) [200]."),
    click.option("--describe-binnings", type=CSV(int), help="Resolutions of the describe figures [10000]."),
    click.option("--self-map-resolution", type=int,
                 help="Resolution of the contact map of each contig (circularity) [finest of the .mcool]."),
    click.option("--centromeres", "centromeres_bed", type=click.Path(exists=True, dir_okay=False, resolve_path=True),
                 help="BED of the host centromeres for the centromere pileup [detected from the Hi-C map]."),
    click.option("--centromere-resolution", type=int,
                 help="Fine resolution of the centromere detection [finest >= coarse / 5]."),
    click.option("--centromere-min-support", type=float,
                 help="Keep a centromere with a cross-validated support >= this share of the other chromosomes [0.5]."),
    click.option("--no-centromeres", is_flag=True, default=None, help="No centromere pileup in the describe figures."),
    click.option("--centromere-window", type=int, help="Centromere pileup: +- this many bp [200000]."),
    click.option("--formats", type=CSV(), help="Figure formats [png]."),
    click.option("--no-describe-plots", is_flag=True, default=None, help="Only the tables (recovered contigs, known hits)."),
)
all_step_options = _opts(reads_options, align_options, retrieve_options, filter_options, map_options,
                         classify_options, describe_options)

# CLI option -> configuration key(s)
MAP = {
    "threads": [("threads",)], "keep_tmp": [("keep_tmp",)], "keep_mcool": [("map", "keep_mcool")], "tmp_dir": [("tmp_dir",)],
    "no_tmp": [("no_tmp",)], "logan_url": [("logan", "url")], "max_gb_per_job": [("reads", "max_gb_per_job")],
    "min_mapq": [("align", "min_mapq")], "minimap2_opts": [("align", "minimap2_opts")],
    "download_connections": [("download", "connections")], "keep_downloads": [("download", "keep")],
    "megahit_opts": [("retrieve", "megahit_opts")], "flye_opts": [("retrieve", "flye_opts")],
    "min_contig_len": [("retrieve", "min_contig_len"), ("filter", "min_contig_len")],
    "max_ref_cov": [("filter", "max_ref_cov")], "min_identity": [("filter", "min_identity")],
    "max_contig_len": [("filter", "max_contig_len")], "minimap2_preset": [("filter", "minimap2_preset")],
    "enzymes": [("map", "enzymes")], "hic_filter": [("map", "filter_events")], "resolutions": [("map", "resolutions")],
    "model": [("classify", "model")], "threshold": [("classify", "threshold")], "min_depth": [("classify", "min_depth")],
    "min_effect": [("classify", "min_effect")], "min_copies": [("classify", "min_copies")],
    "max_chrom_share": [("classify", "max_chrom_share")], "max_chrom_oe": [("classify", "max_chrom_oe")],
    "centro_peak_frac": [("classify", "centro_peak_frac")], "centro_peak_share": [("classify", "centro_peak_share")],
    "resolution": [("classify", "resolution")], "host_min_len": [("classify", "host_min_len")], "plots": [("classify", "plots")],
    "contig_files": [("classify", "contig_files")], "keep_work": [("finalize", "keep_work")], "finalize": [("finalize", "enabled")],
    "known": [("describe", "known")], "describe_contigs": [("describe", "contigs")],
    "describe_max": [("describe", "max_contigs")], "describe_binnings": [("describe", "binnings")],
    "formats": [("describe", "formats")], "self_map_resolution": [("describe", "self_map_resolution")],
    "centromeres_bed": [("describe", "centromeres_bed")], "centromere_window": [("describe", "centromere_window")],
    "centromere_resolution": [("describe", "centromere_resolution")],
    "centromere_min_support": [("describe", "centromere_min_support")],
    "max_jobs": [("workflow", "max_jobs")],
}
NEGATED = {"no_logan": ("logan", "enabled"), "logan_keep_reads": ("logan", "skip_reads_if_available"),
           "no_hic_trim": ("align", "hic_trim"),
           "no_dedup": ("filter", "dedup"), "no_duplicates": ("map", "duplicates"), "no_balance": ("map", "balance"),
           "recovered_only": ("classify", "include_reference_scaffolds"),
           "no_palindromes": ("classify", "palindromes"), "no_molecules": ("classify", "molecules"),
           "no_describe_plots": ("describe", "plots"), "no_centromeres": ("describe", "centromeres")}
ONOFF = ("keep_mcool", "keep_work", "finalize")


def overrides(kw):
    ov = {}

    def put(path, v):
        d = ov
        for k in path[:-1]:
            d = d.setdefault(k, {})
        d[path[-1]] = v

    for k, v in kw.items():
        # on/off options (--x/--no-x): False is a choice, not an absent flag
        if v is None or v == () or v is False and k not in NEGATED and k not in ONOFF:
            continue
        if k in MAP:
            for p in MAP[k]:
                put(p, v)
        elif k in NEGATED and v:
            put(NEGATED[k], False)
    for spec in kw.get("res") or ():
        job, _, vals = spec.partition("=")
        if job not in JOBS:
            raise click.BadParameter(f"--res: unknown job '{job}' ({', '.join(JOBS)})")
        th, mem, hours = (vals.split(",") + [None, None, None])[:3]
        put(("workflow", "resources", job), {k: v for k, v in dict(
            threads=int(th) if th else None, mem_gb=float(mem.rstrip("Gg")) if mem else None,
            hours=float(hours) if hours else None).items() if v is not None})
    return ov


def prepare(kw, save=True):
    try:
        samples = resolve_samples(kw["outdir"], kw.get("table"), kw.get("name"), kw.get("ref"), kw.get("wgs"),
                                  kw.get("hic"), kw.get("wgs_tech"), kw.get("chroms"), None, kw.get("hic_protocol"),
                                  list(kw.get("units") or []))
        cfg = load_config(kw["outdir"], kw.get("user_config"), overrides(kw))
    except (FileNotFoundError, ValueError) as e:
        raise click.ClickException(str(e))
    if cfg.get("no_tmp") and cfg.get("keep_tmp"):
        raise click.ClickException("--no-tmp and --keep-tmp are incompatible (check kontiguity_config.yaml if you did "
                                   "not give both: options are remembered from previous commands)")
    if cfg.get("tmp_dir"):     # checked here, once, rather than failing in every job
        from kontiguity.utils.runner import set_tmp_dir, StepError
        try:
            set_tmp_dir(kw["outdir"], cfg["tmp_dir"])
        except StepError as e:
            raise click.ClickException(str(e))
    if save:
        save_config(kw["outdir"], copy.deepcopy(cfg))
    logger = get_logger(kw["outdir"], verbose=kw.get("verbose", False))
    fz = cfg.get("finalize", {})
    if save and not fz.get("enabled", True) and kw.get("finalize") is None:
        logger.warning("finalize is disabled by a previous --no-finalize (kontiguity_config.yaml): the results "
                       "folders are not updated and work/ is kept; --finalize to enable it again")
    return samples, cfg, logger


def _user_inputs(kw):
    return {k: kw.get(k) for k in ("contigs", "genome", "mcool", "chroms", "mcool_fasta") if kw.get(k)}


def _plan_runs(samples, kw, cfg, logger, network=True):
    from kontiguity.reads import plan_runs
    return plan_runs(samples, kw["outdir"], cfg, logger, network=network, refresh=kw.get("refresh", False))


def execute(first, last, kw):
    from kontiguity.pipeline import run_local
    samples, cfg, logger = prepare(kw)
    ui = _user_inputs(kw)
    steps = STEPS[STEPS.index(first): STEPS.index(last) + 1]
    if any(s in steps for s in ("prepare", "align_wgs", "assemble", "align_hic", "map")) and \
            not ui.get("mcool"):
        _plan_runs(samples, kw, cfg, logger)
    logger.info(f"kontiguity {__version__}: steps {first}->{last} on {len(samples)} unit(s): {', '.join(samples.unit)}")
    failed = run_local(samples, kw["outdir"], cfg, logger, first, last, kw.get("force", False), ui)
    if failed:
        click.echo(f"FAILED: {', '.join(failed)} (see {kw['outdir']}/logs/kontiguity.log and <species>/work/.../logs/)", err=True)
        sys.exit(1)


@click.group(context_settings=dict(help_option_names=["-h", "--help"], max_content_width=110))
@click.version_option(__version__, prog_name="kontiguity")
def cli():
    """Recovery of extrachromosomal eukaryotic contigs and Hi-C contact classification (plasmid detection)."""


@cli.command("run")
@input_options
@common_options
@all_step_options
@click.option("--from", "first", type=click.Choice(STEPS), default="prepare", show_default=True, help="First step.")
@click.option("--to", "last", type=click.Choice(STEPS), default="describe", show_default=True, help="Last step.")
@click.option("--refresh", is_flag=True, help="Query ENA and Logan again for runs already in runs.tsv.")
def run_cmd(first, last, **kw):
    """Run the whole pipeline on this machine (or the --from/--to range of steps), job after job:
    prepare, align_wgs, assemble, filter, index, align_hic, map, classify, describe. On a cluster, use
    'kontiguity workflow' instead."""
    if STEPS.index(first) > STEPS.index(last):
        raise click.BadParameter("--from is after --to")
    execute(first, last, kw)


@cli.command("classify")
@input_options
@common_options
@classify_options
def classify_cmd(**kw):
    """Classify the contact profiles of the contigs (plasmid-like 'hitchhiking' signal) and write the per-contig
    report; with --mcool, those of any contact map."""
    execute("classify", "classify", kw)


@cli.command("describe")
@input_options
@common_options
@describe_options
def describe_cmd(**kw):
    """Describe the recovered contigs again: table, known sequences (--known), descriptive Hi-C figures."""
    execute("describe", "describe", kw)


workflow_options = _opts(
    click.option("--max-jobs", type=click.IntRange(1), help="At most this many jobs submitted at once [20]."),
    click.option("--res", multiple=True, help="Resources of a job type, 'job=threads,memGB,hours' with job in "
                 + ", ".join(JOBS) + ", e.g. 'align-hic=32,48,24' (repeatable)."),
    click.option("--refresh", is_flag=True, help="Query ENA and Logan again for runs already in runs.tsv."),
)


def _plan(kw):
    from kontiguity.pipeline import plan_jobs
    samples, cfg, logger = prepare(kw)
    runs = _plan_runs(samples, kw, cfg, logger)
    jobs = plan_jobs(samples, kw["outdir"], cfg)
    # jobs.tsv keeps the jobs of the units planned before (other batches of species), updated for these ones
    import pandas as pd
    path = os.path.join(kw["outdir"], "jobs.tsv")
    every = jobs.astype(str)
    if os.path.isfile(path):
        old = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        every = pd.concat([old[~old.unit.isin(jobs.unit)], every], ignore_index=True)
    every.to_csv(path, sep="\t", index=False)
    return samples, cfg, logger, runs, jobs


def _jobs_summary(jobs, runs):
    lines = [f"{len(jobs)} job(s) for {jobs.unit.nunique()} unit(s): " +
             ", ".join(f"{n} {j}" for j, n in jobs.job.value_counts().reindex(list(JOBS)).dropna().astype(int).items())]
    logan = runs[(runs.kind == "wgs") & (runs.logan == "available")]
    if len(logan):
        lines.append(f"{len(logan)} WGS run(s) covered by Logan: not aligned")
    big = runs[runs.parts.astype(str) != "1"]
    if len(big):
        lines.append(f"{len(big)} run(s) split into parts (reads.max_gb_per_job): " +
                     ", ".join(f"{r.run} ({r.parts})" for r in big.itertuples()))
    return "\n".join(lines)


@cli.command("plan")
@input_options
@common_options
@all_step_options
@workflow_options
def plan_cmd(**kw):
    """List the jobs: resolves the runs (ENA file reports, Logan availability; runs.tsv) and writes jobs.tsv
    (one row per job: dependencies and resources), for any job manager. 'kontiguity workflow' does the same and
    writes a ready-to-run Snakemake workflow."""
    samples, cfg, logger, runs, jobs = _plan(kw)
    click.echo(_jobs_summary(jobs, runs))
    click.echo(f"-> {os.path.join(kw['outdir'], 'runs.tsv')}, {os.path.join(kw['outdir'], 'jobs.tsv')}")


@cli.command("workflow")
@input_options
@common_options
@all_step_options
@workflow_options
@click.option("--slurm-partition", help="SLURM partition of the jobs.")
@click.option("--slurm-account", help="SLURM account of the jobs.")
@click.option("--slurm-qos", help="SLURM QOS of the jobs.")
@click.option("--slurm-extra", help="Other sbatch options of every job, e.g. '--constraint=avx2 --nice=100'.")
@click.option("--setup", "setup", help="Shell line run at the start of every job, e.g. 'module load cuda'.")
def workflow_cmd(slurm_partition, slurm_account, slurm_qos, slurm_extra, setup, **kw):
    """Write the Snakemake workflow that runs the jobs on a cluster (<outdir>/workflow/): the Snakefile, its
    configuration and a SLURM profile. Snakemake submits the jobs itself (at most --max-jobs at once), in the
    order of their dependencies, and resubmits a failed job once; started again, it only runs what is left."""
    import yaml
    from importlib import resources as ir
    samples, cfg, logger, runs, jobs = _plan(kw)
    out = os.path.abspath(kw["outdir"])
    wdir = os.path.join(out, "workflow")
    os.makedirs(os.path.join(wdir, "profiles", "slurm"), exist_ok=True)
    os.makedirs(os.path.join(wdir, "profiles", "local"), exist_ok=True)
    snakefile = os.path.join(wdir, "Snakefile")
    with ir.files("kontiguity").joinpath("workflow", "Snakefile").open() as src, open(snakefile, "w") as dst:
        shutil.copyfileobj(src, dst)
    exe = shutil.which("kontiguity") or f"{sys.executable} -m kontiguity"
    with open(os.path.join(wdir, "config.yaml"), "w") as fh:
        yaml.safe_dump(dict(outdir=out, kontiguity=exe, setup=setup or ""), fh, sort_keys=False)
    extra = " ".join(x for x in [f"--qos={slurm_qos}" if slurm_qos else "", slurm_extra or ""] if x)
    dres = {k: v for k, v in dict(slurm_partition=slurm_partition, slurm_account=slurm_account,
                                   slurm_extra=f"'{extra}'" if extra else None).items() if v}
    prof = {"executor": "slurm", "jobs": int(cfg["workflow"]["max_jobs"]), "latency-wait": 120, "retries": 1,
            "rerun-incomplete": True, "keep-going": True, "printshellcmds": True,
            "max-jobs-per-second": 1, "max-status-checks-per-second": 0.1}
    if dres:
        prof["default-resources"] = dres
    with open(os.path.join(wdir, "profiles", "slurm", "config.yaml"), "w") as fh:
        yaml.safe_dump(prof, fh, sort_keys=False)
    with open(os.path.join(wdir, "profiles", "local", "config.yaml"), "w") as fh:
        yaml.safe_dump({"cores": "all", "rerun-incomplete": True, "keep-going": True, "printshellcmds": True},
                       fh, sort_keys=False)
    base = f"snakemake -s {shlex.quote(snakefile)} --configfile {shlex.quote(os.path.join(wdir, 'config.yaml'))}"
    click.echo(_jobs_summary(jobs, runs))
    click.echo(f"\nworkflow written to {wdir}/\n\non the cluster (from a login node, inside tmux/screen: Snakemake must keep "
               f"running while the jobs run):\n  {base} --profile {shlex.quote(os.path.join(wdir, 'profiles', 'slurm'))}\n"
               f"\non this machine:\n  {base} --profile {shlex.quote(os.path.join(wdir, 'profiles', 'local'))}\n"
               f"\ncheck first what would run:  {base} -n\n"
               + ("" if dres else "\n(no --slurm-partition / --slurm-account given: add them to "
                                  f"{os.path.join(wdir, 'profiles', 'slurm', 'config.yaml')} if your cluster needs them)\n"))


@cli.command("job")
@click.argument("name", type=click.Choice(list(JOBS)))
@outdir_option
@click.option("-u", "--unit", "unit", required=True, help="Unit ('Species_name/REF').")
@click.option("--run", "run_id", help="Run of a per-run job (align-wgs, align-hic) [all its runs].")
@click.option("--part", type=int, help="Part of the run [all its parts].")
@click.option("-t", "--threads", type=int, help="Threads [those of kontiguity_config.yaml].")
@click.option("--force", is_flag=True, help="Redo the steps of the job already marked as done.")
@click.option("-v", "--verbose", is_flag=True, help="Also print the log on the terminal.")
def job_cmd(name, outdir, unit, run_id, part, threads, force, verbose):
    """Run one job of one unit (what every job of the workflow runs): align-wgs, contigs, align-hic, analyse.
    Reads samples.tsv, runs.tsv and kontiguity_config.yaml of the output directory (written by 'kontiguity
    workflow' / 'plan'); never rewrites them, so that many jobs can start together."""
    from kontiguity.pipeline import run_job, use_tmp_dir
    from kontiguity.utils.runner import Layout
    try:
        samples = select_units(load_samples(outdir), [unit])
    except (FileNotFoundError, ValueError) as e:
        raise click.ClickException(str(e))
    if len(samples) != 1:
        raise click.ClickException(f"--unit {unit}: {len(samples)} units match (give 'Species_name/REF')")
    cfg = load_config(outdir)
    if threads:
        cfg["threads"] = threads
    logger = get_logger(outdir, verbose=verbose)
    use_tmp_dir(outdir, cfg)
    lay = Layout(outdir, samples.iloc[0].to_dict())
    tag = f" {run_id}" + (f" part {part}" if part is not None else "") if run_id else ""
    logger.info(f"kontiguity {__version__}: job {name} {lay.unit}{tag} ({cfg['threads']} threads)")
    try:
        run_job(name, lay, cfg, logger, force, run_id, part)
    except Exception as e:   # noqa: BLE001
        import traceback
        from kontiguity.utils.runner import StepError
        msg = str(e) if isinstance(e, StepError) else traceback.format_exc()
        logger.error(f"[{name}:{lay.unit}{tag}] FAILED: {msg}")
        click.echo(f"FAILED: {msg}", err=True)
        sys.exit(1)


def _species_options(f):
    for o in reversed([
        click.option("-o", "--output", required=True, help="Output table (.tsv or .csv)."),
        click.option("--clade", help="Only species of this clade: a name (Amoebozoa, Saccharomycotina...) or an "
                                     "NCBI taxonomy id."),
        click.option("--max-species", type=int, default=0, show_default=True,
                     help="At most this many species (0: all). ena: chromosome-level assemblies and the most Hi-C "
                          "data first; dtol: in the order of the portal."),
        click.option("--species", multiple=True, help="Keep species matching this regular expression (repeatable)."),
        click.option("--wgs-tech", type=CSV(), help="Keep only WGS runs of these technologies (hifi,clr,ont,short)."),
        click.option("--primary-only", is_flag=True, help="dtol: drop alternate-haplotype assemblies."),
        click.option("-t", "--threads", type=int, default=8, show_default=True),
        click.option("-v", "--verbose", is_flag=True),
    ]):
        f = o(f)
    return f


def _dtol(output, clade, max_species, species, wgs_tech, primary_only, threads, verbose, ref_policy, max_records,
          from_json, save_json, url):
    from kontiguity.dtol import dtol_table, EmptyTable
    from kontiguity.settings import DEFAULTS
    logger = get_logger(os.path.dirname(os.path.abspath(output)), verbose=verbose)
    try:
        policy = {"best": "latest", None: "all"}.get(ref_policy, ref_policy)
        df = dtol_table(output, url or DEFAULTS["urls"]["dtol"], policy, primary_only, wgs_tech,
                        list(species), max_records, threads, save_json, from_json, logger, clade, max_species)
    except (EmptyTable, RuntimeError) as e:
        raise click.ClickException(str(e))
    click.echo(f"{df.name.nunique()} species, {len(df)} (species, assembly) rows -> {output}")


@cli.command("species")
@click.option("--database", type=click.Choice(["dtol", "ena", "sra", "insdc"]), default="dtol", show_default=True,
              help="dtol: the Darwin Tree of Life portal; ena (= sra, insdc): every public run and assembly of "
                   "the INSDC archives (ENA mirrors the NCBI SRA), by --clade.")
@_species_options
@click.option("--max-runs", type=int, default=4, show_default=True,
              help="ena: at most this many Hi-C runs and this many WGS runs per species (the largest; WGS runs of "
                   "the same samples / studies as the Hi-C runs first). 0: all.")
@click.option("--ref-policy", type=click.Choice(["best", "latest", "all", "annotated"]), default=None,
              help="Which assemblies of a species become references [dtol: all; ena: best = one, the highest "
                   "assembly level, then the oldest accession]. annotated: dtol only.")
@click.option("--max-records", type=int, help="dtol: only fetch the first N portal records (tests).")
@click.option("--from-json", type=click.Path(exists=True), help="dtol: parse a saved portal dump instead of the API.")
@click.option("--save-json", help="dtol: save the raw portal records (to re-use with --from-json).")
@click.option("--url", default=None, help="dtol: portal API URL.")
def species_cmd(database, output, clade, max_species, species, wgs_tech, primary_only, threads, verbose, max_runs,
                ref_policy, max_records, from_json, save_json, url):
    """Build a sample table of species with an assembly, a Hi-C run and a WGS run, from the Darwin Tree of
    Life portal or from ENA / SRA, optionally restricted to a clade and to a number of species."""
    if database == "dtol":
        return _dtol(output, clade, max_species, species, wgs_tech, primary_only, threads, verbose, ref_policy,
                     max_records, from_json, save_json, url)
    if not clade:
        raise click.UsageError(f"--database {database} needs --clade (e.g. --clade Amoebozoa, or a taxonomy id)")
    from kontiguity.insdc import insdc_table
    from kontiguity.dtol import EmptyTable
    logger = get_logger(os.path.dirname(os.path.abspath(output)), verbose=verbose)
    try:
        df = insdc_table(output, clade, max_species, max_runs, "best" if ref_policy in (None, "annotated") else ref_policy,
                         wgs_tech, list(species), threads, logger)
    except (EmptyTable, RuntimeError) as e:
        raise click.ClickException(str(e))
    click.echo(f"{df.name.nunique()} species, {len(df)} (species, assembly) rows -> {output}")


@cli.command("dtol")
@_species_options
@click.option("--ref-policy", type=click.Choice(["all", "latest", "annotated"]), default="all", show_default=True,
              help="Which assemblies of a species become references.")
@click.option("--max-records", type=int, help="Only fetch the first N portal records (tests).")
@click.option("--from-json", type=click.Path(exists=True), help="Parse a saved portal dump instead of querying the API.")
@click.option("--save-json", help="Save the raw portal records (to re-use with --from-json).")
@click.option("--url", default=None, help="Portal API URL.")
def dtol_cmd(output, clade, max_species, species, wgs_tech, primary_only, threads, verbose, ref_policy, max_records,
             from_json, save_json, url):
    """Build a sample table from the Darwin Tree of Life portal (= kontiguity species --database dtol)."""
    _dtol(output, clade, max_species, species, wgs_tech, primary_only, threads, verbose, ref_policy, max_records,
          from_json, save_json, url)


@cli.command("status")
@click.option("-o", "--outdir", required=True, type=click.Path(exists=True, file_okay=False))
@click.option("-u", "--unit", "units", multiple=True)
def status_cmd(outdir, units):
    """Progress of every unit (done / running / failed / pending; runs aligned) and number of candidates."""
    import pandas as pd
    from kontiguity.pipeline import status_table
    try:
        df = status_table(select_units(load_samples(outdir), list(units)), outdir, load_config(outdir))
    except (FileNotFoundError, ValueError) as e:
        raise click.ClickException(str(e))
    with pd.option_context("display.width", 220, "display.max_rows", 500, "display.max_columns", 30):
        click.echo(df.to_string(index=False))


@cli.command("finalize")
@click.option("-o", "--outdir", required=True, type=click.Path(exists=True, file_okay=False))
@click.option("-s", "--species", "species", multiple=True, help="Only these species (folder names); default all.")
@click.option("--keep-work", is_flag=True, help="Keep <species>/work/ (only export the results and the log).")
@click.option("--force", is_flag=True,
              help="Also export species whose describe step is not done (their work/ is never deleted).")
@click.option("--dry-run", is_flag=True, help="Only list what would be done.")
def finalize_cmd(outdir, species, keep_work, force, dry_run):
    """Keeps the essentials of every finished species, one log per species, and deletes the intermediate
    files. Also converts output trees made by kontiguity < 0.4."""
    from kontiguity.finalize import finalize_species
    from kontiguity.utils.runner import Layout
    from kontiguity.pipeline import use_tmp_dir
    logger = get_logger(outdir)
    cfg = load_config(outdir)
    use_tmp_dir(outdir, cfg)            # files of the species in --tmp-dir are deleted too
    samples = load_samples(outdir)
    todo = [sp for sp in dict.fromkeys(samples.species) if not species or sp in species]
    for sp in todo:
        lays = [Layout(outdir, r) for r in samples[samples.species == sp].to_dict("records")]
        done = all(l.is_done("describe") for l in lays)
        what = ("export + delete work/" if done and not keep_work else "export only") if (done or force) else "skipped (describe not done)"
        click.echo(f"{sp}: {what}" + (" [kontiguity < 0.4 tree, converted]" if lays[0].legacy and (done or force) else ""))
        if dry_run or not (done or force):
            continue
        finalize_species(lays, cfg, logger, keep_work=keep_work, force=force)


@cli.command("centromeres")
@click.option("-m", "--mcool", required=True, type=click.Path(exists=True, dir_okay=False), help="Contact map (.mcool or .cool).")
@click.option("-o", "--output", required=True, help="Output prefix: <prefix>.tsv, <prefix>.bed, <prefix>.png.")
@click.option("-c", "--chroms", type=CSV(), help="Host chromosomes (comma-separated) [every sequence >= --min-length, "
              "organelles excluded by name].")
@click.option("--min-length", type=int, default=100_000, show_default=True, help="Minimal length of a host chromosome.")
@click.option("--resolution", type=int, help="Fine resolution [finest >= coarse / 5].")
@click.option("--min-support", type=float, default=0.5, show_default=True,
              help="Cross-validated support required (share of the other chromosomes).")
@click.option("--max-p", type=float, default=0.01, show_default=True, help="Partner-alignment permutation p-value.")
@click.option("--permutations", type=int, default=200, show_default=True)
@click.option("-n", "--name", default="", help="Species name (figure title).")
@click.option("--formats", type=CSV(), default="png", show_default=True, help="Figure formats.")
def centromeres_cmd(mcool, output, chroms, min_length, resolution, min_support, max_p, permutations, name, formats):
    """Detect the centromeres of the chromosomes of a Hi-C map: positions contacted consistently by every other
    chromosome (Rabl clustering). Writes the table, a BED and a diagnostic figure."""
    import logging
    import re
    import cooler
    from kontiguity import centromeres as cn
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    rs = cn._resolutions(mcool)
    clr = cooler.Cooler(f"{mcool}::/resolutions/{rs[0]}" if rs else mcool)
    sizes = clr.chromsizes
    if chroms:
        missing = [c for c in chroms if c not in sizes.index]
        if missing:
            raise click.BadParameter(f"not in the map: {', '.join(missing)}", param_hint="--chroms")
    else:
        org = re.compile(r"(^chr)?(M|MT|Mito|mito|chrM)$|mitochond|chloroplast|plastid|apicoplast", re.I)
        chroms = [c for c, L in sizes.items() if L >= min_length and not org.search(str(c))]
    os.makedirs(os.path.dirname(os.path.abspath(output)), exist_ok=True)
    t, _, diag = cn.detect(mcool, chroms, resolution, min_support, max_p, permutations,
                           logger=logging.getLogger("kontiguity"), diagnostics=True)
    t.to_csv(f"{output}.tsv", sep="\t", index=False)
    cn.write_bed(t, f"{output}.bed")
    if diag is not None:
        cn.plot(diag, output, species=name, formats=formats)
    click.echo(t.to_string(index=False) if len(t) else "no centromere detected")
    click.echo(f"-> {output}.tsv, {output}.bed" + (f", {output}.{'/'.join(formats)}" if diag is not None else ""))


if __name__ == "__main__":
    cli()
