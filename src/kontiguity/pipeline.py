"""Execution of the steps, grouped in jobs.

kontiguity runs no scheduler of its own. 'kontiguity run' runs every job of every unit in turn on this
machine; on a cluster, an external job manager (the Snakemake workflow written by 'kontiguity workflow',
or any other, from the job list of 'kontiguity plan') runs 'kontiguity job <name>' for each job.
Every step leaves a marker, so a job (or a whole run) started again resumes where it stopped.
"""
import os
import traceback

import pandas as pd

from kontiguity import download, reads
from kontiguity.settings import STEPS, PER_RUN, JOBS, JOB_ORDER, job_resources
from kontiguity.utils.runner import Layout, StepError, set_tmp_dir


# ------------------------------------------------------------------ steps
def _call(step, lay, cfg, logger, run_row=None, part=None, force=False):
    if step == "prepare":
        from kontiguity.reference import load_reference
        from kontiguity.retrieve import prepare_wgs
        load_reference(lay, cfg, logger)
        return prepare_wgs(lay, cfg, logger)
    if step == "align_wgs":
        from kontiguity.retrieve import align_wgs
        return align_wgs(lay, run_row, part, cfg, logger, force)
    if step == "assemble":
        from kontiguity.retrieve import retrieve_assemble
        return retrieve_assemble(lay, cfg, logger)
    if step == "filter":
        from kontiguity.filter import filter_contigs
        return filter_contigs(lay, cfg, logger)
    if step == "index":
        from kontiguity.hicmap import hic_index
        return hic_index(lay, cfg, logger)
    if step == "align_hic":
        from kontiguity.hicmap import align_hic
        return align_hic(lay, run_row, part, cfg, logger, force)
    if step == "map":
        from kontiguity.hicmap import build_map
        return build_map(lay, cfg, logger)
    if step == "classify":
        from kontiguity.classification.classify import classify_unit
        return classify_unit(lay, cfg, logger)
    if step == "describe":
        from kontiguity.describe_step import describe_unit
        return describe_unit(lay, cfg, logger)
    raise ValueError(step)


def run_targets(step, lay, cfg):
    """(run, part) of a per-run step: every part of the Hi-C runs; every part of the WGS runs to align."""
    kind = PER_RUN[step]
    runs = reads.runs_of(lay, kind)
    if kind == "wgs":
        runs = [r for r in runs if reads.needs_alignment(r, cfg)]
    return [(r, k) for r in runs for k in range(reads.parts(r))]


def marker_name(step, run_row=None, part=None):
    return step if run_row is None else f"{step}.{reads.tag(run_row, part)}"


def run_step(step, lay, cfg, logger, force=False, run_row=None, part=None):
    """One step (or one run part of a per-run step) with its marker."""
    name = marker_name(step, run_row, part)
    if lay.is_done(name) and not force:
        return None
    lay.task = reads.tag(run_row, part) if run_row is not None else None
    if step in ("map", "classify", "describe") and not lay.legacy:
        from kontiguity.finalize import restore_inputs
        restore_inputs(lay, logger)        # work/ deleted by a previous finalize
    lay.mark(name, "running")
    try:
        if step == "prepare":           # several align-wgs jobs of a unit may start together
            from kontiguity.finalize import _Lock
            with _Lock(os.path.join(lay.unit_meta, ".prepare.lock"), stale=6 * 3600):
                out = _call(step, lay, cfg, logger)
        else:
            out = _call(step, lay, cfg, logger, run_row, part, force)
    except Exception:
        lay.mark(name, "failed")
        raise
    finally:
        lay.task = None
    lay.mark(name, "done", dict(result=str(out)))
    if run_row is not None:             # the step is done when all its run parts are
        if all(lay.is_done(marker_name(step, r, k)) for r, k in run_targets(step, lay, cfg)):
            lay.mark(step, "done")
        return out
    logger.info(f"[{step}:{lay.unit}] done")
    cleanup(step, lay, cfg, logger)
    if step == "describe":
        from kontiguity.finalize import maybe_finalize
        maybe_finalize(lay, cfg, logger)
    if step == "classify" and not lay.legacy:
        from kontiguity.finalize import after_reclassify
        after_reclassify(lay, cfg, logger)
    return out


def run_job(job, lay, cfg, logger, force=False, run_id=None, part=None, steps=None):
    """The steps of one job of a unit (per-run jobs: one run, one part, or all of them)."""
    spec = JOBS[job]
    for step in spec["steps"]:
        if steps is not None and step not in steps:
            continue
        if step in PER_RUN:
            todo = run_targets(step, lay, cfg)
            if run_id is not None:
                todo = [(r, k) for r, k in todo if r["run"] == run_id and (part is None or k == part)]
                if not todo:
                    raise StepError(f"{lay.unit}: no {step} target for run {run_id}" +
                                    (f" part {part}" if part is not None else "") +
                                    " (unknown run, or a WGS run covered by Logan)")
            for r, k in todo:
                run_step(step, lay, cfg, logger, force, r, k)
            if not todo:                # nothing to align (Logan covers every WGS run)
                lay.mark(step, "done", dict(result="nothing to align"))
        else:
            run_step(step, lay, cfg, logger, force)


# ------------------------------------------------------------------ user intermediate files
# --contigs replaces 'assemble' (and the WGS alignments), --genome everything up to 'index' (the new
# reference), --mcool everything up to 'map' (the contact map).
USER_SKIPS = {"contigs": ["align_wgs", "assemble"], "genome": ["prepare", "align_wgs", "assemble", "filter"],
              "mcool": ["prepare", "align_wgs", "assemble", "filter", "index", "align_hic", "map"]}


def apply_user_inputs(lay, cfg, user_inputs):
    """Copies user-provided intermediate files where the steps expect them and marks the steps they
    replace as done. Returns the skipped steps."""
    import shutil
    skipped = []
    if user_inputs.get("contigs"):
        from kontiguity.fasta import read_fasta, write_record, gc
        os.makedirs(lay.retrieve_dir, exist_ok=True)
        rows = []
        with open(lay.raw_contigs, "w") as out:
            for i, (h, s) in enumerate(read_fasta(user_inputs["contigs"])):
                cid = f"user_{i}"
                write_record(out, cid, s)
                rows.append(dict(id=cid, source="user", original_name=h.split()[0], length=len(s), gc=round(gc(s), 4),
                                 coverage=float("nan"), coverage_type="", circular="unknown", circular_evidence=""))
        pd.DataFrame(rows).to_csv(lay.raw_info, sep="\t", index=False)
        skipped = USER_SKIPS["contigs"]
    if user_inputs.get("genome"):
        os.makedirs(lay.contigs_dir, exist_ok=True)
        shutil.copy(user_inputs["genome"], lay.genome_fa)
        _types_table(lay.genome_fa, lay.genome_chroms, user_inputs.get("chroms"), cfg)
        skipped = USER_SKIPS["genome"]
    if user_inputs.get("mcool"):
        os.makedirs(lay.hic_dir, exist_ok=True)
        if os.path.lexists(lay.mcool):
            os.remove(lay.mcool)
        os.symlink(os.path.abspath(user_inputs["mcool"]), lay.mcool)
        if not os.path.isfile(lay.genome_chroms) or user_inputs.get("chroms"):
            _types_table(lay.mcool, lay.genome_chroms, user_inputs.get("chroms"), cfg)
        if user_inputs.get("mcool_fasta"):      # sequences of the .mcool: palindromes, GC
            os.makedirs(lay.contigs_dir, exist_ok=True)
            shutil.copy(user_inputs["mcool_fasta"], lay.genome_fa)
        skipped = USER_SKIPS["mcool"]
    for st in skipped:
        lay.mark(st, "done", dict(result="replaced by a user file"))
    return skipped


def _types_table(source, out, chroms, cfg):
    """Sequence-type table of a user genome/mcool: from --chroms, otherwise sequences >= host_min_len are
    chromosomes and the others are candidate contigs."""
    if source.endswith((".mcool", ".cool")):
        import h5py
        with h5py.File(source, "r") as f:
            g = f["resolutions"][sorted(f["resolutions"], key=int)[0]] if "resolutions" in f else f
            names = [x.decode() for x in g["chroms/name"][:]]
            lens = [int(x) for x in g["chroms/length"][:]]
    else:
        from kontiguity.fasta import lengths
        ln = lengths(source)
        names, lens = list(ln), list(ln.values())
    t = pd.DataFrame(dict(id=names, length=lens))
    user = {}
    if chroms:
        from kontiguity.reference import read_chroms_table
        user = read_chroms_table(chroms)
    big = cfg["classify"]["host_min_len"]
    t["sequence_type"] = [user[n][0] if n in user else ("chromosome" if l >= big and not chroms else "recovered_contig")
                          for n, l in zip(t.id, t.length)]
    t["sequence_name"] = [user[n][1] if n in user else n for n in t.id]
    t["origin"] = ["reference" if n in user or l >= big else "user" for n, l in zip(t.id, t.length)]
    t["description"] = ""
    os.makedirs(os.path.dirname(out), exist_ok=True)
    t.to_csv(out, sep="\t", index=False)


# ------------------------------------------------------------------ temporary files
def _rm(path):
    import shutil
    from kontiguity.utils.runner import remove_quietly
    if os.path.islink(path) or os.path.isfile(path):
        remove_quietly(path)
    elif os.path.isdir(path):
        shutil.rmtree(path, ignore_errors=True)


def _du(paths):
    tot = 0
    for p in paths:
        if os.path.isfile(p) and not os.path.islink(p):
            tot += os.path.getsize(p)
        for root, _, files in os.walk(p):
            for f in files:
                fp = os.path.join(root, f)
                if not os.path.islink(fp):
                    try:
                        tot += os.path.getsize(fp)
                    except OSError:
                        pass
    return tot


def cleanup(step, lay, cfg, logger):
    """--no-tmp: deletes the bulky files of a unit as soon as no later step needs them.

    assemble -> read bins, indexes, assemblies; Logan contigs of the species once every reference of the
                species is assembled
    map      -> Hi-C pairs
    describe -> the .mcool (last user of the contact map), unless map.keep_mcool (default)
    A step re-run later (--force) streams the reads again."""
    if step in ("map", "describe") and cfg["map"].get("keep_mcool", True):
        keep_mcool(lay, logger)
    from kontiguity.samples import load_samples
    try:
        all_units = load_samples(lay.outdir)
        sibs = [Layout(lay.outdir, r) for r in all_units[all_units.species == lay.species].to_dict("records")]
    except Exception:   # noqa: BLE001 - no samples.tsv (unit tests): this unit only
        sibs = [lay]
    # downloaded reads: deleted (whatever --no-tmp) once every reference of the species is past them
    if step in ("assemble", "map") and not (cfg.get("keep_tmp") or cfg.get("download", {}).get("keep")):
        if all(s.is_done(step) or s.unit == lay.unit for s in sibs):
            try:
                ids = [x["run"] for x in reads.runs_of(lay, "wgs" if step == "assemble" else "hic")]
            except StepError:
                ids = []
            download.remove(lay, ids, logger)
    if not cfg.get("no_tmp"):
        return
    gone = []
    if step == "assemble":
        gone += [lay.retrieve_work] if lay.tmp else [lay.bins_dir] + [
            os.path.join(lay.retrieve_work, f) for f in os.listdir(lay.retrieve_work)
            if f.startswith("assembly_") or f.endswith((".mmi", ".sri"))] if os.path.isdir(lay.retrieve_work) else []
        if all(s.is_done("assemble") or s.unit == lay.unit for s in sibs):
            gone += [lay.logan_dir]
    elif step == "map":
        gone += [lay.pairs_dir, os.path.join(lay.hic_work, "tmp")]
    elif step == "describe" and not cfg["map"].get("keep_mcool", True):
        if os.path.islink(lay.mcool) and os.path.realpath(lay.mcool) == os.path.realpath(lay.mcool_store):
            gone += [lay.mcool_store, lay.mcool]
        elif not os.path.islink(lay.mcool):   # a link to a user-provided map is never followed
            gone += [lay.mcool]
    gone = [g for g in gone if os.path.lexists(g)]
    if not gone:
        return
    size = _du(gone)
    for g in gone:
        _rm(g)
        if lay.tmp:   # empty parent folders of the temporary space
            d = os.path.dirname(g)
            while d.startswith(lay.tmp + os.sep):
                try:
                    os.rmdir(d)
                except OSError:
                    break
                d = os.path.dirname(d)
    human = f"{size / 1e9:.1f} GB" if size >= 1e8 else f"{size / 1e6:.1f} MB"
    logger.info(f"[{step}:{lay.unit}] --no-tmp: deleted {human} ({', '.join(gone)})")


def keep_mcool(lay, logger):
    """Moves a contact map stored in the temporary space (--tmp-dir of kontiguity < 0.3.2, or keep_mcool
    turned on afterwards) into <unit>/hic/ of the results, in place of its link. Links to a map given by
    the user (--mcool) are left untouched."""
    import shutil
    if not os.path.islink(lay.mcool) or not lay.tmp:
        return
    target = os.path.realpath(lay.mcool)
    if not target.startswith(os.path.realpath(lay.tmp) + os.sep) or not os.path.isfile(target):
        return
    tmp = lay.mcool + ".moving"
    shutil.move(target, tmp)
    os.remove(lay.mcool)
    os.replace(tmp, lay.mcool)
    logger.info(f"[{lay.unit}] contact map moved to {lay.mcool}")


def use_tmp_dir(outdir, cfg):
    """Registers --tmp-dir for this process; tools that honour TMPDIR (sort, cooler...) write there too."""
    root = set_tmp_dir(outdir, cfg.get("tmp_dir"))
    if root:
        os.makedirs(os.path.join(root, "TMPDIR"), exist_ok=True)
        os.environ["TMPDIR"] = os.path.join(root, "TMPDIR")
    return root


# ------------------------------------------------------------------ local execution
def run_local(samples, outdir, cfg, logger, first="prepare", last="describe", force=False, user_inputs=None):
    """Every job of every unit, in turn, limited to the steps first..last. -> failed units."""
    steps = STEPS[STEPS.index(first): STEPS.index(last) + 1]
    cfg["_steps_run"] = steps          # e.g. classify followed by describe in this command (see after_reclassify)
    use_tmp_dir(outdir, cfg)
    failed = []
    for r in samples.to_dict("records"):
        lay = Layout(outdir, r)
        try:
            todo = list(steps)
            if user_inputs:
                skipped = apply_user_inputs(lay, cfg, user_inputs)
                todo = [s for s in todo if s not in skipped]
            for job in JOB_ORDER:
                if any(s in todo for s in JOBS[job]["steps"]):
                    run_job(job, lay, cfg, logger, force, steps=todo)
        except Exception as e:   # noqa: BLE001 - one failing unit must not stop the others
            msg = str(e) if isinstance(e, StepError) else traceback.format_exc()
            logger.error(f"[{lay.unit}] FAILED: {msg}")
            failed.append(lay.unit)
    return failed


# ------------------------------------------------------------------ job list for a job manager
def unit_key(unit):
    """Unit name usable in file names and job names ('Species_name/REF' -> 'Species_name__REF')."""
    return unit.replace("/", "__")


def plan_jobs(samples, outdir, cfg):
    """Every job of the units, with its dependencies and resources (one row per job). The WGS runs covered by
    Logan get no job; a run larger than reads.max_gb_per_job gets one job per part."""
    rows = []
    for r in samples.to_dict("records"):
        lay = Layout(outdir, r)
        u, uk = r["unit"], unit_key(r["unit"])
        wgs = [(x, k) for x in reads.runs_of(lay, "wgs") if reads.needs_alignment(x, cfg) for k in range(reads.parts(x))]
        hic = [(x, k) for x in reads.runs_of(lay, "hic") for k in range(reads.parts(x))]

        def add(job, run_row=None, part=None, after=()):
            jid = f"{job}.{uk}" + (f".{reads.tag(run_row, part)}" if run_row is not None else "")
            res = job_resources(cfg, job)
            rows.append(dict(job_id=jid, job=job, unit=u, species=r["species"],
                             run=run_row["run"] if run_row is not None else "",
                             part="" if run_row is None else str(part), after=",".join(after),
                             threads=res["threads"], mem_gb=res["mem_gb"], hours=res["hours"]))
            return jid

        w = [add("align-wgs", x, k) for x, k in wgs]
        c = add("contigs", after=w)
        h = [add("align-hic", x, k, after=[c]) for x, k in hic]
        add("analyse", after=h or [c])
    return pd.DataFrame(rows, columns=["job_id", "job", "unit", "species", "run", "part", "after", "threads",
                                       "mem_gb", "hours"])


# ------------------------------------------------------------------ status
def _step_state(lay, step, cfg):
    if lay.is_stale(step) and os.path.isfile(lay.marker(step)):
        return "stale (redo)"
    if lay.is_done(step):
        return "done"
    if step in PER_RUN:
        try:
            tg = run_targets(step, lay, cfg)
        except StepError:
            return "pending"
        if not tg:
            return "pending"
        names = [marker_name(step, r, k) for r, k in tg]
        done = sum(lay.is_done(n) for n in names)
        failed = sum(os.path.isfile(lay.marker(n, "failed")) for n in names)
        running = sum(os.path.isfile(lay.marker(n, "running")) for n in names)
        if done or failed or running:
            return f"{done}/{len(names)}" + (f" ({failed} failed)" if failed else "") + \
                (f" ({running} running)" if running else "")
        return "pending"
    for st in ("failed", "running"):
        if os.path.isfile(lay.marker(step, st)):
            return st
    return "pending"


def status_table(samples, outdir, cfg):
    rows = []
    for r in samples.to_dict("records"):
        lay = Layout(outdir, r)
        d = dict(unit=r["unit"])
        for step in STEPS:
            d[step] = _step_state(lay, step, cfg)
        rep_path = lay.report if os.path.isfile(lay.report) else lay.res("classification.tsv")
        if os.path.isfile(rep_path):
            rep = pd.read_csv(rep_path, sep="\t", low_memory=False)
            d["strong_candidates"] = int((rep.call == "STRONG_CANDIDATE").sum())
            d["weak_signal"] = int((rep.call == "WEAK_SIGNAL").sum())
            d["nuclear_unanchored"] = int((rep.call == "NUCLEAR_UNANCHORED").sum())
        d["finalized"] = "yes" if os.path.isfile(os.path.join(lay.meta_dir, "finalize.done")) else ""
        rows.append(d)
    return pd.DataFrame(rows)
