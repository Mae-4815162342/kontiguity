"""Final step of a species: keep the essentials, write one log, delete the intermediate files.

Run automatically at the end of 'describe' once every reference of the species is described
(finalize.enabled, default on), or by hand with 'kontiguity finalize' (also converts the output trees of
kontiguity < 0.4). For each species:

  <species>/<species>.log                    every log of the species (steps, run alignments), in order
  <species>/<P>.reference.fa                 reference used
  <species>/<P>.contigs.fa / .contigs.tsv    recovered contigs and their characteristics (+ <P>.known_hits.tsv)
  <species>/<P>.mcool                        Hi-C map (unless map.keep_mcool is off)
  <species>/<P>.classification.tsv           classification of every candidate, with the describe figure
  <species>/figures/profiles/*.png           trans-contact profiles of the candidates (classify)
  <species>/figures/describe/*.png           describe figures
  <species>/.kontiguity/                     step markers and small tables (needed to resume / re-run)

and, unless finalize.keep_work (--keep-work), <species>/work/ and the species' files in --tmp-dir are deleted
(re-running a step later streams again the reads it needs; classify/describe re-use the files above).
<outdir>/species_summary.tsv and <outdir>/strong_candidates.tsv gather all finalized species.
"""
import datetime
import glob
import json
import os
import re
import shutil
import time

import pandas as pd

from kontiguity.settings import STEPS
from kontiguity.utils.runner import Layout, atomic_write

SMALL_META = [("ref_chroms", "chromosomes.tsv"), ("genome_chroms", "genome_chromosomes.tsv")]
REPORT_COLS = ["call", "p_hitchhiker", "hic_trans_contacts", "molecule", "intra_fraction", "effect_size",
               "best_host_window", "flags"]


def _natural(path):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", os.path.basename(path))]


def _place(src, dst, move):
    """Moves (rename when possible) or copies src to dst, atomically."""
    if not src or not os.path.exists(src):
        return False
    src = os.path.realpath(src)
    if os.path.abspath(src) == os.path.abspath(dst):
        return True
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    tmp = dst + ".part"
    if os.path.lexists(tmp):
        (shutil.rmtree if os.path.isdir(tmp) and not os.path.islink(tmp) else os.remove)(tmp)
    if move:
        shutil.move(src, tmp)
    elif os.path.isdir(src):          # a copy, not a hard link: a step re-run later must not alter the results
        shutil.copytree(src, tmp)
    else:
        shutil.copy2(src, tmp)
    if os.path.isdir(dst) and not os.path.islink(dst):
        shutil.rmtree(dst)
    os.replace(tmp, dst)
    return True


class _Lock:
    def __init__(self, path, stale=1800):
        self.path, self.stale = path, stale

    def __enter__(self):
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        t0 = time.time()
        while True:
            try:
                os.mkdir(self.path)
                return self
            except FileExistsError:
                try:
                    if time.time() - os.path.getmtime(self.path) > self.stale:
                        os.rmdir(self.path)
                        continue
                except FileNotFoundError:
                    continue
                if time.time() - t0 > 3600:
                    raise TimeoutError(f"lock {self.path} held for more than an hour")
                time.sleep(2)

    def __exit__(self, *a):
        try:
            os.rmdir(self.path)
        except FileNotFoundError:
            pass


# ------------------------------------------------------------------ conversion of kontiguity < 0.4 trees
def migrate_legacy(lays, logger):
    """<species>/{reads,logan,logs,<ref>}/ -> <species>/work/..., .status markers -> <species>/.kontiguity/"""
    lay0 = lays[0]
    if not lay0.legacy:
        return lays
    sp = lay0.species_dir
    os.makedirs(os.path.join(sp, "work"), exist_ok=True)
    # markers first (they decide which steps are done)
    old = os.path.join(sp, ".status")
    new_lays = []
    moves = [(old, os.path.join(lay0.meta_dir, "status"))]
    for l in lays:
        moves.append((os.path.join(sp, l.ref_slug, ".status"), os.path.join(l.meta_dir, l.ref_slug, "status")))
    for a, b in moves:
        if os.path.isdir(a):
            os.makedirs(os.path.dirname(b), exist_ok=True)
            if os.path.isdir(b):
                for f in os.listdir(a):
                    os.replace(os.path.join(a, f), os.path.join(b, f))
                shutil.rmtree(a)
            else:
                os.replace(a, b)
    for name in ["reads", "logan", "logs"] + [l.ref_slug for l in lays]:
        a = os.path.join(sp, name)
        if os.path.lexists(a):
            os.replace(a, os.path.join(sp, "work", name))
    for l in lays:
        new_lays.append(Layout(l.outdir, l.row))
    logger.info(f"[finalize:{lay0.species}] output tree of kontiguity < 0.4 converted (work/, .kontiguity/)")
    return new_lays


# ------------------------------------------------------------------ export
def export_unit(lay, cfg, logger, move):
    """Copies (or moves, when work/ is deleted afterwards) the essentials of a unit into <species>/."""
    kept = []
    if _place(lay.ref_fa, lay.res("reference.fa"), move):
        kept.append("reference.fa")
    if _place(lay.contigs_fa, lay.res("contigs.fa"), move):
        kept.append("contigs.fa")
    # characteristics of the recovered contigs (describe's table adds the call to contigs_info.tsv)
    rec = os.path.join(lay.describe_dir, "recovered_contigs.tsv")
    if _place(rec if os.path.isfile(rec) else lay.contigs_info, lay.res("contigs.tsv"), move):
        kept.append("contigs.tsv")
    if _place(os.path.join(lay.describe_dir, "known_hits.tsv"), lay.res("known_hits.tsv"), move):
        kept.append("known_hits.tsv")
    for name in ["centromeres.tsv", "centromeres.bed"] + [f"centromeres.{x}" for x in ("png", "pdf", "svg")]:
        if _place(os.path.join(lay.describe_dir, name), lay.res(name), move):
            kept.append(name)
    store = os.path.realpath(lay.mcool) if os.path.lexists(lay.mcool) else lay.mcool_store
    # only a map made by kontiguity is moved; a map given by the user (--mcool) is copied
    # (kontiguity writes a real file at lay.mcool, or, with --tmp-dir, a link to its store in the temporary
    # space; any other link is a user's map and must never be moved)
    if not os.path.islink(lay.mcool):
        ours = True
    else:
        ours = os.path.abspath(lay.mcool_store) != os.path.abspath(lay.mcool) and \
            not os.path.islink(lay.mcool_store) and os.path.realpath(lay.mcool) == os.path.abspath(lay.mcool_store)
    if cfg["map"].get("keep_mcool", True) and os.path.isfile(store):
        if _place(store, lay.res("mcool"), move and ours):
            kept.append("mcool")
    # figures
    old_links = {}
    old_tab = lay.res("classification.tsv")
    if os.path.isfile(old_tab):
        try:
            t = pd.read_csv(old_tab, sep="\t", keep_default_na=False, low_memory=False, usecols=lambda c: c in ("id", "describe_figure"))
            if "describe_figure" in t:
                old_links = dict(zip(t.id, t.describe_figure))
        except Exception:   # noqa: BLE001
            pass
    for src, sub in ((os.path.join(lay.class_dir, "plots"), "profiles"), (os.path.join(lay.describe_dir, "plots"), "describe")):
        if not os.path.isdir(src):
            continue            # step not run again since the last export: its figures are kept
        files = [f for f in glob.glob(os.path.join(src, "*")) if os.path.isfile(f) and not f.endswith(".tsv")]
        d = os.path.join(lay.fig_dir, sub)
        if os.path.isdir(d):    # figures of a previous run (other contigs / ranks): replaced, not mixed
            for f in glob.glob(os.path.join(d, "*")):
                if os.path.isfile(f):
                    os.remove(f)
        if files:
            os.makedirs(d, exist_ok=True)
            for f in files:
                _place(f, os.path.join(d, os.path.basename(f)), move)
            kept.append(f"figures/{sub} ({len(files)})")
    # classification table (+ describe figure of each contig)
    if os.path.isfile(lay.report):
        rep = pd.read_csv(lay.report, sep="\t", keep_default_na=False)
        idx = os.path.join(lay.describe_dir, "plots", "index.tsv")
        if os.path.isfile(idx):
            ix = pd.read_csv(idx, sep="\t", keep_default_na=False)
            rel = os.path.relpath(os.path.join(lay.fig_dir, "describe"), lay.species_dir)
            fig = {c: os.path.join(rel, os.path.basename(str(f))) for c, f in zip(ix.contig, ix.figure) if str(f)}
            rep["describe_figure"] = rep.id.map(fig).fillna("")
        elif old_links:         # describe not run again: links to the figures already in figures/describe
            have = os.path.join(lay.species_dir)
            rep["describe_figure"] = [old_links.get(i, "") if old_links.get(i, "") and
                                      os.path.isfile(os.path.join(have, old_links.get(i, ""))) else "" for i in rep.id]
        prof = os.path.join(lay.fig_dir, "profiles")
        if os.path.isdir(prof):
            rel = os.path.relpath(prof, lay.species_dir)
            have = {os.path.splitext(f)[0] for f in os.listdir(prof)}
            rep["profile_figure"] = [os.path.join(rel, f"{i}.png") if i in have else "" for i in rep.id]
        rep.insert(0, "species", lay.row.get("name", lay.species))
        rep.insert(1, "reference", lay.row.get("ref", ""))
        atomic_write(lay.res("classification.tsv"), rep.to_csv(sep="\t", index=False))
        kept.append("classification.tsv")
    # small bookkeeping files needed to re-run classify / describe without work/
    os.makedirs(lay.unit_meta, exist_ok=True)
    for attr, name in SMALL_META:
        p = getattr(lay, attr)
        if os.path.isfile(p):
            shutil.copy2(p, os.path.join(lay.unit_meta, name))
    for p, name in ((os.path.join(lay.class_dir, "summary.json"), "classification_summary.json"),
                    (os.path.join(lay.retrieve_dir, "stats.json"), "retrieve_stats.json"),
                    (os.path.join(lay.hic_dir, "hic_stats.json"), "hic_stats.json")):
        if os.path.isfile(p):
            shutil.copy2(p, os.path.join(lay.unit_meta, name))
    logger.info(f"[finalize:{lay.unit}] kept: {', '.join(kept) or 'nothing (no result yet)'}")
    return kept


def restore_inputs(lay, logger):
    """After finalize deleted work/: rebuilds from the kept files what classify / describe read."""
    done = []
    os.makedirs(lay.contigs_dir, exist_ok=True)
    if not os.path.isfile(lay.genome_fa) and os.path.isfile(lay.res("reference.fa")):
        with open(lay.genome_fa + ".part", "w") as out:
            for p in (lay.res("reference.fa"), lay.res("contigs.fa")):
                if os.path.isfile(p):
                    with open(p) as fh:
                        shutil.copyfileobj(fh, out)
        os.replace(lay.genome_fa + ".part", lay.genome_fa)
        done.append("genome.fa")
    for attr, name in SMALL_META:
        p, kept = getattr(lay, attr), os.path.join(lay.unit_meta, name)
        if not os.path.isfile(p) and os.path.isfile(kept):
            os.makedirs(os.path.dirname(p), exist_ok=True)
            shutil.copy2(kept, p)
            done.append(name)
    for p, kept in ((lay.contigs_fa, lay.res("contigs.fa")), (lay.ref_fa, lay.res("reference.fa")),
                    (os.path.join(lay.describe_dir, "centromeres.tsv"), lay.res("centromeres.tsv")),
                    (os.path.join(lay.describe_dir, "centromeres.bed"), lay.res("centromeres.bed"))):
        if not os.path.isfile(p) and os.path.isfile(kept):
            os.makedirs(os.path.dirname(p), exist_ok=True)
            shutil.copy2(kept, p)
            done.append(os.path.basename(p))
    if not os.path.isfile(lay.contigs_info) and os.path.isfile(lay.res("contigs.tsv")):
        t = pd.read_csv(lay.res("contigs.tsv"), sep="\t", keep_default_na=False)
        t = t.drop(columns=[c for c in REPORT_COLS if c in t.columns])    # columns added by describe
        atomic_write(lay.contigs_info, t.to_csv(sep="\t", index=False))
        done.append("contigs_info.tsv")
    if not os.path.isfile(lay.report) and os.path.isfile(lay.res("classification.tsv")):
        t = pd.read_csv(lay.res("classification.tsv"), sep="\t", keep_default_na=False, low_memory=False)
        t = t.drop(columns=[c for c in ("species", "reference", "describe_figure", "profile_figure") if c in t.columns])
        os.makedirs(lay.class_dir, exist_ok=True)
        atomic_write(lay.report, t.to_csv(sep="\t", index=False))
        done.append("contigs_report.tsv")
    if not os.path.lexists(lay.mcool) and os.path.isfile(lay.res("mcool")):
        os.makedirs(lay.hic_dir, exist_ok=True)
        os.symlink(lay.res("mcool"), lay.mcool)
        done.append("mcool (link)")
    if done:
        logger.info(f"[{lay.unit}] work files rebuilt from the results: {', '.join(done)}")


# ------------------------------------------------------------------ logs
def write_species_log(lays, logger):
    """Appends every step log of the species to <species>/<species>.log (the job manager keeps its own logs,
    e.g. <outdir>/workflow/logs/ for the Snakemake workflow)."""
    from kontiguity import __version__
    lay0 = lays[0]
    parts = [(f"{lay0.species} (kontiguity < 0.6)", sorted(glob.glob(os.path.join(lay0.work_species, "logs", "*.log")), key=_natural))]
    for l in lays:
        logs = glob.glob(os.path.join(l.unit_dir, "logs", "*.log"))
        order = {s: i for i, s in enumerate(STEPS)}
        logs.sort(key=lambda p: (order.get(os.path.basename(p).split(".")[0], 99), _natural(p)))
        parts.append((f"{l.ref_slug}", logs))
    n = 0
    with open(lay0.species_log, "a") as out:
        out.write(f"\n{'#' * 100}\n# kontiguity {__version__} | {lay0.species} | finalized "
                  f"{datetime.datetime.now().isoformat(timespec='seconds')}\n{'#' * 100}\n")
        # messages of kontiguity about this species (from the run log shared by all species)
        main = os.path.join(lay0.outdir, "logs", "kontiguity.log")
        if os.path.isfile(main):
            tag = re.compile(r"[\[ :/]" + re.escape(lay0.species) + r"[\]/ :]")
            out.write(f"\n===== kontiguity messages about {lay0.species} | logs/kontiguity.log =====\n")
            with open(main, errors="replace") as fh:
                out.writelines(line for line in fh if tag.search(line))
        for title, files in parts:
            for f in files:
                out.write(f"\n===== {title} | {os.path.relpath(f, lay0.outdir)} =====\n")
                with open(f, errors="replace") as fh:
                    shutil.copyfileobj(fh, out)
                n += 1
    return [], n


# ------------------------------------------------------------------ species
def _prune_markers(lays):
    """Keeps only the markers of whole steps (<step>.done), not those of the run parts."""
    dirs = {lays[0].status_dir("load")} | {l.status_dir("retrieve") for l in lays}
    for d in dirs:
        for f in glob.glob(os.path.join(d, "*")):
            b = os.path.basename(f)
            if b.split(".")[0] in STEPS and b.count(".") > 1:
                os.remove(f)


def finalize_species(lays, cfg, logger, keep_work=None, force=False, stale_ok=False):
    """Exports the results of the species, writes its log and (unless keep_work) deletes work/."""
    keep_work = cfg.get("finalize", {}).get("keep_work", False) if keep_work is None else keep_work
    lay0 = lays[0]
    with _Lock(os.path.join(lay0.species_dir, ".kontiguity.lock")):
        lays = migrate_legacy(lays, logger)
        lay0 = lays[0]
        os.makedirs(lay0.meta_dir, exist_ok=True)
        complete = all(l.is_done("describe") or (stale_ok and os.path.isfile(l.marker("describe"))) for l in lays)
        if not complete and not force:
            logger.info(f"[finalize:{lay0.species}] describe not done for every reference: nothing deleted")
        delete = complete and not keep_work
        kept = {}
        for l in lays:
            kept[l.ref_slug] = export_unit(l, cfg, logger, move=delete)
        to_rm, n = write_species_log(lays, logger)
        if delete:
            from kontiguity.pipeline import _du, _rm
            gone = [lay0.work_species] + ([lay0.species_tmp] if lay0.tmp else []) + to_rm
            gone = [g for g in gone if os.path.lexists(g)]
            size = _du(gone)
            for g in gone:
                _rm(g)
            _prune_markers(lays)
            logger.info(f"[finalize:{lay0.species}] work files deleted ({size / 1e9:.1f} GB, {len(gone)} path(s)); "
                        f"{n} log file(s) gathered in {lay0.species_log}")
        else:
            logger.info(f"[finalize:{lay0.species}] {n} log file(s) appended to {lay0.species_log}; work/ kept")
        atomic_write(os.path.join(lay0.meta_dir, "finalize.done"),
                     json.dumps(dict(time=datetime.datetime.now().isoformat(timespec="seconds"), kept=kept,
                                     work_deleted=delete), indent=1))
    update_summaries(lay0.outdir, logger)
    return kept


def after_reclassify(lay, cfg, logger):
    """classify was run again on a unit whose describe was done: the figures are out of date (describe is
    marked stale and will be redone by 'describe' / 'run' even without --force). If the species had been
    finalized and describe does not follow in this command, the results are exported again right away (new
    classification table and profiles; describe figures of the previous classification kept until describe
    is run) and work/ is deleted again, so that the results folder never lags behind."""
    if not os.path.isfile(lay.marker("describe")):
        return
    lay.mark_stale("describe", "classify run again")
    logger.warning(f"[classify:{lay.unit}] classification redone: the describe figures are out of date, run "
                   f"'kontiguity describe' (done automatically by 'run')")
    if "describe" in cfg.get("_steps_run", ()):
        return
    if not cfg.get("finalize", {}).get("enabled", True):
        return
    if not os.path.isfile(os.path.join(lay.meta_dir, "finalize.done")):
        return
    from kontiguity.samples import load_samples
    try:
        s = load_samples(lay.outdir)
        lays = [Layout(lay.outdir, r) for r in s[s.species == lay.species].to_dict("records")]
    except Exception:   # noqa: BLE001
        lays = [lay]
    finalize_species(lays, cfg, logger, stale_ok=True)


def maybe_finalize(lay, cfg, logger):
    """Called at the end of 'describe': finalizes the species once all its references are described."""
    if not cfg.get("finalize", {}).get("enabled", True):
        return
    from kontiguity.samples import load_samples
    try:
        s = load_samples(lay.outdir)
        lays = [Layout(lay.outdir, r) for r in s[s.species == lay.species].to_dict("records")]
    except Exception:
        lays = [lay]
    if not all(l.is_done("describe") for l in lays):
        return
    fin = os.path.join(lay.meta_dir, "finalize.done")
    if os.path.isfile(fin) and all(os.path.getmtime(fin) >= os.path.getmtime(l.marker("describe")) for l in lays):
        return          # already finalized after the last describe (two references finishing together)
    finalize_species(lays, cfg, logger)


def update_summaries(outdir, logger):
    """<outdir>/species_summary.tsv (one row per species and reference) and strong_candidates.tsv."""
    with _Lock(os.path.join(outdir, ".summary.lock")):
        rows, strong = [], []
        for f in sorted(glob.glob(os.path.join(outdir, "*", "*.classification.tsv"))):
            try:
                t = pd.read_csv(f, sep="\t", keep_default_na=False, low_memory=False)
            except Exception:
                continue
            sp = os.path.basename(os.path.dirname(f))
            calls = t.call.value_counts().to_dict() if "call" in t else {}
            rows.append(dict(species=t.species.iloc[0] if len(t) and "species" in t else sp, folder=sp,
                             reference=t.reference.iloc[0] if len(t) and "reference" in t else "",
                             table=os.path.relpath(f, outdir), candidates=len(t),
                             **{c: calls.get(c, 0) for c in ("STRONG_CANDIDATE", "WEAK_SIGNAL", "NUCLEAR_UNANCHORED", "CENTROMERE_LIKE",
                                                              "CHROMOSOMAL_FRAGMENT", "OTHER_GENOME", "QC_FAIL",
                                                              "OTHER", "NOT_EVALUABLE")},
                             molecules=int((t.get("sequence_type", pd.Series(dtype=str)) == "molecule").sum())))
            if "call" in t:
                st = t[t.call == "STRONG_CANDIDATE"].copy()
                if len(st):
                    st.insert(0, "folder", sp)
                    strong.append(st)
        atomic_write(os.path.join(outdir, "species_summary.tsv"), pd.DataFrame(rows).to_csv(sep="\t", index=False))
        atomic_write(os.path.join(outdir, "strong_candidates.tsv"),
                     (pd.concat(strong) if strong else pd.DataFrame()).to_csv(sep="\t", index=False))
