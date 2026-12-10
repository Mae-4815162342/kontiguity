"""Step 'describe' (one job per species x reference): descriptive outputs of the recovered contigs.

* describe/recovered_contigs.tsv  every recovered contig: origin, length, GC, circularity, coverage,
                                  Hi-C contacts and classification call (from the report);
* describe/known_hits.tsv         (--known FASTA) which recovered contigs / reference sequences match
                                  known sequences (e.g. the 2-micron plasmid), with coverage, identity
                                  and the classification of the matching contigs;
* describe/centromeres.tsv|.bed|.png  centromeres of the host chromosomes detected from the Hi-C map
                                  (kontiguity.centromeres) and the diagnostic figure of the detection;
* describe/plots/                 one figure per contig / assembled molecule (contact map, mini matrix,
                                  trans-contact profiles of the contig, of a piece of chromosome and of the
                                  mitochondrion, call, score, palindromes...; kontiguity.describe_plots), best
                                  candidates first (<rank>_<contig>...), index.tsv, mini matrix of all of them.
"""
import json
import os

import h5py
import numpy as np
import pandas as pd

from kontiguity.filter import read_paf, covered_fraction
from kontiguity.utils.runner import run, require, StepError


def _recovered_table(lay):
    info = pd.read_csv(lay.contigs_info, sep="\t", keep_default_na=False) if os.path.isfile(lay.contigs_info) else pd.DataFrame()
    if os.path.isfile(lay.report):
        rep = pd.read_csv(lay.report, sep="\t", keep_default_na=False)
        cols = ["id", "call", "p_hitchhiker", "hic_trans_contacts", "molecule", "intra_fraction", "effect_size",
                "best_host_window", "flags"]
        rep = rep[[c for c in cols if c in rep.columns]]
        info = info.merge(rep, on="id", how="left") if len(info) else rep
    return info


def known_hits(lay, known, cfg, logger, out):
    """minimap2 of known sequences against the new reference (reference + recovered contigs)."""
    require("minimap2")
    paf = os.path.join(os.path.dirname(out), "known_vs_genome.paf")
    run(f"minimap2 -t {cfg['threads']} -x asm20 --secondary=yes -N 50 {lay.genome_fa} {known} > {paf}",
        lay.log("describe"), logger)
    p = read_paf(paf)
    rows = []
    if len(p):
        types = pd.read_csv(lay.genome_chroms, sep="\t", keep_default_na=False).set_index("id").sequence_type.to_dict()
        rep = pd.read_csv(lay.report, sep="\t", keep_default_na=False).set_index("id") if os.path.isfile(lay.report) else None
        for (q, t), g in p.groupby(["q", "t"]):
            ok = g[g.identity >= 0.8]
            if ok.empty:
                continue
            rows.append(dict(
                known=q, known_length=int(g.qlen.iloc[0]), hit=t, hit_type=types.get(t, ""), hit_length=int(g.tlen.iloc[0]),
                known_covered=round(covered_fraction(list(zip(ok.qs, ok.qe)), int(g.qlen.iloc[0])), 3),
                hit_covered=round(covered_fraction(list(zip(ok.ts, ok.te)), int(g.tlen.iloc[0])), 3),
                identity=round(float((ok.match.sum()) / max(ok.block.sum(), 1)), 4),
                call=rep.at[t, "call"] if rep is not None and t in rep.index else "",
                p_hitchhiker=rep.at[t, "p_hitchhiker"] if rep is not None and t in rep.index else ""))
    df = pd.DataFrame(rows, columns=["known", "known_length", "hit", "hit_type", "hit_length", "known_covered",
                                     "hit_covered", "identity", "call", "p_hitchhiker"])
    df = df.sort_values(["known", "known_covered"], ascending=[True, False])
    df.to_csv(out, sep="\t", index=False)
    # summary per known sequence: is it in the recovered contigs?
    for k in sorted(set(p.q)) if len(p) else []:
        d = df[(df.known == k) & (df.hit_type == "recovered_contig")]
        logger.info(f"[describe:{lay.unit}] known '{k}': " + (
            "NOT found among the recovered contigs" if d.empty else
            f"found in {len(d)} recovered contig(s) ({', '.join(d.hit)}), up to {d.known_covered.max():.0%} of its length "
            f"in one contig"))
    return df


def describe_unit(lay, cfg, logger):
    c = cfg["describe"]
    d = lay.describe_dir
    os.makedirs(d, exist_ok=True)
    if not os.path.isfile(lay.genome_chroms):
        raise StepError(f"{lay.genome_chroms} missing: run 'kontiguity filter' (or map --genome) first")

    rec = _recovered_table(lay)
    rec.to_csv(os.path.join(d, "recovered_contigs.tsv"), sep="\t", index=False)
    logger.info(f"[describe:{lay.unit}] {len(rec)} recovered contigs listed in describe/recovered_contigs.tsv")

    if c.get("known"):
        if not os.path.isfile(lay.genome_fa):
            raise StepError(f"--known needs {lay.genome_fa}")
        known_hits(lay, c["known"], cfg, logger, os.path.join(d, "known_hits.tsv"))

    if not c.get("plots", True) or not os.path.isfile(lay.mcool):
        if not os.path.isfile(lay.mcool):
            logger.warning(f"[describe:{lay.unit}] no contact map: descriptive figures skipped")
        return len(rec)

    # every sequence scored by the classifier (recovered contigs and reference scaffolds), with its call,
    # model score, effect size, flags, circularity, GC...
    cand = pd.read_csv(lay.report, sep="\t", keep_default_na=False) if os.path.isfile(lay.report) else rec
    sel = select_contigs(lay, cand, c, d, logger)
    if not sel:
        logger.info(f"[describe:{lay.unit}] no contig to draw")
        return len(rec)
    types = pd.read_csv(lay.genome_chroms, sep="\t", keep_default_na=False)
    host_min = cfg["classify"]["host_min_len"]
    with h5py.File(lay.mcool, "r") as f:
        g = f["resolutions"][sorted(f["resolutions"], key=int)[0]] if "resolutions" in f else f
        in_map = dict(zip([x.decode() for x in g["chroms/name"][:]], g["chroms/length"][:]))
    chroms = [i for i, t in zip(types.id, types.sequence_type) if t in cfg["classify"]["host_types"]
              and in_map.get(i, 0) >= host_min]
    if not chroms:   # assembly without chromosomes (scaffolds): long sequences are the host, as in classify
        chroms = [i for i, t in zip(types.id, types.sequence_type) if t not in ("recovered_contig", "organelle")
                  and in_map.get(i, 0) >= host_min]
        logger.warning(f"[describe:{lay.unit}] no sequence typed chromosome: the {len(chroms)} sequences >= "
                       f"{host_min:,} bp are used as host chromosomes")
    orgs = [i for i, t in zip(types.id, types.sequence_type) if t == "organelle" and i in in_map]
    mito = next((o for o in orgs if "mito" in o.lower() or o in ("chrM", "MT", "M")), orgs[0] if orgs else "")
    mito = next((i for i, t, n in zip(types.id, types.sequence_type, types.sequence_name)
                 if t == "organelle" and "mito" in str(n).lower() and i in in_map), mito)
    infos = {r["id"]: r for r in cand.to_dict("records")} if len(cand) else {}
    # copies of the mitochondrion (same Hi-C estimate as the contigs) and Hi-C read totals, for the info box
    mrow = infos.get(mito, {})
    mcop = next((mrow.get(k) for k in ("copies_hic", "estimated_copies") if _num(mrow.get(k)) is not None), None)
    hs = next((json.load(open(p)) for p in (os.path.join(lay.hic_dir, "hic_stats.json"),
                                             os.path.join(lay.unit_meta, "hic_stats.json")) if os.path.isfile(p)), {})
    for r in infos.values():
        r["mito_copies"] = _num(mcop)
        r["hic_read_pairs"] = _num(hs.get("read_pairs")) or None
    members = {r["id"]: str(r["molecule"]).split(",") for r in infos.values()
               if r.get("sequence_type") == "molecule" and str(r.get("molecule", ""))}
    from kontiguity.describe_plots import describe_plots
    plots = os.path.join(d, "plots")
    if os.path.isdir(plots):
        import shutil
        shutil.rmtree(plots)
    gcg = _genome_gc(lay.genome_fa, set(chroms))
    cen = None
    if c.get("centromeres", True):
        from kontiguity import centromeres
        try:
            cen = centromeres.get(os.path.join(d, "centromeres.tsv"), lay.mcool, chroms, c, logger,
                                  figure=os.path.join(d, "centromeres"), species=lay.row["name"])
        except Exception as e:   # noqa: BLE001
            logger.warning(f"[describe:{lay.unit}] centromere detection failed ({e}): no centromere pileup")
    for i, binning in enumerate(c["binnings"]):   # one figure per contig and resolution
        res = describe_plots(lay.mcool, int(binning), chroms, mito, sel, infos, plots, lay.row["name"],
                             formats=list(c["formats"]), mini=c.get("mini", True) and i == 0, genome_gc=gcg,
                             logger=logger, members=members, centromeres=cen,
                             self_map_res=c.get("self_map_resolution") or None,
                             cen_window=int(c.get("centromere_window", 200_000)))
        if i == 0:
            idx, skipped = res
    logger.info(f"[describe:{lay.unit}] figures of {len(idx)} contig(s) in describe/plots/ (index.tsv: rank, call, "
                f"score)" + (f"; {len(skipped)} without contact with the chromosomes" if skipped else ""))
    return len(rec)


CALL_ORDER = {"STRONG_CANDIDATE": 0, "WEAK_SIGNAL": 1, "NUCLEAR_UNANCHORED": 1.5, "QC_FAIL": 2, "CENTROMERE_LIKE": 3, "OTHER": 4,
              "CHROMOSOMAL_FRAGMENT": 5, "OTHER_GENOME": 6, "NOT_EVALUABLE": 7}


def _num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


def select_contigs(lay, rec, c, d, logger):
    """Contigs to draw, best first: known matches, then by call (strong > weak > QC fail > other...) and
    model score.  Modes: candidates (every contig scored by the classifier, whatever its call), strong
    (STRONG_CANDIDATE / WEAK_SIGNAL only), all (every non-chromosome sequence of the map)."""
    mode = {"recovered": "candidates"}.get(c["contigs"], c["contigs"])
    sel = []
    if len(rec) and "call" in rec:
        r = rec.copy()
        r["_hic"] = pd.to_numeric(r.get("hic_trans_contacts", 0), errors="coerce").fillna(0)
        r["_p"] = pd.to_numeric(r.get("p_hitchhiker", np.nan), errors="coerce").fillna(-1)
        r["_o"] = r.call.map(CALL_ORDER).fillna(9)
        r = r[r.call.astype(str) != ""]
        if mode == "strong":
            r = r[r.call.isin(["STRONG_CANDIDATE", "WEAK_SIGNAL", "NUCLEAR_UNANCHORED"])]
        r = r.sort_values(["_o", "_p", "_hic"], ascending=[True, False, False])
        sel = list(r.id)
    if mode == "all":
        types = pd.read_csv(lay.genome_chroms, sep="\t", keep_default_na=False)
        sel += [i for i, t in zip(types.id, types.sequence_type) if t != "chromosome" and i not in sel]
    if c.get("known") and os.path.isfile(os.path.join(d, "known_hits.tsv")):
        kh = pd.read_csv(os.path.join(d, "known_hits.tsv"), sep="\t")
        sel = list(dict.fromkeys(list(kh[kh.hit_type != "chromosome"].hit) + sel))   # known matches first
    n = int(c["max_contigs"])
    if n and len(sel) > n:
        logger.info(f"[describe:{lay.unit}] {len(sel)} contigs to draw, the first {n} are drawn (--describe-max)")
        sel = sel[:n]
    return sel


def _genome_gc(fasta, chroms):
    """GC content of the host chromosomes (for the comparison shown on the figures)."""
    if not os.path.isfile(fasta):
        return np.nan
    gcn = tot = 0
    keep = False
    with open(fasta, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                keep = line[1:].split()[0].decode() in chroms
                continue
            if keep:
                u = line.strip().upper()
                gcn += u.count(b"G") + u.count(b"C")
                tot += len(u) - u.count(b"N")
    return gcn / tot if tot else np.nan
