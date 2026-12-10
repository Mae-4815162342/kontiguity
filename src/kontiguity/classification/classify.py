"""Step 'classify' (one job per species x reference).

Every candidate sequence is scored alone. Molecules:
  * Hi-C communities (Louvain on the sequence x sequence contact graph, edges weighted by
    contacts / sqrt(total_i x total_j), pairs with >= 5 contacts) group the fragments of one molecule;
    a small community (< community_small bp) without any host chromosome is a 'molecule' (e.g. a plasmid
    split into 3 contigs). With classify.molecules (--molecules), the pooled contacts of every multi-contig
    molecule with >= min_depth trans contacts are scored as one more sequence ('molecule_<community>',
    sequence_type 'molecule');
  * a contig inside a Mb-scale community that shares >= community_frac of its contacts with other
    contigs of that community is a piece of a genome: 'chromosomal fragment' if the community holds
    host chromosomes, 'other genome' otherwise (endosymbiont, contaminant);
  * the classifier (12 multi-scale features -> MLP ensemble) gives p = P(2-micron / Ddp5-like
    'hitchhiker' contact profile);
  * where the excess contacts are: concentrated on one chromosome (piece of that chromosome), or one
    strong peak on nearly every chromosome (centromere-like: centromeric repeats, CEN plasmids);
  * copy number: WGS coverage relative to the host when known, otherwise Hi-C contacts per bp relative
    to the host chromosomes (plasmids are expected in many copies);
  * signal variance: variance of the 50-kb smoothed log2 obs/exp profile (the profile of the figures);
  * localisation (kontiguity.classification.localisation): the organelle(s) of the reference (mitochondrion...)
    are the background. Organelle-like = closer to the organelle than the chromosomes are (independent of the
    self contacts). Without organelle in the map, the old rule is kept: intra-contact share > max_intra;
  * calls:  STRONG_CANDIDATE  p > threshold, amplitude >= min_effect, intra-contact share in
                              [min_intra, max_intra], >= min_copies (or copy number unknown: flagged)
            WEAK_SIGNAL       p > threshold but amplitude < min_effect or copies < min_copies
            QC_FAIL           p > threshold but no intra contacts / organelle-like
            NUCLEAR_UNANCHORED  p <= threshold (profile unlike the 2-micron / Ddp5 training set) but: nuclear
                              (contacts shared between chromosomes and organelle like the chromosomes do),
                              above the organelle background, not anchored on a chromosome (none of the
                              calls below), >= min_copies copies, >= min_depth trans contacts
            CENTROMERE_LIKE   one strong peak on >= centro_peak_frac of the chromosomes holding
                              >= centro_peak_share of the excess contacts
            CHROMOSOMAL_FRAGMENT  cis-anchored, in a community with the host, or signal concentrated
                              on one chromosome (max_chrom_share, max_chrom_oe)
            NOT_EVALUABLE     < min_depth trans contacts
            OTHER             p <= threshold
"""
import json
import os

import networkx as nx
import numpy as np
import pandas as pd

from kontiguity.classification.localisation import Localisation
from kontiguity.classification.features import shape_feats, hand_feats, effect_size, autocorr1, smooth_oe, NAMES
from kontiguity.classification.model import MLPEnsemble
from kontiguity.classification.profiles import Profiles
from kontiguity.utils.runner import StepError


def communities(P, seed=0, min_contacts=5):
    C = P.seq_contacts.tocoo()
    T = np.asarray(P.seq_contacts.sum(1)).ravel()
    keep = (C.row < C.col) & (C.data >= min_contacts)
    G = nx.Graph()
    G.add_nodes_from(range(len(P.names)))
    w = C.data[keep] / np.sqrt(T[C.row[keep]] * T[C.col[keep]])
    G.add_weighted_edges_from(zip(C.row[keep], C.col[keep], w))
    lab = np.empty(len(P.names), int)
    for k, cm in enumerate(nx.community.louvain_communities(G, weight="weight", seed=seed)):
        lab[list(cm)] = k
    return lab


def plot_profile(r, P, title, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rng = np.random.default_rng(0)
    y = smooth_oe(r, P.w, P.hmask)
    nulls = np.stack([smooth_oe(rng.multinomial(int(r.sum()), P.w).astype(float), P.w, P.hmask) for _ in range(20)])
    lo, hi = np.percentile(nulls, [2.5, 97.5], 0)
    fig, ax = plt.subplots(figsize=(13, 2.6))
    x = np.arange(len(y))
    ax.fill_between(x, lo, hi, color="#c9c8c0", lw=0, label="null 95% (same depth)")
    ax.plot(x, y, lw=.7, color="#2a78d6")
    for b in np.where(np.diff(P.chrom))[0]:
        ax.axvline(b, color="#999", lw=.3)
    ax.set_xlim(0, len(y)); ax.set_ylim(-3, 3.5)
    ax.set_ylabel("log2 obs/exp"); ax.set_xlabel("host genome (bins, chromosomes concatenated; 50-kb smoothing)")
    ax.set_title(title, loc="left", fontsize=9); ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)


def add_palindromes(df, lay, cfg, logger):
    """Columns palindromes* (kontiguity.palindromes); a molecule gets the sum over its contigs."""
    from kontiguity import palindromes
    c = cfg["classify"]
    cols = palindromes.COLUMNS
    if not os.path.isfile(lay.genome_fa):
        logger.warning(f"[classify:{lay.unit}] {lay.genome_fa} missing: no palindrome search")
        for col in cols:
            df[col] = np.nan
        return df
    seqs = set(df.id) | {m for x in df.molecule for m in str(x).split(",")}
    res = palindromes.scan(lay.genome_fa, seqs, min_arm=c["palindrome_min_arm"], max_spacer=c["palindrome_max_spacer"])
    vals = []
    for i, t, mol in zip(df.id, df.sequence_type, df.molecule):
        vals.append(palindromes.combine([res.get(m) for m in str(mol).split(",")]) if t == "molecule" else res.get(i, {}))
    for col in cols:
        df[col] = [v.get(col, np.nan) for v in vals]
    obs, exp = pd.to_numeric(df.palindromes, errors="coerce"), pd.to_numeric(df.palindromes_expected, errors="coerce")
    logger.info(f"[classify:{lay.unit}] palindromes: {int((obs > 2 * exp + 2).sum())} sequence(s) with more than "
                f"twice the number expected by chance")
    return df


def classify_unit(lay, cfg, logger):
    c = cfg["classify"]
    if not os.path.isfile(lay.mcool):
        raise StepError(f"{lay.mcool} missing: run 'kontiguity map' first")
    os.makedirs(lay.class_dir, exist_ok=True)
    chroms = pd.read_csv(lay.genome_chroms, sep="\t", keep_default_na=False)
    info = pd.read_csv(lay.contigs_info, sep="\t", keep_default_na=False).set_index("id") if os.path.isfile(lay.contigs_info) else pd.DataFrame()
    host = chroms[chroms.sequence_type.isin(c["host_types"]) & (chroms.length.astype(int) >= c["host_min_len"])].id
    if host.empty:   # untyped reference / assembly without chromosomes (scaffolds): long sequences are the host
        host = chroms[~chroms.sequence_type.isin(["recovered_contig", "organelle"]) &
                      (chroms.length.astype(int) >= c["host_min_len"])].id
        logger.warning(f"[classify:{lay.unit}] no sequence typed chromosome: the {len(host)} sequences >= "
                       f"{c['host_min_len']:,} bp are used as host chromosomes")
    model = MLPEnsemble(c["model"])
    res = c["resolution"] if c["resolution"] else model.resolution
    P = Profiles(lay.mcool, set(host), res)
    logger.info(f"[classify:{lay.unit}] {P.host.sum()} host chromosomes, {len(P.cand_names)} candidate sequences")

    ctype = chroms.set_index("id").sequence_type.to_dict()
    corigin = chroms.set_index("id").origin.to_dict() if "origin" in chroms else {}
    lab = communities(P, seed=c["seed"])
    seq_i = {n: i for i, n in enumerate(P.names)}
    comm_len = pd.Series(P.lengths).groupby(lab).sum()
    comm_host = pd.Series(P.host).groupby(lab).sum()
    CCm = P.seq_contacts
    members = pd.Series(np.arange(len(P.names))).groupby(lab).apply(list).to_dict()   # community -> sequence indices

    organelles = [n for n in P.names if ctype.get(n) == "organelle" and not P.host[seq_i[n]]] \
        if c.get("organelle_background", True) else []
    L = Localisation(CCm, P.names, P.host, organelles, c.get("min_organelle_separation", 0.5))
    ls = L.summary()
    if organelles:
        logger.info(f"[classify:{lay.unit}] organelle background: {', '.join(ls['organelles'])}; level of the "
                    f"chromosomes {ls['chromosome_level']:.2f}, of the organelle {ls['organelle_level']:.2f}, "
                    f"chromosome-organelle separation {ls['separation']:.2f} (log2)")
    else:
        logger.info(f"[classify:{lay.unit}] no organelle sequence in the map: organelle-like = intra-contact share "
                    f"> {c['max_intra']}")

    cand = [n for n in P.cand_names if c["include_reference_scaffolds"] or ctype.get(n) == "recovered_contig"]
    cset = set(cand)
    molecule = {}
    for n in cand:
        k = lab[seq_i[n]]
        small = comm_len[k] < c["community_small"] and comm_host[k] == 0
        molecule[n] = tuple(sorted(P.names[j] for j in members[k] if P.names[j] in cset)) if small else (n,)

    cache, rows = {}, []
    thr = c["threshold"]

    def score(mol):
        """Profile, model score and features of a set of sequences whose contacts are pooled."""
        if mol in cache:
            return cache[mol]
        r = P.counts(list(mol))
        depth = r.sum()
        p = float(model.predict_proba(hand_feats(r, P.w, P.hmask, P.chrom))[0]) if depth >= c["min_depth"] else np.nan
        ii = [seq_i[m] for m in mol]
        if len(mol) > 1:
            sc = P.self_contacts[[P.index[m] for m in mol]].sum() + CCm[ii][:, ii].sum() / 2 - CCm[ii, ii].sum() / 2
        else:
            sc = P.self_contacts[P.index[mol[0]]]
        intra = sc / (sc + depth + 1)
        eff = ac = np.nan
        if p == p and p > thr:
            eff, ac = effect_size(r, P.w, P.hmask, c["n_null"], c["seed"]), autocorr1(r, P.w, P.hmask)
        feats = hand_feats(r, P.w, P.hmask, P.chrom)[0] if depth > 0 else np.full(len(NAMES), np.nan)
        var = float(smooth_oe(r, P.w, P.hmask)[P.hmask].var()) if depth > 0 else np.nan
        locus = ""
        if depth > 0:   # best 25-kb window of the profile (where a missing chromosomal piece belongs)
            k5 = 5
            n5 = len(r) // k5
            b = int(np.argmax(r[:n5 * k5].reshape(n5, k5).sum(1))) * k5
            locus = f"{P.names[P.chrom[b]]}:{int(P.bin_start[b]):,}-{int(P.bin_start[b]) + k5 * res:,}"
        shp = shape_feats(r, P.w, P.hmask, P.chrom) if depth >= c["min_depth"] else {}
        # Hi-C copy number: contacts per bp of the molecule / contacts per bp of the host chromosomes
        mol_len = float(P.lengths[ii].sum())
        hic_contacts = depth + 2 * sc
        cop_hic = hic_contacts / mol_len / P.host_bp_cov if hic_contacts >= c["min_copy_contacts"] else np.nan
        cache[mol] = dict(r=r, depth=int(depth), p=p, intra=intra, eff=eff, ac=ac, feats=feats, locus=locus,
                          shape=shp, cop_hic=cop_hic, var=var, length=int(mol_len), loc=L.measure(mol))
        return cache[mol]

    def make_row(rid, mol, k, big, comm_frac, member_of):
        m = score(mol)
        n = mol[0]
        is_mol = len(mol) > 1
        flags = []
        if m["depth"] < c["min_depth"]: flags.append(f"depth<{c['min_depth']}")
        if m["intra"] < c["min_intra"]: flags.append("no intra contacts")
        loc = m["loc"]
        where = loc["localisation"]
        if where in ("nuclear", "organelle-like"):
            organelle_like = where == "organelle-like"
        else:   # no organelle to compare with, or not resolved: intra-contact share (old rule)
            organelle_like = m["intra"] > c["max_intra"]
        if m["depth"] == 0:
            flags.append("no contact with the host genome (other organism / not nuclear?)")
        elif organelle_like:
            if where == "organelle-like":
                flags.append(f"organelle-like (contacts with the organelle x{2 ** loc['organelle_affinity']:.1f} "
                             f"those of the chromosomes)")
            else:
                flags.append(f"organelle-like (intra>{c['max_intra']:.0%}, "
                             f"{'no organelle in the map' if where == 'no organelle' else 'localisation undetermined'})")
        cis = m["feats"][NAMES.index("max_window_frac")]
        if m["depth"] >= c["min_depth"] and cis == cis and cis >= c["cis_frac"]:
            flags.append(f"cis-anchored: {cis:.0%} of contacts near {m['locus']}")
        organelle = any(ctype.get(x) == "organelle" for x in mol)
        if organelle: flags.append("annotated organelle")
        if m["eff"] == m["eff"] and m["eff"] < c["min_effect"]: flags.append(f"weak amplitude ({m['eff']:.2f})")
        sh = m["shape"]
        one_chrom = bool(sh) and sh["chrom_top_share"] >= c["max_chrom_share"] and \
            sh["chrom_max_oe"] == sh["chrom_max_oe"] and sh["chrom_max_oe"] >= c["max_chrom_oe"]
        centro = bool(sh) and sh["frac_chrom_peaks"] == sh["frac_chrom_peaks"] and \
            sh["frac_chrom_peaks"] >= c["centro_peak_frac"] and sh["chrom_peak_share"] >= c["centro_peak_share"]
        if one_chrom:
            flags.append(f"signal concentrated on {P.names[sh['best_chrom']]} ({sh['chrom_top_share']:.0%} of the excess, "
                         f"x{sh['chrom_max_oe']:.1f} vs the other chromosomes)")
        if centro:
            flags.append(f"centromere-like: one peak on {sh['frac_chrom_peaks']:.0%} of the chromosomes "
                         f"({sh['chrom_peak_share']:.0%} of the excess)")
        # copy number: WGS coverage when known (single contig), otherwise Hi-C coverage
        meta = info.loc[n].to_dict() if (not is_mol and n in info.index) else {}
        try:
            cop_wgs = float(meta.get("relative_copy_number", ""))
        except (TypeError, ValueError):
            cop_wgs = np.nan
        copies, cop_src = (cop_wgs, "wgs") if cop_wgs == cop_wgs else (m["cop_hic"], "hic") if m["cop_hic"] == m["cop_hic"] \
            else (np.nan, "")
        low_copy = copies == copies and copies < c["min_copies"]
        if big and comm_frac >= c["community_frac"]:
            call = "CHROMOSOMAL_FRAGMENT" if comm_host[k] > 0 else "OTHER_GENOME"
        elif m["depth"] >= c["min_depth"] and cis == cis and cis >= c["cis_frac"]:
            call = "CHROMOSOMAL_FRAGMENT"
        elif m["p"] != m["p"]:
            call = "NOT_EVALUABLE"
        elif one_chrom:
            call = "CHROMOSOMAL_FRAGMENT"
        elif centro:
            call = "CENTROMERE_LIKE"
        elif m["p"] <= thr:
            call = "OTHER"
            above = loc["bg_excess_rel"] == loc["bg_excess_rel"] and loc["bg_excess_rel"] >= c.get("min_bg_excess_rel", 0.25)
            if c.get("nuclear_unanchored", True) and where == "nuclear" and above and not organelle \
                    and m["intra"] >= c["min_intra"] and copies == copies and copies >= c["min_copies"]:
                call = "NUCLEAR_UNANCHORED"
                flags.append(f"nuclear, not anchored on a chromosome, {copies:.0f} copies, profile unlike the "
                             f"2-micron / Ddp5 (model score {m['p']:.3f})")
        else:
            qc_ok = c["min_intra"] <= m["intra"] and not organelle_like and not organelle
            call = ("STRONG_CANDIDATE" if m["eff"] >= c["min_effect"] else "WEAK_SIGNAL") if qc_ok else "QC_FAIL"
            if call == "STRONG_CANDIDATE" and low_copy:
                call = "WEAK_SIGNAL"
            if low_copy:
                flags.append(f"low copy number ({copies:.1f} from {'WGS' if cop_src == 'wgs' else 'Hi-C'} coverage, "
                             f"< {c['min_copies']:g})")
            elif copies != copies:
                flags.append("copy number unknown")
        return dict(
            id=rid, call=call, p_hitchhiker=round(m["p"], 4) if m["p"] == m["p"] else np.nan,
            origin="" if is_mol else (meta.get("source") or corigin.get(n, "")),
            sequence_type="molecule" if is_mol else ctype.get(n, ""), length=m["length"],
            gc=meta.get("gc", ""), coverage=meta.get("coverage", ""), coverage_type=meta.get("coverage_type", ""),
            relative_copy_number=meta.get("relative_copy_number", ""),
            copies_hic=round(m["cop_hic"], 2) if m["cop_hic"] == m["cop_hic"] else np.nan,
            estimated_copies=round(copies, 2) if copies == copies else np.nan, copies_source=cop_src,
            signal_variance=round(m["var"], 4) if m["var"] == m["var"] else np.nan,
            chrom_top_share=round(sh["chrom_top_share"], 3) if sh else np.nan,
            chrom_max_oe=round(sh["chrom_max_oe"], 3) if sh and sh["chrom_max_oe"] == sh["chrom_max_oe"] else np.nan,
            chrom_peak_share=round(sh["chrom_peak_share"], 3) if sh else np.nan,
            frac_chrom_peaks=round(sh["frac_chrom_peaks"], 3) if sh and sh["frac_chrom_peaks"] == sh["frac_chrom_peaks"] else np.nan,
            circular=meta.get("circular", ""),
            circular_evidence=meta.get("circular_evidence", ""), ref_cov_fraction=meta.get("ref_cov_fraction", ""),
            ref_best_hit=meta.get("ref_best_hit", ""), original_name=meta.get("original_name", ""),
            hic_trans_contacts=m["depth"], molecule=",".join(member_of), molecule_n_contigs=len(member_of),
            intra_fraction=round(m["intra"], 4),
            localisation=where,
            **{k: (round(float(loc[k]), 3) if loc[k] == loc[k] else np.nan) for k in
               ("level_chromosomes", "bg_excess", "bg_excess_rel", "organelle_affinity", "organelle_affinity_lo",
                "organelle_affinity_hi", "organelle_contacts")},
            effect_size=round(m["eff"], 3) if m["eff"] == m["eff"] else np.nan,
            autocorr1=round(m["ac"], 3) if m["ac"] == m["ac"] else np.nan,
            community=int(k), community_bp=int(comm_len[k]), community_has_host=bool(comm_host[k] > 0),
            community_contact_share=round(float(comm_frac), 3), best_host_window=m["locus"], flags="; ".join(flags),
            **{f"f_{a}": round(float(b), 4) for a, b in zip(NAMES, m["feats"])})

    for n in cand:
        i = seq_i[n]
        k = lab[i]
        big = not (comm_len[k] < c["community_small"] and comm_host[k] == 0)
        others = [j for j in members[k] if j != i and not P.host[j]] if big else []
        comm_frac = CCm[i, others].sum() / (CCm[i].sum() - CCm[i, i] + 1) if big and others else 0.0
        rows.append(make_row(n, (n,), k, big, comm_frac, molecule[n]))
    if c.get("molecules", False):
        n_mol = 0
        for mol in sorted({m for m in molecule.values() if len(m) > 1}):
            if score(mol)["depth"] < c["min_depth"]:
                continue
            k = lab[seq_i[mol[0]]]
            rows.append(make_row(f"molecule_{k}", mol, k, False, 0.0, mol))
            n_mol += 1
        logger.info(f"[classify:{lay.unit}] {n_mol} assembled molecule(s) (several contigs, >= {c['min_depth']} "
                    f"trans contacts together) scored as one sequence")

    order = {"STRONG_CANDIDATE": 0, "WEAK_SIGNAL": 1, "NUCLEAR_UNANCHORED": 1.5, "QC_FAIL": 2, "CENTROMERE_LIKE": 2.5, "OTHER": 3, "CHROMOSOMAL_FRAGMENT": 4,
             "OTHER_GENOME": 5, "NOT_EVALUABLE": 6}
    df = pd.DataFrame(rows)
    if len(df) and c.get("palindromes", True):
        df = add_palindromes(df, lay, cfg, logger)
    if len(df):
        df = df.sort_values(["call", "p_hitchhiker"], key=lambda s: s.map(order) if s.name == "call" else -s.fillna(-1))
    df.to_csv(lay.report, sep="\t", index=False)

    # one JSON file per contig, profile plots
    if c["contig_files"] and len(df):
        d = os.path.join(lay.class_dir, "contigs")
        os.makedirs(d, exist_ok=True)
        for rec in df.to_dict("records"):
            rec = {k: (None if isinstance(v, float) and v != v else v) for k, v in rec.items()}
            rec.update(unit=lay.unit, species=lay.row["name"], reference=lay.row["ref"], resolution=res,
                       model=model.spec.get("name"))
            with open(os.path.join(d, f"{rec['id']}.json"), "w") as fh:
                json.dump(rec, fh, indent=1, default=str)
    if c["plots"] != "none" and len(df):
        d = os.path.join(lay.class_dir, "plots")
        os.makedirs(d, exist_ok=True)
        sel = df if c["plots"] == "all" else df[df.call.isin(["STRONG_CANDIDATE", "WEAK_SIGNAL", "NUCLEAR_UNANCHORED", "QC_FAIL"])]
        for rec in sel.to_dict("records"):
            mol = tuple(rec["molecule"].split(",")) if rec["sequence_type"] == "molecule" else (rec["id"],)
            if cache[mol]["depth"] == 0:
                continue
            plot_profile(cache[mol]["r"], P, f"{lay.row['name']} | {rec['id']} | {rec['call']} | p={rec['p_hitchhiker']} "
                         f"| {cache[mol]['depth']} contacts", os.path.join(d, f"{rec['id']}.png"))
    summary = df.call.value_counts().to_dict() if len(df) else {}
    with open(os.path.join(lay.class_dir, "summary.json"), "w") as fh:
        json.dump(dict(unit=lay.unit, n_candidates=len(df), calls=summary, localisation={k: (None if v != v else v)
                       if not isinstance(v, list) else v for k, v in ls.items()},
                       strong=df[df.call == "STRONG_CANDIDATE"].id.tolist() if len(df) else []), fh, indent=1)
    logger.info(f"[classify:{lay.unit}] {summary}")
    return summary
