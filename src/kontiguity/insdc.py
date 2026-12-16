"""Species of a clade from the INSDC archives (ENA, which mirrors the NCBI SRA and DDBJ) -> kontiguity sample
table, with the same columns as 'kontiguity dtol' (dtol.COLUMNS), for clades that the Darwin Tree of Life does
not sample (amoebae, yeasts...).

    1. the clade (a name or an NCBI taxonomy id) -> taxonomy id (ENA taxonomy API);
    2. every Hi-C run of the clade and every assembly of the clade (ENA portal, tax_tree): the species having
       both are the candidates (strains and subspecies are grouped under their species: first two words of
       the name);
    3. candidates in order (an assembly at the chromosome level first, then the most Hi-C bases): their WGS
       runs (tax_tree of the species), until max_species species have an assembly, a Hi-C run and a WGS run.

Per species, at most max_runs Hi-C runs and max_runs WGS runs are kept (a model species has thousands): the
largest ones, WGS runs of the same samples / studies as the Hi-C runs first; and one assembly by default
(ref_policy 'best': the highest assembly level, then the oldest accession, usually the community reference).
"""
import re
import time
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote

import requests

from kontiguity import dtol

TAXONOMY = "https://www.ebi.ac.uk/ena/taxonomy/rest"
RUN_FIELDS = ["run_accession", "tax_id", "scientific_name", "library_strategy", "library_layout",
              "instrument_platform", "study_accession", "sample_accession", "base_count",
              "instrument_model", "library_construction_protocol"]     # last ones optional (dropped if unknown)
ASM_FIELDS = ["accession", "tax_id", "scientific_name", "assembly_level", "version", "assembly_name", "assembly_title"]
LEVEL = {"complete genome": 0, "chromosome": 1, "scaffold": 2, "contig": 3}
WGS_SEARCH_LIMIT = 2000        # WGS runs asked for per species (S. cerevisiae has tens of thousands)


def _json(url, tries=4, timeout=60):
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, timeout=timeout)
            if r.status_code in (400, 404):
                return None
            r.raise_for_status()
            return r.json()
        except (requests.RequestException, ValueError) as e:
            last = e
            time.sleep(2 * (i + 1))
    raise RuntimeError(f"ENA taxonomy request failed ({url}): {last}")


def taxon(clade):
    """A clade given by name or NCBI taxonomy id -> dict(tax_id, name, rank, lineage)."""
    clade = str(clade).strip()
    if clade.isdigit():
        js = _json(f"{TAXONOMY}/tax-id/{clade}")
    else:
        js = _json(f"{TAXONOMY}/scientific-name/{quote(clade)}") or _json(f"{TAXONOMY}/any-name/{quote(clade)}")
    if isinstance(js, list):
        js = js[0] if js else None
    if not js or not js.get("taxId"):
        raise RuntimeError(f"clade '{clade}': unknown to the ENA taxonomy")
    return dict(tax_id=str(js["taxId"]), name=js.get("scientificName", clade), rank=js.get("rank", ""),
                lineage=js.get("lineage", ""))


def species_name(name):
    """'Saccharomyces cerevisiae S288C' -> 'Saccharomyces cerevisiae'; 'Acanthamoeba sp. ATCC 1' unchanged
    (no species epithet: the whole name is the 'species')."""
    w = str(name).split()
    if len(w) >= 2 and not w[1].startswith(("sp.", "cf.", "aff.")) and w[1] != "x":
        return " ".join(w[:2])
    return str(name).strip()


def _num(x):
    try:
        return float(x or 0)
    except ValueError:
        return 0.0


def _pick_runs(runs, n, prefer=()):
    """At most n runs: the ones sharing a sample / study with `prefer` first, then the largest."""
    keys = {k for r in prefer for k in (r.get("sample_accession"), r.get("study_accession")) if k}
    runs = sorted(runs, key=lambda r: (-(bool(keys & {r.get("sample_accession"), r.get("study_accession")})),
                                       -_num(r.get("base_count")), r["run_accession"]))
    return runs[:n] if n else runs


def _pick_assemblies(asms, policy):
    asms = [dict(a, accession=a["accession"] if "." in a["accession"] or not a.get("version")
                 else f"{a['accession']}.{a['version']}") for a in asms if a.get("accession")]
    if policy == "all" or not asms:
        return asms
    lvl = lambda a: LEVEL.get(str(a.get("assembly_level", "")).lower(), 9)
    num = lambda a: int(re.sub(r"\D", "", a["accession"].split(".")[0]) or 0)
    if policy == "latest":
        return [max(asms, key=lambda a: (-lvl(a), num(a)))]
    return [min(asms, key=lambda a: (lvl(a), num(a)))]              # best


def insdc_records(clade, max_species=0, max_runs=4, ref_policy="best", wgs_techs=None, species=None,
                  threads=8, logger=None):
    """Records in the form that dtol.records_to_table reads (organism, tax_id, experiment, assemblies)."""
    say = (lambda m: logger.info(f"[insdc] {m}")) if logger else (lambda m: None)
    t = taxon(clade)
    say(f"clade {t['name']} (taxid {t['tax_id']}, {t['rank'] or 'no rank'})")
    hic = dtol._ena("read_run", t["tax_id"], RUN_FIELDS, strategies=["Hi-C"], tree=True)
    asms = dtol._ena("assembly", t["tax_id"], ASM_FIELDS, tree=True)
    say(f"{len(hic)} Hi-C runs, {len(asms)} assemblies in the clade")
    groups = {}
    for kind, rows in (("hic", hic), ("asm", asms)):
        for r in rows:
            sp = species_name(r.get("scientific_name") or "")
            if sp:
                groups.setdefault(sp, {"hic": [], "asm": []})[kind].append(r)
    pat = re.compile("|".join(species), re.I) if species else None
    cands = [(sp, g) for sp, g in groups.items() if g["hic"] and g["asm"] and not (pat and not pat.search(sp))]
    best_level = lambda g: min(LEVEL.get(str(a.get("assembly_level", "")).lower(), 9) for a in g["asm"])
    cands.sort(key=lambda c: (best_level(c[1]), -sum(_num(r.get("base_count")) for r in c[1]["hic"]), c[0]))
    say(f"{len(cands)} species with a Hi-C run and an assembly; WGS runs searched"
        + (f" until {max_species} species are complete" if max_species else ""))

    def wgs_of(c):
        sp, g = c
        try:
            tx = taxon(sp)["tax_id"]
        except RuntimeError:          # no species-level taxon (e.g. 'Genus sp. X'): the taxa of its records
            tx = "_".join(sorted({str(r.get("tax_id")) for r in g["hic"] + g["asm"] if r.get("tax_id")}))
        runs = dtol._ena("read_run", tx, RUN_FIELDS, strategies=["WGS", "WGA"], tree=True, limit=WGS_SEARCH_LIMIT)
        return sp, tx, runs

    records, errors, k = [], [], 0
    with ThreadPoolExecutor(max_workers=threads) as ex:
        while k < len(cands) and not (max_species and len(records) >= max_species):
            batch = cands[k:k + threads]
            k += len(batch)
            for c, res in zip(batch, ex.map(lambda c: _safe(wgs_of, c), batch)):
                sp, g = c
                if isinstance(res, Exception):
                    errors.append(f"{sp}: {str(res)[:200]}")
                    continue
                _, tx, wgs = res
                if wgs_techs:
                    from kontiguity.samples import infer_tech
                    wgs = [w for w in wgs if infer_tech(w.get("library_construction_protocol", ""),
                                                        " ".join(filter(None, [w.get("instrument_platform"),
                                                                               w.get("instrument_model")])),
                                                        w.get("library_layout", "")) in wgs_techs]
                if not wgs:
                    continue
                h = _pick_runs(g["hic"], max_runs)
                w = _pick_runs(wgs, max_runs, prefer=h)
                records.append(dict(organism=sp, tax_id=tx, experiment=h + w,
                                    assemblies=_pick_assemblies(g["asm"], ref_policy)))
                if max_species and len(records) >= max_species:
                    break
    if errors:
        say(f"{len(errors)} species could not be searched (left out), e.g.: " + " | ".join(errors[:3]))
    say(f"{len(records)} species kept" + (f" (of {len(cands)} candidates; --max-species {max_species})"
                                           if max_species else ""))
    return records


def _safe(f, x):
    try:
        return f(x)
    except Exception as e:   # noqa: BLE001  one species must not stop the others
        return e


def insdc_table(out, clade, max_species=0, max_runs=4, ref_policy="best", wgs_techs=None, species=None,
                threads=8, logger=None):
    import os
    records = insdc_records(clade, max_species, max_runs, ref_policy, wgs_techs, species, threads, logger)
    stats = {}
    # runs and assemblies are already chosen: no other filter here
    df = dtol.records_to_table(records, "all", False, wgs_techs, None, stats)
    if df.empty:
        raise dtol.EmptyTable(f"clade {clade}: no species with an assembly, a Hi-C run and a WGS run in ENA / SRA"
                              + (f" (WGS technologies {','.join(wgs_techs)})" if wgs_techs else "")
                              + (f"\n{out} left unchanged." if os.path.exists(out) else ""))
    sep = "\t" if out.endswith((".tsv", ".txt")) else ","
    df.to_csv(out + ".part", sep=sep, index=False)
    os.replace(out + ".part", out)
    if logger:
        logger.info(f"[insdc] {df.name.nunique()} species / {len(df)} (species, assembly) rows written to {out}")
    return df


def in_clade(tax_ids, clade_tax, threads=8):
    """Which of these taxonomy ids are in the clade (ENA taxonomy lineage) -> set of ids."""
    want = clade_tax["name"].lower()

    def one(tx):
        js = _safe(_json, f"{TAXONOMY}/tax-id/{tx}")
        if not isinstance(js, dict):
            return tx, False
        lineage = [x.strip().lower() for x in str(js.get("lineage", "")).split(";")]
        return tx, str(tx) == clade_tax["tax_id"] or want in lineage or \
            str(js.get("scientificName", "")).lower() == want
    ids = sorted({str(t) for t in tax_ids if str(t).isdigit()})
    with ThreadPoolExecutor(max_workers=threads) as ex:
        return {tx for tx, ok in ex.map(one, ids) if ok}

