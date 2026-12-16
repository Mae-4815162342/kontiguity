"""Darwin Tree of Life data portal -> kontiguity sample table.

Keeps the species that have at least one assembly, one Hi-C run and one WGS run, and writes one row per
(species, assembly) with the DToL headers:
    name, ref, assembly_name, wgs, layout_WGS, protocol_WGS, platform_WGS, project_id_WGS,
    hic, layout_Hi-C, protocol_Hi-C, project_id_Hi-C, tax_id
Several runs are ';'-separated in one cell (the same table can be passed to every command with --table).
"""
import json
import re
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

from kontiguity.samples import infer_tech

COLUMNS = ["name", "ref", "assembly_name", "wgs", "layout_WGS", "protocol_WGS", "platform_WGS", "project_id_WGS",
           "hic", "layout_Hi-C", "protocol_Hi-C", "project_id_Hi-C", "tax_id"]


def _get(url, params, timeout=60, tries=4):
    last = None
    for _ in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            r.raise_for_status()
            return r.json()
        except (requests.RequestException, ValueError) as e:
            last = e
    raise RuntimeError(f"DToL API request failed ({url}, {params}): {last}")


class EmptyTable(RuntimeError):
    pass


def fetch_all(url, page=100, threads=8, max_records=None, logger=None):
    first = _get(url, dict(limit=1, offset=0, sort="currentStatus:asc", current_class="kingdom"))
    count = first.get("count", 0) if isinstance(first, dict) else 0
    if not count:
        raise EmptyTable(f"the DToL portal returned no record ({url}): response {json.dumps(first)[:600]}")
    if max_records:
        count = min(count, max_records)
    offsets = list(range(0, count, page))
    if logger:
        logger.info(f"[dtol] {first.get('count', 0)} records on the portal, fetching {count}")
    with ThreadPoolExecutor(max_workers=threads) as ex:
        pages = list(ex.map(lambda o: _get(url, dict(limit=page, offset=o, sort="currentStatus:asc",
                                                     current_class="kingdom")).get("results", []), offsets))
    return [r for p in pages for r in p][:count]


ENA_SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search"
RUN_FIELDS = ["run_accession", "library_strategy", "library_layout", "library_construction_protocol",
              "instrument_platform", "instrument_model", "study_accession"]
ASM_FIELDS = ["accession", "version", "assembly_name", "assembly_title", "assembly_level"]
WITH_ASSEMBLY = re.compile(r"assembl|annotation", re.I)


def _has(src, key):
    return bool(_entries(src.get(key)))


def _find_doc(js, depth=0):
    """The record holding experiments/assemblies in a portal detail response (any nesting)."""
    if depth > 6:
        return None
    if isinstance(js, dict):
        if _entries(js.get("experiment")) or _entries(js.get("assemblies")):
            return js
        for k in ("_source", "results", "hits", "data", "record"):
            if k in js:
                d = _find_doc(js[k], depth + 1)
                if d:
                    return d
    if isinstance(js, list):
        for v in js:
            d = _find_doc(v, depth + 1)
            if d:
                return d
    return None


def _tax_ids(tax):
    """'876063_3126489' (several taxa, e.g. hybrids) -> ['876063', '3126489']."""
    return [t for t in re.split(r"[^0-9]+", _txt(tax)) if t]


# the only read runs used (see _strategy): asked for these only, so that a species with hundreds of thousands
# of runs (Arabidopsis thaliana: 285,620, mostly RNA-Seq) does not get an answer cut by ENA
RUN_STRATEGIES = ("WGS", "WGA", "Hi-C")


def _ena(result, tax_id, fields, tries=4, strategies=None, tree=False, limit=0):
    """ENA portal search by taxon (or several taxa), restricted to some library strategies when given; fields
    that ENA does not know are dropped one by one, transient errors (5xx, 429, timeouts) are retried. An answer
    cut by the server (not JSON) is asked again, then strategy by strategy (ENA takes no offset: no pages).
    Raises RuntimeError on failure."""
    import time
    ids = _tax_ids(tax_id)
    if not ids:
        return []
    taxa = " OR ".join(f"tax_{'tree' if tree else 'eq'}({t})" for t in ids)   # tree: the taxon and below
    fields = list(fields)
    state = {"attempt": 0, "cuts": 0}

    def query(strats):
        if not strats:
            return taxa
        return f"({taxa}) AND (" + " OR ".join(f'library_strategy="{x}"' for x in strats) + ")"

    def search(q):
        """The records of one query; None when its answer stays cut."""
        nonlocal fields
        cuts = 0
        while fields:
            try:
                r = requests.get(ENA_SEARCH, params=dict(result=result, query=q, fields=",".join(fields),
                                                          format="json", limit=limit), timeout=300)
            except requests.RequestException as e:
                why = e
            else:
                if r.status_code == 204 or not r.text.strip():
                    return []
                if r.status_code == 400 and len(fields) > 1 and "field" in r.text.lower():
                    fields = fields[:-1]              # unknown field: retry without the last optional one
                    continue
                if r.status_code == 200:
                    try:
                        return r.json()
                    except ValueError:                # answer cut by the server
                        cuts += 1
                        if cuts >= 2:
                            return None
                        why = f"answer cut ({len(r.text):,} characters)"
                elif r.status_code >= 500 or r.status_code == 429:
                    why = f"HTTP {r.status_code}"
                else:
                    raise RuntimeError(f"ENA search failed ({result}, {q}): HTTP {r.status_code} {r.text[:200]}")
            state["attempt"] += 1
            if state["attempt"] >= tries:
                raise RuntimeError(f"ENA search failed ({result}, {q}): {why}")
            time.sleep(2 * state["attempt"])
        return []

    got = search(query(strategies))
    if got is not None:
        return got
    if strategies and len(strategies) > 1:             # one strategy at a time
        out = []
        for x in strategies:
            part = search(query([x]))
            if part is None:
                break
            out += part
        else:
            return out
    raise RuntimeError(f"ENA search failed ({result}, {query(strategies)}): the answer is cut by ENA every time "
                       f"(too many records)")


_PORTAL_DETAIL = {"ok": 0, "failed": 0}


def _detail(url, src, name):
    """Experiments and assemblies of one species: portal detail endpoint, else ENA (by taxon)."""
    from urllib.parse import quote
    doc = None
    # the portal detail page is no longer tried once it has failed 20 times without any success
    if _PORTAL_DETAIL["ok"] or _PORTAL_DETAIL["failed"] < 20:
        try:
            doc = _find_doc(_get(f"{url.rstrip('/')}/{quote(name)}", {}, tries=1, timeout=30))
        except Exception:   # noqa: BLE001
            doc = None
        _PORTAL_DETAIL["ok" if doc else "failed"] += 1
    if doc:
        return _entries(doc.get("experiment")), _entries(doc.get("assemblies")), "portal"
    tax = _txt(src.get("tax_id") or src.get("taxId"))
    if not tax:
        return [], [], "none"
    runs = _ena("read_run", tax, RUN_FIELDS, strategies=RUN_STRATEGIES)
    asms = _ena("assembly", tax, ASM_FIELDS)
    for a in asms:   # accession with its version, as in the portal
        if a.get("accession") and "." not in a["accession"] and a.get("version"):
            a["accession"] = f"{a['accession']}.{a['version']}"
        a.setdefault("assembly_name", a.get("assembly_title", ""))
    return runs, asms, "ena"


def enrich(records, url, threads=8, logger=None):
    """The portal list no longer carries the experiments and assemblies (empty lists since late 2026):
    they are fetched per species (portal detail, else ENA) for the species whose status says that an
    assembly exists. Records are completed in place."""
    todo = []
    for rec in records:
        src = rec.get("_source", rec)
        if _has(src, "experiment") and _has(src, "assemblies"):
            continue
        status = " ".join(_txt(src.get(k)) for k in ("currentStatus", "assemblies_status"))
        if WITH_ASSEMBLY.search(status):
            todo.append(rec)
    if not todo:
        return {}
    if logger:
        logger.info(f"[dtol] runs and assemblies missing from the portal list: fetched for {len(todo)} species "
                    f"(status with an assembly) from the portal detail pages, else ENA")
    origin = {}

    def one(rec):
        src = rec.get("_source", rec)
        name = _txt(rec.get("_id") or src.get("organism"))
        try:
            runs, asms, how = _detail(url, src, name)
        except Exception as e:   # noqa: BLE001  one species must not stop the others
            return name, "error: " + str(e)[:300]
        if runs:
            src["experiment"] = runs
        if asms:
            src["assemblies"] = asms
        return name, how
    done, errors = 0, []
    with ThreadPoolExecutor(max_workers=threads) as ex:
        for name, how in ex.map(one, todo):
            origin[how.split(":")[0]] = origin.get(how.split(":")[0], 0) + 1
            if how.startswith("error"):
                errors.append(f"{name}: {how[7:]}")
            done += 1
            if logger and done % 500 == 0:
                logger.info(f"[dtol] {done}/{len(todo)} species completed ({origin})")
    if logger:
        logger.info(f"[dtol] details fetched: {origin}")
        if errors:
            logger.warning(f"[dtol] {len(errors)} species could not be completed (left out), e.g.: "
                           + " | ".join(errors[:3]))
    return origin


def _txt(x):
    return "" if x is None else str(x).strip()


def _first(d, *keys):
    """First non-empty field among alternative names (the portal schema has changed over time)."""
    for k in keys:
        v = d.get(k)
        if v not in (None, "", [], {}):
            return v
    return None


def _entries(x):
    """List of dict entries from a field that may be a list of dicts, a dict of dicts (indexed by run or
    position), a single dict, or a JSON string of one of these."""
    if isinstance(x, str):
        try:
            x = json.loads(x)
        except ValueError:
            return []
    if isinstance(x, dict):
        vals = list(x.values())
        if vals and all(isinstance(v, dict) for v in vals):
            out = []
            for k, v in x.items():   # {run: {...}}: the key may be the run accession
                v = dict(v)
                v.setdefault("run_accession", k if re.match(r"^[SED]RR\d+$", str(k)) else v.get("run_accession"))
                out.append(v)
            return out
        return [x]
    if isinstance(x, list):
        out = []
        for v in x:
            out += [v] if isinstance(v, dict) else _entries(v) if isinstance(v, (str, list)) else []
        return out
    return []


def _strategy(x):
    x = _txt(x).upper().replace("-", "").replace("_", "").replace(" ", "")
    return "Hi-C" if x in ("HIC", "HICSEQ", "CHROMATINCONFORMATIONCAPTURE") else ("WGS" if x in ("WGS", "WGA") else x)


def records_to_table(records, ref_policy="all", primary_only=False, wgs_techs=None, species=None, stats=None):
    """stats (dict, optional) receives how many records pass each filter (diagnostics of an empty table)."""
    rows = []
    st = stats if stats is not None else {}
    for k in ("records", "species_filter", "with_experiments", "with_hic", "with_wgs", "with_wgs_of_tech", "with_both",
              "with_assembly", "after_assembly_filters"):
        st[k] = 0
    st["strategies"], st["wgs_techs"], st["record_keys"] = {}, {}, set()
    st["example"], st["exp_types"] = "", {}
    pat = re.compile("|".join(species), re.I) if species else None
    for rec in records:
        st["records"] += 1
        src = rec.get("_source", rec) if isinstance(rec, dict) else {}
        st["record_keys"].update(src.keys())
        name = _txt(rec.get("_id") or src.get("organism") or src.get("scientific_name"))
        if isinstance(src.get("organism"), dict):
            name = _txt(rec.get("_id") or src["organism"].get("text") or src.get("scientific_name"))
        if pat and not pat.search(name):
            continue
        st["species_filter"] += 1
        wgs, hic = [], []
        raw = _first(src, "experiment", "experiments", "raw_data", "runs")
        st["exp_types"][type(raw).__name__] = st["exp_types"].get(type(raw).__name__, 0) + 1
        exps = _entries(raw)
        if raw and not st["example"]:
            st["example"] = json.dumps(dict(_id=rec.get("_id"), **{k: src[k] for k in list(src)[:40]}),
                                       default=str)[:2500]
        st["with_experiments"] += bool(exps)
        any_wgs = False
        for e in exps:
            strat = _strategy(_first(e, "library_strategy", "libraryStrategy", "strategy"))
            st["strategies"][strat] = st["strategies"].get(strat, 0) + 1
            run = _txt(_first(e, "run_accession", "runAccession", "run"))
            if not run:
                continue
            item = dict(run=run, layout=_txt(_first(e, "library_layout", "libraryLayout")),
                        protocol=_txt(_first(e, "library_construction_protocol", "libraryConstructionProtocol")) or strat,
                        platform=" ".join(filter(None, [_txt(_first(e, "instrument_platform", "instrumentPlatform")),
                                                        _txt(_first(e, "instrument_model", "instrumentModel"))])),
                        project=_txt(_first(e, "study_accession", "studyAccession")))
            if strat == "Hi-C":
                hic.append(item)
            elif strat == "WGS":
                any_wgs = True
                item["tech"] = infer_tech(item["protocol"], item["platform"], item["layout"])
                st["wgs_techs"][item["tech"]] = st["wgs_techs"].get(item["tech"], 0) + 1
                if not wgs_techs or item["tech"] in wgs_techs:
                    wgs.append(item)
        st["with_hic"] += bool(hic)
        st["with_wgs"] += any_wgs
        st["with_wgs_of_tech"] += bool(wgs)
        if not wgs or not hic:
            continue
        st["with_both"] += 1
        assemblies = []
        st["with_assembly"] += bool(_first(src, "assemblies", "assembly"))
        for a in _entries(_first(src, "assemblies", "assembly")):
            acc = _txt(a.get("accession"))
            if acc:
                ver = _txt(a.get("version"))
                acc = acc if "." in acc or not ver else f"{acc}.{ver}"
                assemblies.append(dict(acc=acc, name=_txt(a.get("assembly_name") or a.get("description") or "")))
        annotated = {_txt(a.get("accession")) for a in _entries(src.get("annotation"))}
        if ref_policy == "annotated":
            assemblies = [a for a in assemblies if a["acc"] in annotated or a["acc"].split(".")[0] in {x.split(".")[0] for x in annotated}]
            if not assemblies:
                assemblies = [dict(acc=a, name="") for a in sorted(annotated) if a]
        if primary_only:
            assemblies = [a for a in assemblies if not re.search(r"alternate|haplotype 2|hap2", a["name"], re.I)]
        if ref_policy == "latest" and assemblies:
            best = {}
            for a in assemblies:   # latest version of every assembly accession
                base, _, v = a["acc"].partition(".")
                if base not in best or (v or "0") > (best[base]["acc"].partition(".")[2] or "0"):
                    best[base] = a
            assemblies = [max(best.values(), key=lambda a: a["acc"])]
        st["after_assembly_filters"] += bool(assemblies)
        seen = set()
        for a in assemblies:
            if a["acc"] in seen:
                continue
            seen.add(a["acc"])
            rows.append(dict(
                name=name, ref=a["acc"], assembly_name=a["name"],
                wgs=";".join(w["run"] for w in wgs), layout_WGS=";".join(w["layout"] for w in wgs),
                protocol_WGS=";".join(w["protocol"] for w in wgs), platform_WGS=";".join(w["platform"] for w in wgs),
                project_id_WGS=";".join(sorted({w["project"] for w in wgs})),
                hic=";".join(h["run"] for h in hic), **{"layout_Hi-C": ";".join(h["layout"] for h in hic),
                                                         "protocol_Hi-C": ";".join(h["protocol"] for h in hic),
                                                         "project_id_Hi-C": ";".join(sorted({h["project"] for h in hic}))},
                tax_id=_txt(src.get("tax_id") or src.get("taxId"))))
    return pd.DataFrame(rows, columns=COLUMNS)


def _in_clade(records, clade, threads, logger):
    """The portal records whose taxon is in the clade (ENA taxonomy lineage of their tax_id)."""
    from kontiguity import insdc
    t = insdc.taxon(clade)
    tax = lambda rec: _txt(rec.get("_source", rec).get("tax_id") or rec.get("_source", rec).get("taxId"))
    keep = insdc.in_clade([tax(r) for r in records], t, threads)
    out = [r for r in records if tax(r) in keep]
    if logger:
        logger.info(f"[dtol] clade {t['name']} (taxid {t['tax_id']}): {len(out)} of {len(records)} portal records")
    return out


def dtol_table(out, url, ref_policy="all", primary_only=False, wgs_techs=None, species=None, max_records=None,
               threads=8, json_dump=None, from_json=None, logger=None, clade=None, max_species=0):
    """clade: keep the species of this clade (name or taxonomy id); max_species: at most this many species
    (in the order of the portal list, after every other filter)."""
    import os
    if from_json:
        with open(from_json) as fh:
            data = json.load(fh)
        records = data.get("results", data) if isinstance(data, dict) else data
        if clade:
            records = _in_clade(records, clade, threads, logger)
        if enrich(records, url, threads, logger) and json_dump:   # dump of the new portal list: completed
            with open(json_dump + ".part", "w") as fh:
                json.dump(records, fh)
            os.replace(json_dump + ".part", json_dump)
    else:
        records = fetch_all(url, threads=threads, max_records=max_records, logger=logger)
        if clade:
            records = _in_clade(records, clade, threads, logger)
        enrich(records, url, threads, logger)
        if json_dump and records:
            with open(json_dump + ".part", "w") as fh:
                json.dump(records, fh)
            os.replace(json_dump + ".part", json_dump)
    stats = {}
    df = records_to_table(records, ref_policy, primary_only, wgs_techs, species, stats)
    if max_species and not df.empty:
        df = df[df.name.isin(list(dict.fromkeys(df.name))[:max_species])]
    if df.empty:   # never replace an existing table by an empty one; say where the species were lost
        raise EmptyTable(funnel(stats, ref_policy, primary_only, wgs_techs, species)
                         + (f"\n{out} left unchanged." if os.path.exists(out) else ""))
    sep = "\t" if out.endswith((".tsv", ".txt")) else ","
    df.to_csv(out + ".part", sep=sep, index=False)
    os.replace(out + ".part", out)
    if logger:
        logger.info(f"[dtol] {df.name.nunique()} species / {len(df)} (species, assembly) rows written to {out}")
    return df


def funnel(st, ref_policy, primary_only, wgs_techs, species):
    """Readable diagnostics of an empty table."""
    top = lambda d: ", ".join(f"{k or '(empty)'}: {v}" for k, v in sorted(d.items(), key=lambda kv: -kv[1])[:8]) or "none"
    lines = ["no (species, assembly) row: number of portal records passing each filter",
             f"  records read                         {st['records']}",
             f"  matching --species                   {st['species_filter']}" + ("" if species else "  (no filter)"),
             f"  with experiments (runs)              {st['with_experiments']}",
             f"  with a Hi-C run                      {st['with_hic']}",
             f"  with a WGS run                       {st['with_wgs']}",
             f"  with a WGS run of --wgs-tech         {st['with_wgs_of_tech']}" + (f"  ({','.join(wgs_techs)})" if wgs_techs else "  (no filter)"),
             f"  with both Hi-C and WGS               {st['with_both']}",
             f"  ... and an assembly                  {st['with_assembly']}",
             f"  ... after --primary-only / --ref-policy {st['after_assembly_filters']}"
             f"  ({'primary only, ' if primary_only else ''}{ref_policy})",
             f"library strategies seen: {top(st['strategies'])}",
             f"technologies inferred for the WGS runs: {top(st['wgs_techs'])}",
             f"fields of the records: {', '.join(sorted(st['record_keys']))[:800] or 'none'}",
             f"type of the experiment field: {top(st.get('exp_types', {}))}",
             "first record with experiments (raw, truncated; please send it if the table stays empty):",
             "  " + (st.get("example") or "none")]
    return "\n".join(lines)
