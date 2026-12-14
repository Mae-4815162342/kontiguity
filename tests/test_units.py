"""Fast unit tests (no external tool, no network, no downloaded data):  pytest tests/test_units.py"""
import os

import numpy as np
import pandas as pd
import pytest

from kontiguity import dtol, logan, samples
from kontiguity.fasta import parse_ena_header
from kontiguity.classification.model import MLPEnsemble
from kontiguity.classification.features import hand_feats, NAMES

HERE = os.path.dirname(__file__)
DATA = os.path.join(HERE, "data")


def test_ena_header():
    assert parse_ena_header("ENA|OX637620|OX637620.1 Tausonia pullulans genome assembly, chromosome: 1")[:3] == \
        ("OX637620.1", "chromosome", "1")
    assert parse_ena_header("ENA|OX6|OX6.1 Some species mitochondrion, complete genome")[1] == "organelle"
    assert parse_ena_header("NC_001133.9 chrI")[0] == "NC_001133.9"


def test_logan_header():
    h = logan.parse_header("SRR1_12 ka:f:224.7 L:+:12:+ L:-:3:+")
    assert h["circular"] and h["ka"] == pytest.approx(224.7) and h["index"] == "12"
    assert not logan.parse_header("SRR1_3 ka:f:2 L:+:3:-")["circular"]   # hairpin, not a circle
    assert not logan.parse_header("SRR1_3 km:f:2 L:+:4:+")["circular"]


def test_inference():
    assert samples.infer_tech("PacBio - HiFi") == "hifi"
    assert samples.infer_tech("Chromium genome", layout="PAIRED") == "short"
    assert samples.infer_tech("", "OXFORD_NANOPORE PromethION") == "ont"
    assert samples.infer_enzymes("Hi-C - Arima v2") == "DpnII,HinfI"
    assert samples.infer_enzymes("Dovetail Omni-C") == "dnase"


def test_dtol_table_grouping(tmp_path):
    """The legacy one-row-per-combination DToL table is grouped into (species, reference) units."""
    df = samples.to_frame(samples.rows_from_table(os.path.join(DATA, "test_dataset.csv")))
    hm = df[df.name == "Hydraecia micacea"].iloc[0]
    assert hm.wgs.split(";") == ["ERR6688535", "ERR6688537", "ERR6688538", "ERR6688536", "ERR6939243"]
    assert hm.wgs_tech.split(";") == ["short"] * 4 + ["hifi"]
    assert hm.hic == "ERR6688534" and hm.enzymes == "DpnII,HinfI"
    vv = df[df.name == "Vespula vulgaris"].iloc[0]
    assert vv.hic == "ERR6054674;ERR6054675" and vv.unit == "Vespula_vulgaris/GCA_905475345.1"


def test_direct_inputs(tmp_path):
    r1, r2 = tmp_path / "x_R1.fq.gz", tmp_path / "x_R2.fq.gz"
    r1.write_bytes(b""); r2.write_bytes(b"")
    df = samples.to_frame(samples.rows_from_args("My species", "GCA_000001.1,GCA_000002.1", f"{r1}:{r2},SRR123", "ERR9",
                                                 wgs_tech="short,hifi"))
    assert list(df.unit) == ["My_species/GCA_000001.1", "My_species/GCA_000002.1"]
    rows = samples.reads_of(df.iloc[0], "wgs")
    assert rows[0]["layout"] == "PAIRED" and len(rows[0]["files"]) == 2 and rows[1]["id"] == "SRR123"
    assert rows[1]["tech"] == "hifi"


def test_dtol_records():
    rec = [{"_id": "Vespula vulgaris", "_source": {
        "tax_id": "7454",
        "experiment": [
            {"library_strategy": "WGS", "run_accession": "ERR1", "library_layout": "SINGLE",
             "library_construction_protocol": "PacBio - HiFi", "study_accession": "PRJEB1", "instrument_platform": "PACBIO_SMRT"},
            {"library_strategy": "Hi-C", "run_accession": "ERR2", "library_layout": "PAIRED",
             "library_construction_protocol": "Hi-C - Arima v2", "study_accession": "PRJEB1"},
            {"library_strategy": "RNA-Seq", "run_accession": "ERR3"}],
        "assemblies": [{"accession": "GCA_905475345", "version": "1", "assembly_name": "iyVesVulg1.1"},
                       {"accession": "GCA_905475355.1", "assembly_name": "iyVesVulg1.1 alternate haplotype"}]}},
        {"_id": "No hic species", "_source": {"experiment": [{"library_strategy": "WGS", "run_accession": "ERR9"}],
                                               "assemblies": [{"accession": "GCA_1.1"}]}}]
    t = dtol.records_to_table(rec)
    assert list(t.ref) == ["GCA_905475345.1", "GCA_905475355.1"] and t.wgs.iloc[0] == "ERR1"
    assert len(dtol.records_to_table(rec, primary_only=True)) == 1
    df = samples.to_frame(samples.rows_from_table(_save(t)))
    assert df.wgs_tech.iloc[0] == "hifi"


def _save(t):
    import tempfile
    p = tempfile.mktemp(suffix=".tsv")
    t.to_csv(p, sep="\t", index=False)
    return p


def test_model_and_features():
    m = MLPEnsemble()
    assert m.features == NAMES
    rng = np.random.default_rng(0)
    n = 2000
    w = np.ones(n) / n
    chrom = np.repeat(np.arange(10), n // 10)
    flat = rng.multinomial(20000, w)[None]
    f = hand_feats(flat, w, np.ones(n), chrom)
    assert f.shape == (1, 12)
    assert 0 <= m.predict_proba(f)[0] <= 1


def test_platform_used_when_protocol_is_generic(tmp_path):
    p = tmp_path / "t.tsv"
    p.write_text("name\tref\twgs\tlayout_WGS\tprotocol_WGS\tplatform_WGS\thic\n"
                 "A b\tGCA_1.1\tERR1;ERR2;ERR3\tSINGLE;SINGLE;PAIRED\tWGS;WGS;Chromium genome\t"
                 "OXFORD_NANOPORE PromethION;PACBIO_SMRT Sequel;ILLUMINA\tERR9\n")
    df = samples.to_frame(samples.rows_from_table(str(p)))
    assert df.wgs_tech.iloc[0] == "ont;clr;short"


def test_tmp_dir_layout(tmp_path, monkeypatch):
    """--tmp-dir moves the bulky files out of the output tree; '$VAR' is expanded at run time."""
    from kontiguity.utils.runner import Layout, set_tmp_dir
    out = tmp_path / "out"
    row = dict(species="Sp_a", unit="Sp_a/REF", ref_slug="REF", name="Sp a")
    set_tmp_dir(str(out), None)
    lay = Layout(str(out), row)
    assert lay.bins_dir.startswith(str(out)) and lay.mcool_store == lay.mcool
    monkeypatch.setenv("MYSCRATCH", str(tmp_path / "scratch"))
    root = set_tmp_dir(str(out), "$MYSCRATCH/kt")
    lay = Layout(str(out), row)
    assert root.startswith(str(tmp_path / "scratch" / "kt" / "kontiguity_out_"))
    for p in (lay.bins_dir, lay.pairs_dir, lay.logan_dir, lay.retrieve_work, lay.hic_work, lay.mcool_store):
        assert p.startswith(root), p
    for p in (lay.genome_fa, lay.report, lay.mcool, lay.raw_contigs):
        assert p.startswith(str(out)), p
    set_tmp_dir(str(out), None)


def test_job_resources_and_old_configs():
    """Job resources (defaults, overrides); options of kontiguity < 0.6 dropped from saved configurations."""
    import copy
    from kontiguity.settings import DEFAULTS, job_resources, _migrate, JOBS, STEPS
    cfg = copy.deepcopy(DEFAULTS)
    assert job_resources(cfg, "align-hic") == {"threads": 16, "mem_gb": 32, "hours": 24}
    cfg["workflow"]["resources"]["align-hic"] = {"threads": 32}
    assert job_resources(cfg, "align-hic") == {"threads": 32, "mem_gb": 32, "hours": 24}
    assert all(r["hours"] <= 24 for r in DEFAULTS["workflow"]["resources"].values())
    old = {"slurm": {"enabled": True}, "chunks": {"reads": 10}, "load": {"download_source": "auto"},
           "map": {"aligner": "bowtie2", "mapping": "cutsite", "min_mapq": 30, "resolutions": [1000]},
           "retrieve": {"aligner": "minimap2", "min_contig_len": 500}}
    m = _migrate(copy.deepcopy(old))
    assert set(m) == {"map", "retrieve"} and m["map"] == {"resolutions": [1000]} and m["retrieve"] == {"min_contig_len": 500}
    # every step belongs to exactly one job, in order
    assert sum((j["steps"] for j in JOBS.values()), []) == ["prepare", "align_wgs", "prepare", "assemble", "filter",
                                                           "index", "align_hic", "map", "classify", "describe"]
    assert [s for s in STEPS if not any(s in j["steps"] for j in JOBS.values())] == []


def _fq(reads):
    return "".join(f"@{n} x\n{s}\n+\n{'I' * len(s)}\n" for n, s in reads)


def _awk(prog, text, **v):
    import subprocess
    from kontiguity.reads import awk
    args = [awk()] + sum((["-v", f"{k}={x}"] for k, x in v.items()), []) + [prog]
    return subprocess.run(args, input=text, capture_output=True, text=True, check=True).stdout


def test_hic_read_stream(tmp_path):
    """Hi-C stream of one mate: part selection (read i -> part i % N, same for both mates), renaming in natural
    order, cut at the first ligation junction (5' part + half-site), minimal length, no cut without motif."""
    from kontiguity.reads import HIC_READS_AWK, PART_AWK, PAIR_PART_AWK, ligation_motifs
    prog = str(tmp_path / "hic.awk")
    open(prog, "w").write(HIC_READS_AWK)
    left, right = "ACGTACGTTTACGGCATTAC", "CCCCCCCCCCAAAAAAAAAA"
    reads = [(f"A0:{i}:Z", left + ("GATCGATC" if i % 2 else "TTTTTTTT") + right) for i in range(10)]
    motifs = ",".join(ligation_motifs("DpnII,HinfI"))
    parts = []
    for k in range(3):
        out = _awk(f"-f{prog}", _fq(reads), N=3, K=k, PREFIX="RUN", MOTIFS=motifs, MINLEN=20).splitlines()
        parts.append([(out[i][1:], out[i + 1]) for i in range(0, len(out), 4)])
    names = [n for p in parts for n, _ in p]
    assert sorted(names) == [f"RUN.{i:012d}" for i in range(1, 11)]
    assert [n for n, _ in parts[1]] == [f"RUN.{i:012d}" for i in (2, 5, 8)]   # sorted by name inside a part
    seqs = dict(n for p in parts for n in p)
    assert seqs[f"RUN.{2:012d}"] == left + "GATC" and seqs[f"RUN.{1:012d}"] == reads[0][1]   # read 2 has a junction
    short = _awk(f"-f{prog}", _fq([("r", "AAGATCGATCTTTTTTTTTTTTTTTTTTTTTTTTTTT")]), N=1, K=0, PREFIX="P",
                 MOTIFS="GATCGATC", MINLEN=20).splitlines()
    assert short[1] == "AAGATCGATCTTTTTTTTTT"                                 # never shorter than MINLEN
    nomotif = _awk(f"-f{prog}", _fq(reads[:2]), N=1, K=0, PREFIX="P", MOTIFS="", MINLEN=20).splitlines()
    assert nomotif[5] == reads[1][1] and nomotif[4] == f"@P.{2:012d}"
    one = _awk(PART_AWK, _fq(reads), N=4, K=1).splitlines()
    assert [l.split()[0] for l in one[::4]] == ["@A0:1:Z", "@A0:5:Z", "@A0:9:Z"]
    pairs = "".join(f"@r{i}\tAC\t+\tII\t@r{i}\tGT\t+\tII\n" for i in range(5))
    inter = _awk(PAIR_PART_AWK, pairs, N=2, K=0).splitlines()
    assert inter[0::4] == ["@r0", "@r0", "@r2", "@r2", "@r4", "@r4"] and inter[1:4] == ["AC", "+", "II"]


def test_ligation_motifs():
    from kontiguity.reads import ligation_motifs
    assert ligation_motifs("DpnII") == ["GATCGATC"]
    assert ligation_motifs("DpnII,HinfI") == ["GATCGATC", "GATCANTC", "GANTGATC", "GANTANTC"]   # Arima
    assert ligation_motifs("HindIII") == ["AAGCTAGCTT"]
    assert ligation_motifs("dnase") == ligation_motifs("mnase") == ligation_motifs("5000") == []
    assert ligation_motifs("NotAnEnzyme") == [] and ligation_motifs("NlaIII") == []           # 3' overhang


def test_plan_jobs(tmp_path):
    """Job list: no align-wgs job for runs covered by Logan, one job per part, dependencies per unit."""
    import copy
    from kontiguity.pipeline import plan_jobs
    from kontiguity.reads import RUN_COLS, runs_path
    from kontiguity.settings import DEFAULTS
    out = str(tmp_path)
    sp = pd.DataFrame([dict(unit="Sp_a/R1", name="Sp a", species="Sp_a", ref="R1", ref_slug="R1", chroms="",
                            wgs="SRR1;ERR2", wgs_files=";", wgs_layout="SINGLE;PAIRED", wgs_tech="hifi;short",
                            wgs_protocol=";", hic="ERR3", hic_files="", hic_layout="PAIRED", hic_protocol="Arima",
                            enzymes="DpnII,HinfI")])
    sp = pd.concat([sp, sp.assign(unit="Sp_a/R2", ref="R2", ref_slug="R2")], ignore_index=True)
    runs = pd.DataFrame([dict(species="Sp_a", kind="wgs", run="SRR1", source="sra", layout="SINGLE", tech="hifi",
                              files="", urls="", bases="", parts="1", logan="available"),
                         dict(species="Sp_a", kind="wgs", run="ERR2", source="ena", layout="PAIRED", tech="short",
                              files="", urls="u1;u2", bases="3e11", parts="2", logan="absent"),
                         dict(species="Sp_a", kind="hic", run="ERR3", source="ena", layout="PAIRED", tech="hic",
                              files="", urls="u3;u4", bases="1e11", parts="1", logan="")], columns=RUN_COLS)
    runs.to_csv(runs_path(out), sep="\t", index=False)
    jobs = plan_jobs(sp, out, copy.deepcopy(DEFAULTS)).set_index("job_id")
    assert list(jobs.job.value_counts().sort_index().items()) == [("align-hic", 2), ("align-wgs", 4), ("analyse", 2),
                                                                  ("contigs", 2)]
    assert jobs.at["contigs.Sp_a__R1", "after"] == "align-wgs.Sp_a__R1.ERR2.part0,align-wgs.Sp_a__R1.ERR2.part1"
    assert jobs.at["align-hic.Sp_a__R2.ERR3", "after"] == "contigs.Sp_a__R2"
    assert jobs.at["analyse.Sp_a__R2", "after"] == "align-hic.Sp_a__R2.ERR3"
    assert jobs.at["align-wgs.Sp_a__R1.ERR2.part1", "part"] == "1"
    cfg = copy.deepcopy(DEFAULTS)
    cfg["logan"]["skip_reads_if_available"] = False          # --logan-keep-reads: the Logan run is aligned too
    assert (plan_jobs(sp, out, cfg).job == "align-wgs").sum() == 6


def test_config_concurrent_writes(tmp_path):
    """The configuration is written atomically and read back whole while other processes rewrite it."""
    import copy
    import multiprocessing as mp
    from kontiguity.settings import DEFAULTS, save_config
    out = str(tmp_path)
    cfg = copy.deepcopy(DEFAULTS)
    cfg["tmp_dir"] = "$SCRATCH/x"
    save_config(out, cfg)
    with mp.get_context("fork").Pool(16) as pool:
        res = pool.starmap(_rw_config, [(out, cfg)] * 64)
    assert all(res) and sorted(os.listdir(out)) == ["kontiguity_config.yaml"]


def _rw_config(out, cfg):
    from kontiguity.settings import save_config, load_config
    ok = True
    for _ in range(20):
        save_config(out, cfg)
        ok &= load_config(out).get("tmp_dir") == "$SCRATCH/x"
    return ok


def test_keep_mcool_moves_map_from_tmp(tmp_path, monkeypatch):
    """A contact map left in --tmp-dir (link in hic/) is moved into the results; user maps are untouched."""
    import logging
    from kontiguity.pipeline import keep_mcool
    from kontiguity.utils.runner import Layout, set_tmp_dir
    monkeypatch.setenv("MYSCR", str(tmp_path / "scr"))
    out = str(tmp_path / "out")
    set_tmp_dir(out, "$MYSCR")
    lay = Layout(out, dict(species="Sp", unit="Sp/R", ref_slug="R", name="Sp"))
    os.makedirs(os.path.dirname(lay.mcool_store))
    os.makedirs(lay.hic_dir)
    open(lay.mcool_store, "w").write("map")
    os.symlink(lay.mcool_store, lay.mcool)
    keep_mcool(lay, logging.getLogger("t"))
    assert not os.path.islink(lay.mcool) and open(lay.mcool).read() == "map" and not os.path.exists(lay.mcool_store)
    user = tmp_path / "user.mcool"
    user.write_text("u")
    os.remove(lay.mcool)
    os.symlink(user, lay.mcool)
    keep_mcool(lay, logging.getLogger("t"))
    assert os.path.islink(lay.mcool) and user.exists()
    set_tmp_dir(out, None)


def test_dtol_empty_table_diagnostics(tmp_path):
    """An empty DToL table is not written over an existing one and says which filter removed the species;
    alternative field names of the portal are accepted."""
    import json
    import pytest
    from kontiguity.dtol import dtol_table, EmptyTable
    recs = [{"_id": "Sp a", "_source": {"experiments": [
        {"libraryStrategy": "HiC", "runAccession": "ERR1"},
        {"library_strategy": "WGS", "run_accession": "ERR2", "instrument_platform": "PACBIO_SMRT",
         "instrument_model": "Sequel", "library_construction_protocol": "CLR"}],
        "assemblies": [{"accession": "GCA_1.1", "assembly_name": "x"}]}}]
    js = tmp_path / "portal.json"
    js.write_text(json.dumps(recs))
    out = tmp_path / "t.tsv"
    out.write_text("previous")
    with pytest.raises(EmptyTable, match=r"of --wgs-tech\s+0"):
        dtol_table(str(out), "", wgs_techs=["hifi"], from_json=str(js))
    assert out.read_text() == "previous"
    df = dtol_table(str(out), "", from_json=str(js))
    assert list(df.hic) == ["ERR1"] and list(df.wgs) == ["ERR2"]


def test_dtol_enrich_detail_and_ena(tmp_path, monkeypatch):
    """Portal list without runs/assemblies: completed from the portal detail page, else from ENA."""
    from kontiguity import dtol
    recs = [{"_id": "Sp detail", "_source": {"currentStatus": "Annotation Complete", "experiment": [], "assemblies": [],
                                             "tax_id": 1}},
            {"_id": "Sp ena", "_source": {"currentStatus": "Assemblies - Submitted", "experiment": [], "assemblies": [],
                                          "tax_id": 2}},
            {"_id": "Sp sampled", "_source": {"currentStatus": "Biosamples - Submitted", "experiment": [], "tax_id": 3}}]
    hic = {"library_strategy": "Hi-C", "run_accession": "ERR1", "instrument_platform": "ILLUMINA"}
    wgs = {"library_strategy": "WGS", "run_accession": "ERR2", "instrument_platform": "PACBIO_SMRT",
           "instrument_model": "Revio"}

    def fake_get(url, params, timeout=60, tries=4):
        if url.endswith("Sp%20detail"):
            return {"results": [{"_source": {"experiment": [hic, wgs], "assemblies": [{"accession": "GCA_1.1"}]}}]}
        raise RuntimeError("404")
    calls = []

    def fake_ena(result, tax, fields):
        calls.append(tax)
        return [dict(hic, run_accession="ERR3"), dict(wgs, run_accession="ERR4")] if result == "read_run" \
            else [{"accession": "GCA_2", "version": "3", "assembly_title": "x"}]
    monkeypatch.setattr(dtol, "_get", fake_get)
    monkeypatch.setattr(dtol, "_ena", fake_ena)
    origin = dtol.enrich(recs, "https://portal/api/data_portal", threads=2)
    assert origin == {"portal": 1, "ena": 1} and calls == ["2", "2"]
    df = dtol.records_to_table(recs, wgs_techs=["hifi"])
    assert sorted(zip(df.name, df.ref, df.hic, df.wgs)) == [("Sp detail", "GCA_1.1", "ERR1", "ERR2"),
                                                           ("Sp ena", "GCA_2.3", "ERR3", "ERR4")]


def test_dtol_ena_compound_taxa_and_errors(monkeypatch):
    """Compound tax ids are queried as several taxa; an ENA failure on one species does not stop the others."""
    from kontiguity import dtol
    queries = []

    class R:
        def __init__(self, code, data=None):
            self.status_code, self.text, self._d = code, "x" if code != 204 else "", data

        def json(self):
            return self._d

    def fake_requests_get(url, params=None, timeout=None):
        queries.append(params["query"])
        if "666" in params["query"]:
            return R(500)
        return R(200, [{"run_accession": "ERR1", "library_strategy": "Hi-C"},
                       {"run_accession": "ERR2", "library_strategy": "WGS", "instrument_platform": "ILLUMINA"}]
                 if params["result"] == "read_run" else [{"accession": "GCA_9.1"}])
    monkeypatch.setattr(dtol.requests, "get", fake_requests_get)
    monkeypatch.setattr(dtol, "_get", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("no detail page")))
    monkeypatch.setattr("time.sleep", lambda s: None)
    recs = [{"_id": "Hybrid", "_source": {"currentStatus": "Annotation Complete", "experiment": [], "tax_id": "876063_3126489"}},
            {"_id": "Broken", "_source": {"currentStatus": "Annotation Complete", "experiment": [], "tax_id": 666}}]
    origin = dtol.enrich(recs, "https://portal/api", threads=1)
    assert origin == {"ena": 1, "error": 1}
    assert "tax_eq(876063) OR tax_eq(3126489)" in queries
    assert list(dtol.records_to_table(recs).name) == ["Hybrid"]


# ---------------------------------------------------------------- palindromes
def test_palindromes():
    from kontiguity import palindromes as P
    from kontiguity.describe_plots import classification_box
    # perfect (spacer 0), interrupted (spacer 3); dinucleotide runs ignored
    assert P.find("AAGCTTGACCGGTCAAGCTT") == [(0, 10, 0)]
    assert P.find("CCC" + "AAGCTTGACC" + "GGG" + "GGTCAAGCTT" + "TTT" + "AT" * 12) == [(3, 10, 3)]
    rnd = "".join(np.random.default_rng(3).choice(list("ACGT"), 200_000))
    st = P.stats(rnd)
    assert 0.6 * st["palindromes_expected"] <= st["palindromes"] <= 1.6 * st["palindromes_expected"]
    # a 2-micron-like molecule: 6.3 kb at 38% GC carrying four FLP-target-like hairpins (13-bp arms, 8-bp spacer)
    rng = np.random.default_rng(7)
    rand = lambda n: "".join(rng.choice(list("ACGT"), n, p=[0.31, 0.19, 0.19, 0.31]))
    rc = lambda x: x.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    mu, hairpins = rand(1500), []
    for _ in range(4):
        arm = "GAAGTTCCTATAC"[:6] + rand(7)
        hairpins.append(arm + rand(8) + rc(arm))
        mu += hairpins[-1] + rand(1200)
    st = P.stats(mu)
    assert st["palindromes"] >= 4 > st["palindromes_expected"]
    assert sum(any(h in mu[p:p + 2 * a + sp] or mu[p:p + 2 * a + sp] in h for h in hairpins)
               for p, a, sp in P.find(mu)) >= 4
    mol = P.combine([st, st])
    assert mol["palindromes"] == 2 * st["palindromes"] and mol["palindrome_mean_len"] == st["palindrome_mean_len"]
    box = classification_box(dict(call="OTHER", palindromes=4, palindromes_expected=0.7, palindrome_mean_len=43.5,
                                  signal_variance=0.138))
    assert box["Palindromes"].startswith("4 (expected by chance 0.7)") and box["Signal variance"] == "0.138"


# ---------------------------------------------------------------- circularity (filter step)
def test_self_circularity():
    from kontiguity.utils.circularity import check_self_circularity
    rng = np.random.default_rng(5)
    rand = lambda n: "".join(rng.choice(list("ACGT"), n))
    core, ov = rand(5000), rand(150)
    seqs = {"circ": ov + core + ov, "lin": rand(5300)}
    hits = check_self_circularity(seqs, 13, 20, 300, 0.02)
    assert [h["sequences"][0] for h in hits] == ["circ"] and hits[0]["overlap_len"] >= 150


# ---------------------------------------------------------------- output tree / finalize
def test_layout_and_finalize(tmp_path):
    import logging
    from kontiguity.finalize import finalize_species, restore_inputs
    from kontiguity.utils.runner import Layout, set_tmp_dir
    set_tmp_dir(str(tmp_path / "out"), None)
    from kontiguity.settings import DEFAULTS
    import copy
    out = tmp_path / "out"
    row = dict(species="Sp_x", unit="Sp_x/ref1", ref_slug="ref1", name="Sp x", ref="ref1.fa")
    lay = Layout(str(out), row)
    assert not lay.legacy and lay.unit_dir == str(out / "Sp_x" / "work" / "ref1")
    assert lay.marker("map").startswith(str(out / "Sp_x" / ".kontiguity"))
    for st in ("prepare", "align_wgs", "assemble", "filter", "index", "align_hic", "map", "classify", "describe"):
        lay.mark(st)
    lay.mark("align_hic.ERR1.part3")
    for p, txt in ((lay.ref_fa, ">c1\nACGT\n"), (lay.contigs_fa, ">k1\nGGCC\n"), (lay.contigs_info, "id\tlength\nk1\t4\n"),
                   (lay.genome_chroms, "id\tsequence_type\nc1\tchromosome\nk1\tcontig\n"),
                   (lay.report, "id\tcall\tp_hitchhiker\nk1\tSTRONG_CANDIDATE\t0.9\n"),
                   (os.path.join(lay.unit_dir, "logs", "align_hic.ERR1.part0.log"), "aligned\n"),
                   (os.path.join(lay.describe_dir, "plots", "001_k1.10000.summary.png"), "png"),
                   (os.path.join(lay.describe_dir, "plots", "index.tsv"), "contig\tfigure\nk1\t001_k1.10000.summary.png\n"),
                   (lay.mcool, "cool")):
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "w").write(txt)
    cfg = copy.deepcopy(DEFAULTS)
    finalize_species([lay], cfg, logging.getLogger("t"))
    sp = out / "Sp_x"
    assert sorted(os.listdir(sp)) == [".kontiguity", "Sp_x.classification.tsv", "Sp_x.contigs.fa", "Sp_x.contigs.tsv",
                                      "Sp_x.log", "Sp_x.mcool", "Sp_x.reference.fa", "figures"]
    assert os.listdir(sp / "figures" / "describe") == ["001_k1.10000.summary.png"]
    cls = open(sp / "Sp_x.classification.tsv").read()
    assert "figures/describe/001_k1.10000.summary.png" in cls and "STRONG_CANDIDATE" in cls
    assert "aligned" in open(sp / "Sp_x.log").read()
    lay = Layout(str(out), row)
    assert lay.is_done("describe") and not os.path.exists(lay.marker("align_hic.ERR1.part3"))
    assert "STRONG_CANDIDATE" in open(out / "strong_candidates.tsv").read()
    restore_inputs(lay, logging.getLogger("t"))          # what classify / describe need, rebuilt from the results
    assert open(lay.genome_fa).read() == ">c1\nACGT\n>k1\nGGCC\n" and os.path.isfile(lay.genome_chroms)
    assert os.path.realpath(lay.mcool) == str(sp / "Sp_x.mcool")


def test_finalize_never_moves_a_user_map(tmp_path):
    """--mcool: the map is a link to the user's file; finalize copies it, never moves it."""
    import copy
    import logging
    from kontiguity.finalize import finalize_species
    from kontiguity.settings import DEFAULTS
    from kontiguity.utils.runner import Layout, set_tmp_dir
    user = tmp_path / "user.mcool"
    user.write_text("cool")
    for tmp in (None, str(tmp_path / "tmp")):
        out = tmp_path / f"out_{bool(tmp)}"
        set_tmp_dir(str(out), tmp)
        row = dict(species="Sp_y", unit="Sp_y/no_ref", ref_slug="no_ref", name="Sp y", ref="")
        lay = Layout(str(out), row)
        for st in ("classify", "describe"):
            lay.mark(st)
        os.makedirs(lay.hic_dir, exist_ok=True)
        os.symlink(str(user), lay.mcool)
        finalize_species([lay], copy.deepcopy(DEFAULTS), logging.getLogger("t"))
        assert user.read_text() == "cool" and (out / "Sp_y" / "Sp_y.mcool").read_text() == "cool"


def test_localisation_organelle_background():
    """Nuclear / organelle-like from the sequence x sequence matrix, independent of the self contacts."""
    import numpy as np
    from kontiguity.classification.localisation import Localisation
    names = ["c1", "c2", "c3", "mito", "nuc", "nuc_selfish", "org_like", "tiny"]
    S = np.zeros((8, 8))
    for i in range(3):              # chromosomes: many trans contacts with each other, few with the mitochondrion
        for j in range(3):
            if i != j:
                S[i, j] = 20000
        S[i, i] = 100000
        S[i, 3] = S[3, i] = 300
    S[3, 3] = 200000                # mitochondrion
    for k, self_c in ((4, 1000), (5, 60000)):   # same trans pattern, very different self contacts
        S[k, :3] = S[:3, k] = 3000
        S[k, 3] = S[3, k] = 15
        S[k, k] = self_c
    S[6, :3] = S[:3, 6] = 500       # contacts the mitochondrion a lot
    S[6, 3] = S[3, 6] = 2000
    S[6, 6] = 5000
    S[7, 0] = S[0, 7] = 3           # too few contacts
    L = Localisation(S, names, [True, True, True] + [False] * 5, ["mito"])
    a, b = L.measure(["nuc"]), L.measure(["nuc_selfish"])
    assert a["localisation"] == b["localisation"] == "nuclear"
    assert abs(a["organelle_affinity"] - b["organelle_affinity"]) < 1e-9      # self contacts cancel out
    assert b["bg_excess"] < a["bg_excess"]                                     # ... but not in the level
    assert L.measure(["org_like"])["localisation"] == "organelle-like"
    assert L.measure(["tiny"])["localisation"] == "undetermined"
    assert L.measure(["mito"])["localisation"] == "organelle (reference)"
    assert Localisation(S, names, [True] * 3 + [False] * 5, [])\
        .measure(["nuc"])["localisation"] == "no organelle"


def test_stale_marker(tmp_path):
    """A step marked stale is not done (it is redone without --force) until it is marked done again."""
    from kontiguity.utils.runner import Layout
    row = dict(unit="Sp/ref", name="Sp", species="Sp", ref="ref", ref_slug="ref")
    lay = Layout(str(tmp_path), row)
    lay.mark("describe", "done")
    lay.mark("describe.main", "done")
    assert lay.is_done("describe") and lay.is_done("describe.main")
    lay.mark_stale("describe", "test")
    assert not lay.is_done("describe") and not lay.is_done("describe.main") and lay.is_stale("describe")
    assert os.path.isfile(lay.marker("describe"))          # the done marker itself is kept
    lay.mark("describe", "done")
    assert lay.is_done("describe") and not lay.is_stale("describe")


def test_centromere_helpers(tmp_path):
    from kontiguity import centromeres as cn
    sc = [230_218, 813_184, 316_620, 1_531_933, 576_874, 270_161, 1_090_940, 562_643, 439_888, 745_751,
          666_816, 1_078_177, 924_431, 784_333, 1_091_291, 948_066]                         # S. cerevisiae, 12 Mb
    assert cn.pick_resolution(["1000", "2000", "5000", "10000", "15000"], sc) == 10000
    assert cn.pick_fine([1000, 2000, 5000, 10000, 15000], 10000, sc) == 2000
    rt = [6_981_724, 6_191_462, 5_919_018, 5_588_974, 5_378_089, 5_100_715, 5_099_854, 4_862_350,
          4_656_286, 4_227_053, 4_147_196]                                                  # R. tricholoma, 58 Mb
    assert cn.pick_resolution([5000, 10000, 50000, 100000], rt) == 50000
    assert cn.pick_fine([5000, 10000, 50000, 100000], 50000, rt) == 10000
    assert cn.pick_resolution([5000, 10000, 50000, 100000], [3_000_000_000]) == 100000      # coarsest if needed
    bed = tmp_path / "cen.bed"
    bed.write_text("# chrom start end\nI\t151465\t151582\nII\t238207\t238323\nchrZ\t1\t2\n")
    t = cn.read_bed(str(bed), ["I", "II", "III"])
    assert list(t.chrom) == ["I", "II"] and list(t.position) == [151523, 238265] and set(t.source) == {"bed"}
    assert list(t.columns) == cn.COLUMNS
    cn.write_bed(t, str(tmp_path / "out.bed"))
    back = cn.read_bed(str(tmp_path / "out.bed"), ["I", "II"])
    assert list(back.start) == [151465, 238207]


def _rabl_map(path, cens, lengths, res=10_000, depth=60, seed=0, cluster=True):
    """Synthetic .mcool: distance decay in cis, flat trans, plus (cluster=True) a Gaussian centromere cluster."""
    import cooler
    rng = np.random.default_rng(seed)
    bins = pd.concat([pd.DataFrame(dict(chrom=f"chr{i + 1}", start=np.arange(0, L, res),
                                        end=np.minimum(np.arange(0, L, res) + res, L)))
                      for i, L in enumerate(lengths)], ignore_index=True)
    lab = bins.chrom.str[3:].astype(int).values - 1
    mid = ((bins.start + bins.end) // 2).values
    d = (mid - np.asarray(cens)[lab]) / 30_000.0
    n = len(bins)
    i, j = np.triu_indices(n)
    same = lab[i] == lab[j]
    lam = np.where(same, 20.0 / (1 + np.abs(i - j)) ** 1.2, 0.08)
    if cluster:
        lam = lam + np.where(same, 0, 1.5 * np.exp(-0.5 * (d[i] ** 2 + d[j] ** 2)))
    c = rng.poisson(lam * depth / 60)
    k = c > 0
    pix = pd.DataFrame(dict(bin1_id=i[k], bin2_id=j[k], count=c[k]))
    base = str(path) + ".base.cool"
    cooler.create_cooler(base, bins, pix)
    cooler.zoomify_cooler(base, str(path), [res, 2 * res, 5 * res], chunksize=10_000_000)
    return [f"chr{i + 1}" for i in range(len(lengths))]


def test_centromere_detection_synthetic(tmp_path):
    from kontiguity import centromeres as cn
    lengths = [800_000, 650_000, 500_000, 450_000, 400_000, 300_000]
    cens = [300_000, 120_000, 410_000, 225_000, 60_000, 150_000]          # metacentric to near-telocentric
    chroms = _rabl_map(tmp_path / "rabl.mcool", cens, lengths)
    t, res = cn.detect(str(tmp_path / "rabl.mcool"), chroms, nperm=100)
    assert len(t) == len(chroms)
    err = np.abs(t.position.values - np.array(cens))
    assert err.max() <= 15_000, err
    assert ((t.start <= np.array(cens)) & (np.array(cens) <= t.end)).all()
    # no clustering -> no centromere (and no exception)
    chroms = _rabl_map(tmp_path / "flat.mcool", cens, lengths, cluster=False, seed=1)
    t, _ = cn.detect(str(tmp_path / "flat.mcool"), chroms, nperm=100)
    assert len(t) == 0


def test_resumable_stream(monkeypatch):
    """kontiguity.stream: identical bytes when the server drops the connection, with and without Range support."""
    import http.server
    import io
    import threading
    from kontiguity.stream import stream
    data = bytes(range(256)) * 4000            # 1 MB
    state = {"n": 0}

    class H(http.server.BaseHTTPRequestHandler):
        range_ok = True

        def log_message(self, *a):
            pass

        def do_GET(self):
            state["n"] += 1
            start = 0
            rg = self.headers.get("Range")
            if rg and self.range_ok:
                start = int(rg.split("=")[1].split("-")[0])
                self.send_response(206)
                self.send_header("Content-Range", f"bytes {start}-{len(data) - 1}/{len(data)}")
            else:
                self.send_response(200)
            self.send_header("Content-Length", str(len(data) - start))
            self.end_headers()
            cut = 300_000 if state["n"] <= 3 else len(data)      # three dropped connections
            self.wfile.write(data[start:start + cut])
            self.close_connection = True

    for range_ok in (True, False):
        state["n"] = 0
        H.range_ok = range_ok
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        out = io.BytesIO()
        import kontiguity.stream as ks
        monkeypatch.setattr(ks.time, "sleep", lambda s: None)    # no back-off in the test
        stream(f"http://127.0.0.1:{srv.server_address[1]}/x", out, retries=5, log=io.StringIO())
        srv.shutdown()
        assert out.getvalue() == data and state["n"] == 4, (range_ok, state["n"], len(out.getvalue()))


def test_stream_fatal_errors(monkeypatch):
    """kontiguity.stream: a missing file (HTTP 404) or an HTML page instead of gzip data stop at once."""
    import http.server
    import io
    import threading
    import kontiguity.stream as ks
    calls = {"n": 0}

    class H(http.server.BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            calls["n"] += 1
            if self.path.startswith("/missing"):
                self.send_error(404)
                return
            body = b"<html>maintenance</html>"
            self.send_response(200)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    monkeypatch.setattr(ks.time, "sleep", lambda s: None)
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    for path, msg in (("/missing/r.fastq.gz", "HTTP 404"), ("/page/r.fastq.gz", "not gzip")):
        calls["n"], log = 0, io.StringIO()
        with pytest.raises(SystemExit):
            ks.stream(base + path, io.BytesIO(), retries=5, log=log)
        assert calls["n"] == 1 and msg in log.getvalue(), (path, calls, log.getvalue())
    srv.shutdown()


def test_run_names_failed_commands(tmp_path):
    """run(): the error names the commands of the pipeline that failed and shows the side logs."""
    from kontiguity.utils.runner import run, StepError, pipeline_names
    assert pipeline_names("python3 -m kontiguity.stream u | pigz -dc | mawk '{ if (a || b) print }' "
                          "| tee >(samtools stats - > s) | gzip -1 > o") == \
        ["kontiguity.stream", "pigz", "mawk", "tee", "gzip"]
    log = str(tmp_path / "a.log")
    with pytest.raises(StepError) as e:
        run(f"printf abc | gzip -dc 2>/dev/null | (echo boom >> {log}.minimap2; cat) | wc -c > /dev/null", log)
    msg = str(e.value)
    assert "failed in the pipeline: gzip (exit 1)" in msg and "boom" in msg and "a.log.minimap2" in msg, msg
    assert run("seq 1 10 | cat > /dev/null", log) == 0 and not (tmp_path / "a.log.status").exists()


def test_stream_checks_resumed_bytes(monkeypatch):
    """kontiguity.stream: a server answering a Range request with other bytes (shifted, as seen at ENA) is caught
    by the overlap check and the stream goes on correctly from the whole file; the MD5 is checked at the end."""
    import hashlib
    import http.server
    import io
    import threading
    import kontiguity.stream as ks
    data = bytes((i * 7 + i // 251) % 256 for i in range(3_000_000))
    st = {"n": 0}

    class H(http.server.BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            st["n"] += 1
            rg = self.headers.get("Range")
            start = int(rg.split("=")[1].split("-")[0]) if rg else 0
            sent = start + 4096 if rg else 0              # wrong bytes behind a right Content-Range
            self.send_response(206 if rg else 200)
            if rg:
                self.send_header("Content-Range", f"bytes {start}-{len(data) - 1}/{len(data)}")
            self.send_header("Content-Length", str(len(data) - start))
            self.end_headers()
            body = data[sent:] + bytes(sent - start)
            self.wfile.write(body[:2_500_000] if st["n"] == 1 else body)  # first connection dropped
            self.close_connection = True

    monkeypatch.setattr(ks.time, "sleep", lambda s: None)
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}/r.bin"
    out, log = io.BytesIO(), io.StringIO()
    ks.stream(url, out, retries=5, log=log, md5=hashlib.md5(data).hexdigest())
    assert out.getvalue() == data and st["n"] == 3, (st, log.getvalue())
    assert "does not match" in log.getvalue() and "overlap match" in log.getvalue(), log.getvalue()
    st["n"] = 0
    with pytest.raises(SystemExit) as e:                    # a wrong MD5 fails the stream
        ks.stream(url, io.BytesIO(), retries=5, log=io.StringIO(), md5="0" * 32)
    assert e.value.code == 3
    srv.shutdown()


def test_ena_search_pages_and_cut_answers(monkeypatch):
    """dtol: ENA searches go by pages (offset), and an answer cut by the server (not JSON) is asked again."""
    import json as _json
    import kontiguity.dtol as D
    rows = [{"run_accession": f"ERR{i:07d}", "library_strategy": "WGS"} for i in range(12)]
    calls = []

    class R:
        def __init__(self, text):
            self.status_code, self.text = 200, text

        def json(self):
            return _json.loads(self.text)

    def get(url, params, timeout):
        calls.append(params["offset"])
        text = _json.dumps(rows[params["offset"]:params["offset"] + params["limit"]])
        if len(calls) == 2:
            text = text[:len(text) // 2]               # the second answer is cut
        return R(text)

    monkeypatch.setattr(D.requests, "get", get)
    monkeypatch.setattr("time.sleep", lambda s: None)
    got = D._ena("read_run", "3702", D.RUN_FIELDS, page=5)
    assert got == rows and calls == [0, 5, 5, 10], calls


def test_reference_download_checked(tmp_path, monkeypatch):
    """prepare: an assembly download cut early (no Content-Length, wget sees no error) is detected by gzip -t
    and done again."""
    import gzip
    import http.server
    import logging
    import threading
    import kontiguity.reference as R
    body = gzip.compress(b">ENA|OX1|OX1.1 Testus testus chromosome: 1\n" + b"ACGT" * 50000 + b"\n")
    st = {"n": 0}

    class H(http.server.BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            st["n"] += 1
            self.send_response(200)
            self.send_header("Connection", "close")    # no Content-Length, as the ENA browser API
            self.end_headers()
            self.wfile.write(body[:len(body) // 3] if st["n"] == 1 else body)

    monkeypatch.setattr(R.time, "sleep", lambda s: None)
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    cfg = {"urls": {"ena_fasta": f"http://127.0.0.1:{srv.server_address[1]}/{{acc}}.fa.gz"},
           "reference": {"wget_tries": 1, "wget_timeout": 10, "download_attempts": 3}}
    dest = str(tmp_path / "download.fa.gz")
    R.download_assembly("GCA_1.1", dest, cfg, str(tmp_path / "log"), logging.getLogger("t"))
    assert st["n"] == 2 and open(dest, "rb").read() == body
    srv.shutdown()
