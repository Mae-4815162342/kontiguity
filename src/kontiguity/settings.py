"""Default parameters of every kontiguity step.

Precedence (lowest -> highest):
    DEFAULTS  <  <outdir>/kontiguity_config.yaml (saved by previous commands)
              <  --config user.yaml
              <  command-line options

The effective configuration is written back to <outdir>/kontiguity_config.yaml so that every later
command (and every job of the workflow) uses exactly the same parameters.
"""
import copy
import os

import yaml

# Steps, in order. Each one leaves a marker; a job (below) runs several of them and skips those done.
#   prepare    reference (local FASTA or ENA assembly), sequence types, index for the WGS alignment
#   align_wgs  one WGS run (or part of a run) downloaded and aligned on the reference -> read bin [per run]
#   assemble   Logan contigs + read bins pooled per technology and assembled (MEGAHIT / Flye)
#   filter     contigs re-aligned on the reference, sorted, deduplicated -> new reference
#   index      minimap2 index and restriction fragments of the new reference
#   align_hic  one Hi-C run (or part) downloaded, cut at the ligation junction, aligned (minimap2),
#              hicstuff from the BAM files -> sorted pairs                                        [per run]
#   map        pairs of every run merged, PCR duplicates removed, .mcool (cooler)
#   classify   contact-profile classification of the contigs
#   describe   tables and figures; the species is finalized after its last reference
STEPS = ["prepare", "align_wgs", "assemble", "filter", "index", "align_hic", "map", "classify", "describe"]
PER_RUN = {"align_wgs": "wgs", "align_hic": "hic"}

# Jobs: what a job manager runs ('kontiguity job <name>'). Only the read alignments are split per run;
# everything else of a unit runs in two jobs (before and after the Hi-C alignments).
#   align-wgs  one per WGS run (part) that Logan does not cover   prepare + align_wgs
#   contigs    one per unit                                       prepare + assemble + filter + index
#   align-hic  one per Hi-C run (part)                            align_hic
#   analyse    one per unit                                       map + classify + describe (+ finalize)
JOBS = {
    "align-wgs": dict(steps=["prepare", "align_wgs"], per_run="wgs"),
    "contigs": dict(steps=["prepare", "assemble", "filter", "index"], per_run=None),
    "align-hic": dict(steps=["align_hic"], per_run="hic"),
    "analyse": dict(steps=["map", "classify", "describe"], per_run=None),
}
JOB_ORDER = ["align-wgs", "contigs", "align-hic", "analyse"]

DEFAULTS = {
    "threads": 8,
    "keep_tmp": False,
    # bulky intermediates (Logan contigs, read bins, assemblies, Hi-C BAM/pairs, .mcool) are written to
    # <tmp_dir>/kontiguity_<outdir name>_<hash>/ instead of the output tree; '$VAR' allowed
    "tmp_dir": None,
    # delete them as soon as no later step needs them (read bins, pairs; .mcool after describe)
    "no_tmp": False,
    # ---------------------------------------------------------------- reference
    "reference": {
        # ENA sequence types kept in the reference (others are dropped)
        "sequence_types": ["chromosome", "organelle", "unlocalized", "unplaced", "scaffold", "contig"],
        "wget_tries": 5,
        "wget_timeout": 120,
        # the ENA FASTA of an assembly is made on the fly (no size known): a download cut early is only seen
        # when its gzip stream is checked; it is then done again, up to download_attempts times
        "download_attempts": 5,
    },
    # ---------------------------------------------------------------- reads
    "reads": {
        # auto: ENA fastq.gz (aria2c); runs that ENA does not serve: fasterq-dump (sra-tools)
        "source": "auto",
        # a run with more bases than this is aligned in several jobs ("parts": read i goes to part i % n,
        # each part reads the downloaded run and aligns its share), so that every job stays well under 24 h
        "max_gb_per_job": 200,
    },
    # ---------------------------------------------------------------- read downloads (aria2c, fasterq-dump)
    "download": {
        "connections": 8,                # aria2c -x / -s (one after a bad resume of the server)
        "attempts": 5,                   # aria2c runs per file (each resumes the previous one)
        "tries": 20,                     # aria2c --max-tries (reconnections inside one run)
        "retry_wait": 30,                # s
        "timeout": 120,                  # s
        "lowest_speed": "10K",           # a connection slower than this is dropped and opened again
        "keep": False,                   # keep the downloaded reads once no step needs them
    },
    # ---------------------------------------------------------------- Logan
    "logan": {
        "enabled": True,
        # if Logan has contigs for a WGS run, its reads are not aligned at all
        "skip_reads_if_available": True,
        "url": "https://s3.amazonaws.com/logan-pub/c/{acc}/{acc}.contigs.fa.zst",
    },
    # ---------------------------------------------------------------- read alignment (minimap2)
    "align": {
        # minimap2 presets: short reads (WGS read bin, Hi-C) -x sr; long reads map-hifi / map-pb / map-ont
        "presets": {"short": "sr", "hifi": "map-hifi", "clr": "map-pb", "ont": "map-ont"},
        "minimap2_opts": "",             # added to every minimap2 command
        # Hi-C: reads cut at their first ligation junction (5' part = their own restriction fragment);
        # mates aligned separately (single-end), as hicstuff does; protocols without junction motif (dnase,
        # mnase: Omni-C, Micro-C) are aligned uncut
        "hic_trim": True,
        "hic_trim_min_len": 20,
        "min_mapq": 10,                  # hicstuff -q
        # long reads: unmapped reads and reads with less than 50 % of their length aligned (a read spanning
        # a sequence absent from the reference is clipped) go to the read bin
        "long_read_max_aligned": 0.5,
    },
    # ---------------------------------------------------------------- retrieve (assembly)
    "retrieve": {
        "assembler_short": "megahit",     # megahit
        "assembler_long": "flye",         # flye (metagenome mode, reports circular contigs)
        "megahit_opts": "",
        "flye_opts": "--min-overlap 1000",   # Flye picks a min overlap close to the read N90 otherwise: too strict for read bins
        "min_contig_len": 1000,
        "read_circles": True,             # HiFi: circles detected as tandem copies inside reads
        "read_circle_min_len": 1000,
    },
    # ---------------------------------------------------------------- filter
    "filter": {
        "min_contig_len": 1000,
        "max_contig_len": 2_000_000,
        # a contig is kept as 'new' if less than max_ref_cov of its length aligns to the
        # reference with at least min_identity
        "max_ref_cov": 0.5,
        "min_identity": 0.90,
        "minimap2_preset": "asm20",
        "dedup": True,
        "dedup_cov": 0.95,
        "dedup_identity": 0.95,
        "circularity_min_overlap": 20,
        "circularity_max_overlap": 300,
        "circularity_max_mismatch": 0.02,
    },
    # ---------------------------------------------------------------- map (hicstuff + cooler)
    "map": {
        "enzymes": "auto",               # auto = from the Hi-C protocol (Arima -> DpnII,HinfI)
        "filter_events": False,          # hicstuff --filter (removes intra-contig contacts of small contigs!)
        "duplicates": True,              # hicstuff --duplicates
        "resolutions": [5000, 10000, 50000, 100000],
        "balance": True,
        # keep the .mcool in the results (also with --tmp-dir / --no-tmp); False: with --tmp-dir it is
        # written to the temporary space, and --no-tmp deletes it after 'describe'
        "keep_mcool": True,
        "distance_law": True,            # hicstuff distance law, on the first pairs of the first run
        "distance_law_pairs": 5_000_000,
        "sort_memory": "8G",             # GNU sort buffer (pairs)
    },
    # ---------------------------------------------------------------- classify
    "classify": {
        "resolution": 5000,
        "model": "builtin",
        "host_min_len": 100_000,
        "host_types": ["chromosome"],
        "min_depth": 5000,               # trans contacts below which a profile is not evaluable
        "threshold": 0.5,
        "min_effect": 0.30,              # minimal signal amplitude (weakest known positive: 0.35)
        "min_intra": 0.005,
        "max_intra": 0.5,                # organelle-like above this intra share ONLY when no organelle is in the map
        # organelle background (kontiguity.classification.localisation): the sequences typed 'organelle'
        "organelle_background": True,
        "min_organelle_separation": 0.5,  # log2; chromosomes closer than this to the organelle: not used
        "min_bg_excess_rel": 0.25,       # NUCLEAR_UNANCHORED: >= this fraction of the chromosomes' level above the organelle
        "nuclear_unanchored": True,      # call NUCLEAR_UNANCHORED (see classify)
        "community_small": 300_000,      # communities smaller than this are 'molecules'
        "community_frac": 0.2,           # >= this share of contacts with other contigs of a big community -> genome piece
        "cis_frac": 0.10,                # >= this share of contacts in one 25-kb host window -> cis-anchored fragment
        # signal concentrated on one chromosome -> CHROMOSOMAL_FRAGMENT (known plasmids: <= 0.26 and <= 1.4)
        "max_chrom_share": 0.4,          # share of the excess contacts on the best chromosome
        "max_chrom_oe": 2.0,             # obs/exp of the best chromosome / median of the chromosomes
        # one strong peak on (nearly) every chromosome -> CENTROMERE_LIKE (pRS416: 1.0 and 0.41-0.53;
        # known plasmids: peak share <= 0.22)
        "centro_peak_frac": 0.75,        # share of the chromosomes with a strong 25-kb peak
        "centro_peak_share": 0.3,        # share of the excess in these peaks
        # copy number: plasmids are expected in many copies (known: 9-120 from Hi-C); below -> WEAK_SIGNAL.
        # From the WGS coverage when known (relative_copy_number), otherwise from the Hi-C coverage.
        "min_copies": 5.0,
        "min_copy_contacts": 500,        # fewer Hi-C contacts: no Hi-C copy-number estimate
        "n_null": 8,
        # palindromes (kontiguity.palindromes): sequences followed, after a spacer of 0 to max_spacer bp, by their
        # reverse complement, perfect arms >= min_arm bp. Reported only (columns palindrome*), no effect on the call.
        "palindromes": True,
        "palindrome_min_arm": 10,
        "palindrome_max_spacer": 100,
        # also score each molecule (several contigs of one small Hi-C community) on their pooled contacts
        "molecules": True,
        "contig_files": False,           # one JSON file per contig (thousands of files: off; the report has it all)
        "plots": "candidates",           # none | candidates | all
        "include_reference_scaffolds": True,
        "seed": 0,
    },
    # ---------------------------------------------------------------- finalize
    # end of a species (kontiguity.finalize): keep the essentials in <species>/, one log, delete <species>/work/
    "finalize": {
        "enabled": True,
        "keep_work": False,              # --keep-work: keep the intermediate files (read bins, assemblies, pairs)
    },
    # ---------------------------------------------------------------- describe
    "describe": {
        "known": None,                   # FASTA of known sequences (e.g. 2-micron) to look for among the contigs
        "plots": True,                   # descriptive figures (kontiguity.describe_plots)
        "contigs": "candidates",         # candidates (every contig scored by the classifier) | strong | all
        "max_contigs": 200,              # figures for at most this many contigs, best first (0 = no limit)
        "binnings": [10000],             # resolution(s) of the figures
        "formats": ["png"],
        "mini": True,                    # mini contact matrices
        "self_map_resolution": None,     # contact map of the contig: finest resolution of the .mcool (or this one)
        "centromeres": True,             # centromere pileup (4C-like) of every contig
        "centromeres_bed": None,         # --centromeres: BED of the centromeres (replaces the detection)
        "centromere_resolution": None,   # fine pass resolution (None: finest >= coarse / 5; coarse: <= 2000 host bins)
        "centromere_min_support": 0.5,   # keep a centromere with a cross-validated support >= this share of the partners
        "centromere_max_p": 0.01,        # ... and a partner-alignment permutation p-value <= this
        "centromere_permutations": 200,  # permutations of that test
        "centromere_window": 200000,     # pileup: +- this around every centromere
    },
    # ---------------------------------------------------------------- workflow (external job manager)
    # resources of every job, written into the Snakemake workflow (kontiguity workflow); the job manager
    # (Snakemake + its SLURM executor) submits the jobs, at most max_jobs at a time
    "workflow": {
        "max_jobs": 20,
        "resources": {
            "align-wgs": {"threads": 16, "mem_gb": 32, "hours": 24},
            "contigs":   {"threads": 16, "mem_gb": 64, "hours": 24},
            "align-hic": {"threads": 16, "mem_gb": 32, "hours": 24},
            "analyse":   {"threads": 8,  "mem_gb": 64, "hours": 24},
        },
    },
    # ---------------------------------------------------------------- remote services
    "urls": {
        "ena_filereport": ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run"
                           "&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes,library_layout,instrument_platform,"
                           "read_count,base_count&format=tsv"),
        "ena_fasta": "https://www.ebi.ac.uk/ena/browser/api/fasta/{acc}?download=true&gzip=true",
        "ncbi_genomes": "https://ftp.ncbi.nlm.nih.gov/genomes/all",     # assemblies that ENA does not serve
        "dtol": "https://portal.darwintreeoflife.org/api/data_portal",
    },
}

CONFIG_NAME = "kontiguity_config.yaml"


def deep_update(base, new):
    for k, v in (new or {}).items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            deep_update(base[k], v)
        elif v is not None:
            base[k] = v
    return base


# options of kontiguity < 0.6 (SLURM submission, read download and chunks, bowtie2 / hicstuff mapping
# modes): dropped from saved configurations, the new defaults apply
_REMOVED = {None: ("slurm", "chunks", "load"),
            "retrieve": ("aligner", "long_read_max_aligned"),
            "map": ("aligner", "mapping", "min_mapq", "sort_memory_chunks"),
            "reads": ("curl_retries",),                              # 0.6: streams -> downloads (0.7)
            "align": ("wgs_preset", "hic_preset", "hic_preset_no_motif", "gpu", "long_read_preset")}  # sralign


def _migrate(saved):
    saved = saved or {}
    for sect, keys in _REMOVED.items():
        d = saved if sect is None else (saved.get(sect) or {})
        for k in keys:
            d.pop(k, None)
    cl = saved.get("classify") or {}
    if cl.get("min_depth") == 500:          # default of kontiguity < 0.5 (now 5000)
        del cl["min_depth"]
    for k in ("stb", "stb_evalue", "stb_min_copies", "stb_denovo", "known", "known_db", "known_min_bits",
              "known_max_evalue"):           # sequence analyses removed in 0.5 (only palindromes are left)
        cl.pop(k, None)
    return saved


def job_resources(cfg, job):
    """threads / mem_gb / hours of a job of the workflow."""
    r = dict(DEFAULTS["workflow"]["resources"][job])
    r.update((cfg.get("workflow", {}).get("resources", {}) or {}).get(job) or {})
    return r


class ConfigError(ValueError):
    pass


def load_config(outdir, user_config=None, overrides=None):
    cfg = copy.deepcopy(DEFAULTS)
    saved = os.path.join(outdir, CONFIG_NAME)
    if os.path.isfile(saved):
        try:
            with open(saved) as fh:
                deep_update(cfg, _migrate(yaml.safe_load(fh) or {}))
        except (yaml.YAMLError, UnicodeDecodeError, AttributeError) as e:
            raise ConfigError(
                f"{saved} is corrupted ({str(e).splitlines()[0]}). Delete it and run your command again with all "
                f"its options: it is rewritten from them.") from None
    if user_config:
        with open(user_config) as fh:
            deep_update(cfg, _migrate(yaml.safe_load(fh) or {}))
    deep_update(cfg, overrides or {})
    return cfg


def save_config(outdir, cfg):
    from kontiguity.utils.runner import atomic_write
    atomic_write(os.path.join(outdir, CONFIG_NAME), yaml.safe_dump(cfg, sort_keys=False))
