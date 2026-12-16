# Kontiguity

Kontiguity finds **extrachromosomal DNA molecules in eukaryotic genomic datasets** (plasmids first of all) and
classifies them from their **Hi-C contact signal**.

For every (species, reference assembly) pair it:

1. gathers candidate contigs, either from **Logan** (assemblies of the whole SRA) or, when Logan does not
   have the run, by assembling the WGS reads that do **not** align on the reference (the "read bin"); the
   reads are downloaded once from ENA (**aria2c**, MD5 checked) and aligned with **minimap2**;
2. re-aligns these contigs on the reference and keeps those that do not match it;
3. builds a **new reference** (reference + kept contigs);
4. maps the **Hi-C** reads on this new reference: downloaded, cut at their ligation junction, aligned with
   minimap2, then hicstuff from the BAM files and cooler;
5. **classifies** the contact profile of every contig with a model trained on the natural eukaryotic
   plasmids whose behaviour is known (2-micron of *S. cerevisiae*, its *Lachancea* relative, Ddp5 of
   *D. discoideum*: they hitchhike on silent chromosome regions, Girard et al. 2025);
6. **describes** the recovered contigs: one table of all of them, the search of known sequences (`--known`,
   e.g. "is the 2-micron plasmid among my contigs?") and the kontiguity descriptive Hi-C figures.

Datasets can come from the **Darwin Tree of Life** portal (species with an assembly, Hi-C and WGS runs), from
a table using the DToL headers, or from accessions / local files given on the command line. `kontiguity run`
runs everything on one machine; on a cluster, `kontiguity workflow` writes a **Snakemake** workflow that runs
the same jobs (one per read run to align, two per species otherwise) with at most N jobs at once.

---

## Contents
1. [Installation](#installation)
2. [Quick start](#quick-start)
3. [Input formats](#input-formats) ← read this first
4. [Commands](#commands)
5. [Output tree](#output-tree)
6. [The per-contig report](#the-per-contig-report)
7. [Logan](#logan)
8. [Jobs, workflow and clusters](#jobs-workflow-and-clusters)
9. [Configuration and defaults](#configuration-and-defaults)
10. [The classifier](#the-classifier)
11. [Tests](#tests)
12. [Changes from 0.0.x](#changes-from-00x)

---

## Installation

Kontiguity drives external programs. The simplest is the provided conda environment:

```bash
git clone https://github.com/Mae-4815162342/kontiguity.git
cd kontiguity
conda env create -f environment.yml        # aria2, sra-tools, minimap2, samtools, megahit, flye,
conda activate kontiguity                  # hicstuff, cooler, snakemake + SLURM executor, zstd...
pip install -e .                           # or: pip install kontiguity
kontiguity --help
```

| Program | Used by | For |
|---|---|---|
| `aria2c` (aria2) | align_wgs, align_hic | downloads of the ENA fastq.gz (several connections, resumed, MD5 checked) |
| `fasterq-dump` (sra-tools ≥ 3) | align_wgs, align_hic | only for runs that ENA does not serve |
| `minimap2`, `samtools` | align_wgs, index, align_hic, filter, describe | every alignment (`-x sr` short reads and Hi-C, `map-hifi` / `map-pb` / `map-ont` long reads, contigs), read bins |
| `mawk` (any `awk` works), `pigz` (optional) | align_wgs, align_hic | part selection, cut at the ligation junctions |
| `megahit` | assemble | short-read assembly |
| `flye` ≥ 2.9 | assemble | long-read assembly (HiFi, CLR, ONT) |
| `hicstuff` ≥ 3.2.5, `cooler` | align_hic, map | Hi-C pairs from the BAM files, .mcool |
| `wget`, `zstd` | prepare, assemble | ENA reference, Logan contigs |
| `snakemake` ≥ 8 + `snakemake-executor-plugin-slurm` | clusters | external job manager (`kontiguity workflow`) |

A step only checks the programs it needs, and fails with a clear message if one is missing.

---

## Quick start

```bash
# 1. Darwin Tree of Life on a SLURM cluster: sample table, workflow, then Snakemake submits the jobs
kontiguity species --database dtol -o dtol.tsv --primary-only      # = kontiguity dtol
#    or any clade from ENA / SRA, e.g. the 20 best-documented amoebae:
#    kontiguity species --database ena --clade Amoebozoa --max-species 20 -o amoebae.tsv
kontiguity workflow -o results --table dtol.tsv --tmp-dir '$SCRATCH/kontiguity' --no-tmp \
    --slurm-partition common --max-jobs 20
snakemake -s results/workflow/Snakefile --configfile results/workflow/config.yaml \
    --profile results/workflow/profiles/slurm          # from a login node, in tmux/screen

# 2. your own table (same headers, see below), on this machine with 16 threads
kontiguity run -o results --table my_samples.tsv -t 16

# 3. accessions directly
kontiguity run -o results -n "Vespula vulgaris" -r GCA_905475345.1 \
    --wgs ERR6635597 --hic ERR6054674,ERR6054675 --hic-protocol "Arima v2"

# 4. local files
kontiguity run -o results -n "My species" -r genome.fa --chroms genome_chromosomes.csv \
    --wgs reads_R1.fq.gz:reads_R2.fq.gz --hic hic_R1.fq.gz:hic_R2.fq.gz

# 5. local files, all-in-one script: installs the conda environment, checks the reads / programs / disk /
#    memory, writes the sequence table (organelles from the FASTA headers or --mito), runs and resumes
bash examples/run_local.sh -n "My species" -r genome.fa --wgs reads_R1.fq.gz:reads_R2.fq.gz \
    --hic hic_R1.fq.gz:hic_R2.fq.gz --hic-protocol "Arima v2" --mito chrM -o results   # --check-only first

# follow the progress, then read the reports
kontiguity status -o results
cat results/strong_candidates.tsv             # every strong candidate; per species: results/<Species>/<Species>.classification.tsv
```

---

## Input formats

Every command (`run`, `workflow`, `plan`, `classify`, `describe`) accepts the **same input options**.
They are given once: the normalized sample table is saved as `<outdir>/samples.tsv`, and later commands on
the same `--outdir` reuse it without any input option. Use `--unit` to restrict a command to some units.

**Unit.** The analysis unit is one *(species, reference assembly)* pair, named `Species_name/REF`
(e.g. `Vespula_vulgaris/GCA_905475345.1`). Reads and Logan contigs belong to the species and are shared by
all its references; one species with three assemblies gives three units and three new references.

### 1. Direct identifiers

| Option | Value | Example |
|---|---|---|
| `-n, --name` | species / experiment name (spaces allowed, replaced by `_` in paths) | `-n "Vespula vulgaris"` |
| `-r, --ref` | assembly accession(s) fetched from ENA **or** FASTA path(s); several comma-separated (one unit each) | `-r GCA_905475345.1,GCA_905475355.1` |
| `--wgs` | WGS ("assembly") runs: SRA/ENA run accessions (`SRR…`, `ERR…`, `DRR…`) **or** local FASTQ. Runs are comma-separated; the two files of a paired local run are joined by `:` | `--wgs ERR6688535,ERR6939243`<br>`--wgs a_R1.fq.gz:a_R2.fq.gz,long.fq.gz` |
| `--hic` | Hi-C runs, same syntax (Hi-C must be paired) | `--hic ERR6054674` or `--hic h_R1.fq.gz:h_R2.fq.gz` |
| `--wgs-tech` | technology of the `--wgs` runs: `hifi`, `clr`, `ont`, `short` or `auto`; one value per run, or one for all | `--wgs-tech short,hifi` |
| `--hic-protocol` | Hi-C library protocol, used to choose the restriction enzymes | `--hic-protocol "Arima v2"` |
| `--chroms` | sequence table of a **local** reference (see 3) | `--chroms chromosomes.csv` |

`auto` technology: paired runs are short reads; for local single-end files the mean read length decides
(> 1 kb: HiFi). For DToL/ENA runs the technology comes from the protocol/platform columns.

### 2. Sample table (`--table`, Darwin Tree of Life headers)

CSV or TSV (`.tsv`/`.txt` → tab-separated). This is exactly what `kontiguity dtol` writes.

| Column | Required | Content |
|---|---|---|
| `name` | **yes** | species name |
| `ref` | **yes** | assembly accession or FASTA path (several: `;`) |
| `wgs` | **yes** for retrieve | WGS run accession(s) or local FASTQ, several separated by `;` (paired local files: `R1:R2`) |
| `hic` | **yes** for map | Hi-C run accession(s) or local paired FASTQ (`R1:R2`), several separated by `;` |
| `layout_WGS` | no | `PAIRED` / `SINGLE`, one per WGS run (`;`) |
| `protocol_WGS` | no | e.g. `PacBio - HiFi`, `Chromium genome`, one per run: gives the technology |
| `platform_WGS` | no | e.g. `PACBIO_SMRT Sequel II`, `ILLUMINA`: also used for the technology |
| `wgs_tech` | no | explicit technology per run (`hifi;short`), overrides protocol/platform |
| `layout_Hi-C`, `protocol_Hi-C` | no | e.g. `PAIRED`, `Hi-C - Arima v2`: gives the enzymes |
| `enzymes` | no | explicit hicstuff enzymes for the row (`DpnII,HinfI`, `dnase`, …) |
| `chroms` | no | sequence table of a local reference (see 3) |
| `project_id_WGS`, `project_id_Hi-C`, `assembly_name`, `tax_id` | no | informative only |

Two layouts are accepted:

* **one row per (species, assembly)** with `;`-separated runs (what `kontiguity dtol` writes):
  ```
  name	ref	wgs	layout_WGS	protocol_WGS	hic	layout_Hi-C	protocol_Hi-C
  Hydraecia micacea	GCA_914767645.1	ERR6688535;ERR6939243	PAIRED;SINGLE	Chromium genome;PacBio - HiFi	ERR6688534	PAIRED	Hi-C - Arima v2
  ```
* **one row per WGS × Hi-C combination** (the format of kontiguity 0.0.x, e.g. `tests/data/test_dataset.csv`):
  rows sharing `name` and `ref` are merged (union of the runs). Older tables where `wgs`/`hic` hold study
  accessions and the runs are in `run_acession_WGS`/`run_acession_Hi-C` are also understood.

Unknown columns are ignored, so a table exported from the DToL portal can be used after renaming its
columns.

### 3. Sequence table of a local reference (`--chroms` or column `chroms`)

Assemblies downloaded from ENA are typed from their FASTA headers
(`>ENA|OX637620|OX637620.1 … genome assembly, chromosome: 1`). For a **local** FASTA, give a CSV/TSV:

```
id,sequence_type,sequence_name
NC_001133.9,chromosome,I
NC_001134.8,chromosome,II
NC_001224.1,organelle,mitochondrion
```

`id` is the first word of the FASTA header. `sequence_type` follows ENA: `chromosome`, `organelle`,
`unlocalized`, `unplaced`, `scaffold`, `contig`, `plasmid`. **Chromosomes are the host** against which
contact profiles are computed; every other sequence is a candidate. Without a table, sequences
≥ 100 kb (`--host-min-len`) are taken as chromosomes.

### 4. Your own intermediate files

| Option | Replaces (steps marked done) |
|---|---|
| `--contigs contigs.fa` | the WGS alignments and the assembly: your own assembly / contigs are sorted against the reference |
| `--genome genome.fa` (+ `--chroms`) | everything up to the new reference (prepare, align_wgs, assemble, filter) |
| `--mcool map.mcool` (+ `--chroms`) | everything up to the Hi-C map; contigs = non-chromosome sequences |

```bash
kontiguity classify -o out -n "S. cerevisiae" --mcool S_cerevisiae_contigs.mcool
kontiguity run -o out -n "My species" -r genome.fa --hic h_R1.fq.gz:h_R2.fq.gz --contigs my_contigs.fa
```

---

## Commands

| Command | Does |
|---|---|
| `kontiguity species` | writes a sample table of species with an assembly, a Hi-C run and a WGS run: from the DToL portal or from ENA / SRA (`--database dtol|ena`), for a clade (`--clade`), at most N species (`--max-species`) |
| `kontiguity dtol` | the same from the DToL portal (= `species --database dtol`) |
| `kontiguity run` | every job of every unit, one after the other, on this machine (`--from`, `--to`: range of steps) |
| `kontiguity workflow` | resolves the runs, lists the jobs and writes the Snakemake workflow + SLURM profile (`<outdir>/workflow/`) |
| `kontiguity plan` | resolves the runs (`runs.tsv`: ENA, Logan, parts) and lists the jobs (`jobs.tsv`) for any job manager |
| `kontiguity job NAME -u UNIT [--run R --part K]` | one job: `align-wgs`, `contigs`, `align-hic`, `analyse` (what the workflow runs) |
| `kontiguity classify` | contact-profile classification again (new parameters), or of any `.mcool` (`--mcool`) |
| `kontiguity describe` | tables and descriptive figures again |
| `kontiguity status` | done / running / failed / pending per unit and step (runs aligned: `3/4`), candidates |
| `kontiguity finalize` | keeps the results, one log per species, deletes `work/` (automatic after describe; by hand for older trees) |
| `kontiguity centromeres` | centromeres of the chromosomes of any `.mcool` (`-m map.mcool -o prefix`): table, BED, diagnostic figure |

Steps, in order (each leaves a marker: a job or a run started again resumes where it stopped):
`prepare` (reference) → `align_wgs` (per WGS run) → `assemble` → `filter` → `index` → `align_hic` (per Hi-C
run) → `map` → `classify` → `describe`. See "Jobs, workflow and clusters" for how they are grouped in jobs.

Common options of `run`, `workflow`, `plan`, `classify`, `describe`:

```
-o, --outdir DIR        output directory (required)
input options           --table | -n/-r/--wgs/--hic/--wgs-tech/--hic-protocol/--chroms   (see above)
-u, --unit TEXT         restrict to unit(s) / species (repeatable)
-t, --threads INT       threads [8] (in the workflow: the threads of each job, --res)
--config FILE           YAML overriding any parameter (see Configuration)
--keep-tmp              keep intermediate files (read bins, assemblies, Hi-C pairs)
--tmp-dir DIR           put the bulky files (Logan contigs, read bins, assemblies, Hi-C BAM and pairs, .mcool)
                        in DIR instead of the output tree; '$SCRATCH/x' allowed (see "Disk space")
--no-tmp                delete those files as soon as no later step needs them
--keep-mcool / --no-keep-mcool   keep the .mcool (<Species>/<Species>.mcool) in the results, also with --tmp-dir
                        and --no-tmp [keep]; with --no-keep-mcool it is deleted at the end
--keep-work / --no-keep-work   at the end of a species, keep <Species>/work/ (otherwise deleted by finalize)
--finalize / --no-finalize     finalize the species after describe (default) or not
                        (both are remembered in kontiguity_config.yaml for the next commands; a warning says so)
--force                 redo steps already done (steps are skipped when done, so runs can be resumed)
-v, --verbose           print the log on the terminal too (it is always in <outdir>/logs/kontiguity.log)
```

Step options (accepted by `run`, `workflow` and `plan`):

```
reads     --no-logan  --logan-keep-reads  --logan-url  --max-gb-per-job GB (200)  --refresh
align     --min-mapq (10)  --no-hic-trim  --hic-preset (very-sensitive)  --wgs-preset (sensitive-local)
          --gpu [auto|on|off]
assemble  --min-contig-len  --megahit-opts "..."  --flye-opts "..."
filter    --contigs FILE  --max-ref-cov  --min-identity  --max-contig-len  --no-dedup  --minimap2-preset
map       --genome FILE  --enzymes  --hic-filter  --no-duplicates  --resolutions 5000,10000,...  --no-balance
classify  --mcool FILE  --model  --threshold  --min-depth  --min-effect  --resolution  --host-min-len
          --recovered-only  --contig-files  --plots [none|candidates|all]  --no-molecules  --no-palindromes
describe  --known FASTA  --describe-contigs [candidates|strong|all]  --describe-max N (200, 0 = all)
          --describe-binnings 10000,...  --formats png,pdf  --no-describe-plots
workflow  --max-jobs N (20)  --res job=threads,memGB,hours  --slurm-partition  --slurm-account
          --slurm-qos  --slurm-extra "..."  --setup "module load ..."
species   -o TABLE  --database [dtol|ena|sra|insdc]  --clade NAME|TAXID  --max-species N  --max-runs N
          --species REGEX  --ref-policy [best|latest|all|annotated]  --primary-only  --wgs-tech hifi,short,...
dtol      -o TABLE  --clade NAME|TAXID  --max-species N  --species REGEX  --ref-policy [all|latest|annotated]
          --primary-only  --wgs-tech hifi,short,...  --max-records N  --save-json F  --from-json F
```

**Choosing the species: `kontiguity species`.** Three options choose them:

* `--database`: `dtol` (the Darwin Tree of Life portal, the default) or `ena` (`sra`, `insdc` are the same):
  every public run and assembly of the INSDC archives — ENA mirrors the NCBI SRA and DDBJ, so this is the
  SRA too — for the clades that the DToL does not sample (amoebae, yeasts...);
* `--clade`: a name (`Amoebozoa`, `Saccharomycotina`, `Dictyostelium`...) or an NCBI taxonomy id; resolved
  with the ENA taxonomy (required with `ena`; with `dtol`, the portal species are kept by their lineage);
* `--max-species N`: at most N species (0: all, e.g. to explore a whole clade).

With `--database ena`, kontiguity lists every Hi-C run and every assembly of the clade, groups strains and
subspecies under their species (first two words of the name), and takes the species having both in this
order: an assembly at the chromosome level (or complete) first, then the most Hi-C data; it then looks for
their WGS (or WGA) runs, until N species have the three. A model species has thousands of runs and
assemblies, so per species it keeps at most `--max-runs` (4) Hi-C runs and as many WGS runs — the largest,
WGS runs of the same samples or studies as the Hi-C runs first — and one assembly (`--ref-policy best`: the
highest assembly level, then the oldest accession, usually the community reference; `latest`: the newest;
`all`). The table has the columns of the DToL table and is used the same way (`--table`).

```bash
kontiguity species --database ena --clade Amoebozoa --max-species 10 -o amoebae.tsv
kontiguity species --database ena --clade Saccharomycotina --max-species 30 --max-runs 2 -o yeasts.tsv
kontiguity species --database dtol --clade Lepidoptera --max-species 50 -o moths.tsv
```

`kontiguity dtol` keeps the species having at least one assembly, one Hi-C run and one WGS run, and writes
one row per (species, assembly): by default **every assembly** of a species becomes a reference
(`--ref-policy latest|annotated` to restrict, `--primary-only` to drop alternate haplotypes). `--save-json`
keeps the raw portal answer and `--from-json` rebuilds a table from it offline (e.g. on a cluster without
internet access).

---

## Output tree

What is kept at the end of a species is small and flat; everything else lives in `<species>/work/` while the
species runs and is deleted by the final **finalize** step (automatic after `describe`; `--keep-work` keeps it,
`--no-finalize` skips the step).

**Running classify / describe again on a finalized species** works without `work/`: the files they need are
rebuilt from the results (reference and contigs FASTA, sequence table, contig table, classification, link to
the `.mcool`), then the species is finalized again. Running `classify` alone updates the classification table
and the profiles of `<Species>/` right away, and marks `describe` as *stale* (`kontiguity status`: `stale
(redo)`): the figures of `figures/describe/` are those of the previous classification until `describe` (or
`run`, which does both) is run — no `--force` needed. Figures of an earlier run are replaced, not mixed with
the new ones.

```
<outdir>/
├── samples.tsv                     normalized sample table (one row per species x reference)
├── runs.tsv                        every read run: source (local / ENA / fastq-dump), bases, parts, Logan
├── jobs.tsv                        every job: dependencies and resources (kontiguity plan / workflow)
├── kontiguity_config.yaml          effective parameters (reused by later commands and by every job)
├── species_summary.tsv             one row per finalized species: number of contigs per call, molecules
├── strong_candidates.tsv           every STRONG_CANDIDATE of every finalized species
├── logs/kontiguity.log             log of every command (all species)
├── workflow/                       Snakefile, config.yaml, profiles/{slurm,local}/, flags/ and logs/ of the jobs
└── <Species_name>/                 ── RESULTS: what you keep and share ──
    ├── <Species>.log               every log of the species in step order: kontiguity messages, commands and
    │                               tool outputs of every step and run alignment
    ├── <Species>.reference.fa      reference used (sequences renamed to their accession)
    ├── <Species>.contigs.fa        recovered contigs (ktg_00001, ktg_00002, …, longest first)
    ├── <Species>.contigs.tsv       one row per recovered contig: origin, length, GC, coverage, copy number,
    │                               circularity, similarity to the reference, call
    ├── <Species>.mcool             Hi-C map on reference + contigs, resolutions 5, 10, 50, 100 kb (--no-keep-mcool: not kept)
    ├── <Species>.classification.tsv ← ONE ROW PER CANDIDATE: call, model score, features, copies, signal
    │                               variance, palindromes, and the paths of its figures (see "The per-contig report")
    ├── <Species>.known_hits.tsv    (describe --known) matches of the known sequences
    ├── <Species>.centromeres.tsv|.bed|.png  centromeres detected from the Hi-C map (position, 95 % interval,
    │                               support, p-value) and the diagnostic figure of the detection
    ├── figures/
    │   ├── profiles/<id>.png       trans-contact profile vs null envelope (strong / weak / QC-fail candidates)
    │   └── describe/<rank>_<contig>.<bin>.summary.png   one figure per candidate, best first
    ├── .kontiguity/                small bookkeeping: step markers, chromosome tables, statistics (needed to
    │                               resume and to re-run classify / describe; do not delete)
    └── work/                       intermediate files, deleted by finalize:
        ├── logan/
        └── <REF>/  reference/ retrieve/ (unmapped/: read bins) contigs/ (genome.fa = reference + contigs)
                    hic/ (hicstuff/: index, fragments, pairs/) classification/ describe/
                    logs/<step>[.<run>[.part<k>]].log
```

When a species has several references, the result files are named `<Species>.<REF>.*` and the figures go to
`figures/<REF>/`. With `--tmp-dir`, `work/logan`, the read bins, the assemblies, the Hi-C files and the
`.mcool` are in the temporary space until finalize (see "Disk space"); finalize deletes the species' files
there too.

**Sharing results**: copy `<outdir>/species_summary.tsv`, `strong_candidates.tsv` and the `<Species>/` folders
(about 10–30 files per species plus one figure per described candidate).

**Re-running after finalize**: `classify` and `describe` rebuild what they need from the kept files (the
`.mcool`, the reference and the contigs), so `kontiguity classify -o results --force` works on a finalized
species; earlier steps download their reads again. The species is finalized again at the end.

**Output trees of kontiguity < 0.4** (results in `<Species>/<REF>/`, markers in `.status/`) are still read.
Convert them, and delete their intermediate files, with:

```bash
kontiguity finalize -o results --dry-run        # what would be done, species by species
kontiguity finalize -o results                  # every species whose describe step is done
kontiguity finalize -o results --keep-work      # only export the results and the log
kontiguity finalize -o results -s Species_name --force   # also a species not described yet (work/ kept)
```

---

## The per-contig report

`<Species>.classification.tsv` (in the work tree: `classification/contigs_report.tsv`; one JSON file per
contig with `--contig-files`) gives, for every candidate:

| Field | Meaning |
|---|---|
| `call` | **STRONG_CANDIDATE**, WEAK_SIGNAL, NUCLEAR_UNANCHORED, QC_FAIL, CENTROMERE_LIKE, OTHER, CHROMOSOMAL_FRAGMENT, OTHER_GENOME, NOT_EVALUABLE (see below) |
| `p_hitchhiker` | classifier probability of a 2-micron / Ddp5-like contact profile |
| `origin` | `logan_<RUN>`, `megahit_short`, `flye_hifi`, `readcircle_hifi`, `user`, or `reference` (scaffolds/organelles of the assembly) |
| `sequence_type`, `length`, `gc` | |
| `coverage`, `coverage_type` | Logan mean k-mer abundance (`ka`), Flye read depth, MEGAHIT k-mer multiplicity, or copies seen in reads |
| `relative_copy_number` | contig coverage / host coverage of the same source (Logan: median `ka` of the contigs matching the genome; reads: mapped bases / genome size). Approximate. |
| `copies_hic` | Hi-C contacts per bp of the molecule / contacts per bp of the host chromosomes (2-micron 9–58, Ddp5 44–123, pRS416 1.5–3, chromosomal contigs ~1) |
| `estimated_copies`, `copies_source` | copy number used by the calls: `relative_copy_number` (WGS) when known, otherwise `copies_hic` |
| `chrom_top_share`, `chrom_max_oe` | share of the excess contacts on the best chromosome, and its obs/exp relative to the median chromosome (known plasmids ≤ 0.26 and ≤ 1.4; pieces of a chromosome ~0.8 and ~10) |
| `chrom_peak_share`, `frac_chrom_peaks` | share of the excess in the best 25-kb window of each chromosome, and share of the chromosomes where that window is a strong peak (centromere-like profiles: ≥ 0.4 and ~1; known plasmids ≤ 0.22) |
| `circular`, `circular_evidence` | Logan graph self-loop, Flye circular contig, tandem copies in HiFi reads, or end self-overlap (trimmed) |
| `ref_cov_fraction`, `ref_best_hit` | part of the contig aligned on the reference, best reference sequence |
| `hic_trans_contacts` | Hi-C contacts of the contig with the host chromosomes |
| `molecule`, `molecule_n_contigs` | contigs of the same molecule (small Hi-C community without host chromosome) |
| `signal_variance` | variance of the 50-kb smoothed log2 obs/exp trans profile (the profile of the figures); includes the Poisson noise, `effect_size` is the noise-corrected amplitude |
| `intra_fraction` | share of intra-molecule contacts (known molecules: 2–61 %; depends on the digestion, not a localisation criterion when an organelle is in the map) |
| `localisation` | `nuclear`, `organelle-like`, `undetermined`, `no organelle` (no organelle in the map), `organelle (reference)` — see *Organelle background* |
| `level_chromosomes` | contacts with the chromosomes / product of coverages, log2 (scale of the mini matrix) |
| `bg_excess`, `bg_excess_rel` | `level_chromosomes` minus the level of the organelle (background); relative: 1 = like the chromosomes, 0 = like the organelle |
| `organelle_affinity`, `_lo`, `_hi` | log2 share organelle / chromosomes of the trans contacts, minus that of the chromosomes (0 = like the chromosomes, > 0 = closer to the organelle), 95 % bounds; independent of the self contacts |
| `organelle_contacts` | contacts with the organelle(s) |
| `effect_size` | amplitude of the signal beyond Poisson noise (known plasmids 0.35–0.71) |
| `autocorr1` | spatial autocorrelation of the profile (real hotspots span several bins) |
| `community`, `community_bp`, `community_has_host`, `community_contact_share` | Louvain community of the contig |
| `best_host_window` | host locus most contacted (for fragments: where they belong) |
| `flags` | QC messages |
| `f_*` | the 12 features given to the classifier |
| `palindromes`, `palindromes_expected`, `palindrome_mean_len`, `palindrome_max_len` | palindromes of the contig (see below): number, number expected by chance for its length and base composition, mean and maximal length (bp) |
| `describe_figure`, `profile_figure` | figures of the contig in `figures/` (results table only) |

**Calls**

| Call | Rule |
|---|---|
| `STRONG_CANDIDATE` | p > 0.5, amplitude ≥ 0.30, ≥ 0.5 % intra-contacts, not organelle-like (organelle affinity; intra-contacts ≤ 50 % only without organelle in the map or when the localisation is undetermined), not an annotated organelle, ≥ 5 estimated copies (`--min-copies`; flag *copy number unknown* when it cannot be estimated) |
| `WEAK_SIGNAL` | p > 0.5 but amplitude < 0.30 (e.g. organelles, rDNA episome of *E. histolytica*) or fewer than 5 copies |
| `NUCLEAR_UNANCHORED` | p ≤ 0.5 (profile unlike the 2-micron / Ddp5 training set) but: localisation `nuclear`, ≥ 0.25 of the chromosomes' level above the organelle (`bg_excess_rel`), ≥ 5 copies, ≥ 5,000 trans contacts, and none of the calls below (not anchored on a chromosome, not centromere-like, not in a Mb-scale community). Needs an organelle in the map. **Second tier, to examine**: not in `strong_candidates.tsv`; in the model species it also catches the rDNA scaffold and a few repeat-like contigs of *D. discoideum* (6–72 copies) |
| `QC_FAIL` | p > 0.5 but no intra-contig contacts, organelle-like, or annotated organelle |
| `CENTROMERE_LIKE` | one strong 25-kb peak (z > 5, obs/exp > 3) on ≥ 75 % of the chromosomes holding ≥ 30 % of the excess contacts: centromeric repeats, CEN plasmids such as pRS416 (`--centro-peak-frac`, `--centro-peak-share`) |
| `OTHER` | p ≤ 0.5 |
| `CHROMOSOMAL_FRAGMENT` | ≥ 10 % of contacts in one 25-kb host window (missing piece of a chromosome), signal concentrated on one chromosome (≥ 40 % of the excess and ×2 enrichment over the other chromosomes: `--max-chrom-share`, `--max-chrom-oe`), or contig inside a Mb-scale Hi-C community holding host chromosomes |
| `OTHER_GENOME` | contig inside a Mb-scale community without host chromosome (endosymbiont, contaminant) |
| `NOT_EVALUABLE` | < 5,000 trans contacts (`--min-depth`; flag *no contact with the host genome* when there is none at all) |

**Organelle background** (`kontiguity.classification.localisation`). The sequences typed `organelle` in the
reference (mitochondrion, plastid) are the background: their contacts with the chromosomes are random
ligations. On the scale of the mini matrix (contacts / product of coverages, log2):

* `bg_excess` = level of the contig with the chromosomes − level of the organelle with the chromosomes.
  A nuclear sequence is above the background. This level still contains the self contacts of the contig
  (they are in its coverage), so it is not used alone;
* `organelle_affinity` = log2 [contacts with the organelle / coverage of the organelle] − log2 [contacts with
  the chromosomes / coverage of the chromosomes], minus the same value for the chromosomes (median). The
  coverage of the contig — and so its self contacts — cancels out. 0 = shares its trans contacts like the
  chromosomes; the organelle is at +separation, separation = how far the chromosomes are from the organelle
  (log2: *S. cerevisiae* 2.5–3.2, *D. discoideum* 2.6–7.4, *R. tricholoma* 1.2). 95 % bounds: Clopper-Pearson
  interval of the share of the organelle among the trans contacts of the contig;
* `localisation`: `nuclear` if the upper bound < separation / 2, `organelle-like` if the lower bound >
  separation / 2, `undetermined` otherwise or when the separation is < 0.5 (setting `classify.min_organelle_separation`;
  e.g. the pRS416 maps, 0.4). Without organelle in the map (or undetermined), organelle-like = intra-contacts >
  50 % as before.

**Molecules.** The fragments of one molecule (a plasmid split into several contigs) are grouped by Hi-C
community detection: Louvain communities on the graph of all sequences, whose edges are the contacts between
two sequences (pairs with ≥ 5 contacts) divided by the square root of the product of their total contacts.
A community smaller than `community_small` (300 kb) that holds no host chromosome is a *molecule*; its contigs
are listed in the `molecule` column (e.g. the three Ddp5 contigs of *D. discoideum*). Every contig is
classified on its own contacts and, in addition (default; `--no-molecules` to skip), each molecule of
several contigs whose pooled trans contacts reach `--min-depth` is classified on the pooled contacts and
drawn by `describe`, as one more row `molecule_<community>` (`sequence_type` = `molecule`). (A contig inside a Mb-scale community sharing
≥ 20 % of its contacts with it is a piece of a genome: CHROMOSOMAL_FRAGMENT / OTHER_GENOME.)

**Palindromes** (the only sequence analysis; reported, never used for the call). A palindrome is a sequence
followed, after a spacer of 0 to 100 bp, by its reverse complement (spacer 0: perfect palindrome such as
GAATTC; spacer > 0: interrupted palindrome able to fold into a hairpin, such as the FLP recombination target
of the 2-micron plasmid, 13-bp arms and an 8-bp spacer). Every maximal palindrome with perfect arms of
≥ 10 bp is counted; arms made of one or two bases (poly-A/T, (AT)n…) are ignored, and a palindrome nested in a
longer one is counted once. `palindromes_expected` is the number expected in a random sequence of the same
length and base composition (on random sequence the observed number is within ±20 % of it). Known
hitchhikers: 2-micron 4 (expected 0.7), pSM1 6 (0.6), pKW1 5 (0.4), Ddp5 17 (8.7); but also EBV 74 (17) and
the bacterial plasmid pYC 8 (0.6). Settings: `palindrome_min_arm`, `palindrome_max_spacer`;
`--no-palindromes` skips the search (it needs the sequences: `contigs/genome.fa`, or `--mcool-fasta`).

---

### Checking that a known molecule was recovered

```bash
kontiguity describe -o results --known 2micron.fa          # after a run, or as the last step of 'run'
cat results/Saccharomyces_cerevisiae/Saccharomyces_cerevisiae.known_hits.tsv
```
`known_hits.tsv` gives, for every known sequence, the reference sequences and recovered contigs it matches
(`known_covered`: share of the known sequence covered by that hit, `identity`, and the `call` /
`p_hitchhiker` of the contig). The log also says, for each known sequence, whether it was found among the
recovered contigs. Contigs matching a known sequence are drawn first in the describe figures.

### Figures (`figures/describe/`, in the work tree `describe/plots/`)

One figure per contig scored by the classifier, **whatever its call** (`--describe-contigs candidates`, the
default; `strong` for STRONG_CANDIDATE / WEAK_SIGNAL only, `all` for every non-chromosome sequence), best
first: known matches, then by call (strong > weak > QC fail > other > chromosomal fragment…) and model score,
at most `--describe-max` (200), assembled molecules included. Each figure shows:

* the genome-wide contact map;
* one mini matrix: raw contacts between every pair of sequences (chromosomes, mitochondrion, contig) divided
  by the product of their coverages, `log2(C_ij × T / (cov_i × cov_j))` (cov = all contacts of a sequence,
  T = all contacts; 0 = as expected under random mixing); intra-sequence cells are blank;
* the information box: model score, estimated copies (with, in parentheses, those of the mitochondrion,
  estimated from its Hi-C coverage in the same way), signal variance, effect size, palindromes (number,
  number expected by chance, mean length), molecule, trans contacts, best host window, **Hi-C reads**
  (read pairs sequenced, pairs in the map, and the pairs with at least one end on the sequence, in % of the
  map and of the read pairs), length, GC, circularity, flags (the call and the score are in the title);
* three trans-contact profiles along the host genome, **on the scale of the mini matrix** (contacts /
  product of coverages, log2) and with the same y axis: a piece of a chromosome with as many trans contacts
  as the contig (grown from the middle of a chromosome; its own chromosome is masked), the whole
  mitochondrion and the contig.
  * dashed lines in every panel: level of the chromosomes (blue) and of the mitochondrion (green, the
    background) — a nuclear sequence sits near the blue line, an organelle near the green one; the thick
    line is the sequence's own level;
  * super-bins of the host genome with ~25 expected contacts for the contig (shallower profiles are drawn
    in coarser blocks, said in the panel title); grey = 95 % Poisson interval of a flat profile at the
    sequence's own level;
  * peaks (orange): 50-kb windows ≥ 3 × the own level with BH q < 0.001 (z-test scaled by the robust
    dispersion of the profile: Hi-C counts are overdispersed), merged; the 3 largest are numbered and listed
    above the panel, with *(chromosome end)* when they are within 100 kb of a chromosome end.
* the information box also gives the localisation (organelle affinity and its bounds, level above the
  mitochondrion relative to the chromosomes).
* bottom row:
  * **contact map of the sequence** at the finest resolution of the `.mcool` (`--self-map-resolution`), raw
    counts, to judge the circularity by eye; the contigs of a molecule are separated by blue lines. With one
    contig of >= 6 bins: **end-to-end score** = contacts between the two ends (linear distance > 3/4 of the
    length, coverage-normalised) / contacts at the same circular distance near the diagonal, 95 % bounds.
    ~1 or more for a circle (2-micron 2.0–2.2, pRS416 2.03, pSM1 2.48, S. cerevisiae mitochondrion 2.61,
    Ddp5 0.98–1.28), 0.39–0.44 for linear yeast chromosomes (their telomeres still meet). Bins with < 10 %
    of the median coverage are masked; not computable when an end is poorly mapped (repeats: pEhR1) — then
    said in the figure;
  * **centromere pileup (4C-like)**: contacts of the contig (red), of the chromosome piece (blue) and of the
    mitochondrion (green) within +- 200 kb (`--centromere-window`) of every centromere of the other
    chromosomes, on the scale of the profiles (dotted: own levels); enrichment of the centre (+- 20 kb)
    relative to the own level with 95 % bounds; right: the contig per centromere. Centromeres: detected from
    the map itself (`kontiguity.centromeres`, see "Centromere detection" below) or given as a BED with
    `--centromeres`. Control (S. cerevisiae): a 20-kb piece around CEN4 is x11 at the other centromeres, an
    arm piece x0.26; the 2-micron x0.73. Table, BED and figure `<Species>.centromeres.*` in the results.

#### Centromere detection

In interphase the centromeres of most eukaryotes cluster (Rabl configuration): they are the only loci that
contact *every* other chromosome, so each inter-chromosomal block shows one enrichment at
(centromere A, centromere B), usually with the "X" of the aligned arms around it. `kontiguity.centromeres`
looks for the positions that are consistent across all the blocks (numpy / scipy / cooler only):

1. coarse pass (<= 2000 host bins: 10 kb for a 12-Mb genome, 50 kb for 60 Mb): host chromosomes,
   ICE-balanced, every trans block divided by its mean and **winsorised** at its 99th percentile. Repeat
   families give single-bin "sparks" between their copies (multi-mapping) that are as consistent across
   chromosomes as the centromeres but much narrower; without the clipping they win (R. tricholoma);
2. consensus, a "virtual 4C" from the other centromeres: the profile of chromosome A is the mean over the
   partners B of the block (A, B) around the current centromere of B (Gaussian smoothing, sigma 1.5 bins);
   its maximum is the new centromere of A, until stable;
3. statistics per chromosome: **support**, cross-validated (the position predicted without partner B is in
   the top 10 % of B's own profile), and a **p-value** of the alignment of the partners (each partner's
   profile shifted circularly by an independent random offset, 200 permutations). Genome gate first: the
   median support must be >= 60 % of the partners, otherwise the centromeres do not cluster in this map and
   none is reported (holocentric species, no Rabl, too few contacts). Then a centromere needs support
   >= 50 % (`--centromere-min-support`) and p <= 0.01;
4. fine pass (finest resolution >= coarse / 5, `--centromere-resolution`): same consensus on strips around
   the coarse positions, sub-bin position (parabolic interpolation), 95 % interval by bootstrap over the
   partners (+ one bin). When the fine maximum reaches the edge of its window (+- 2 coarse bins), the coarse
   position is kept with a wider interval.

`describe/centromeres.png` shows the balanced map with the centromere pairs circled and, per chromosome,
the consensus profile with the call. Validation:

| Map | Result |
|---|---|
| S. cerevisiae (8.2 M contacts) | 16/16, median error 0.37 kb, max 1.2 kb, 16/16 true positions inside the 95 % interval, 4 s |
| S. cerevisiae down-sampled to 2 M / 500 k / 200 k / 100 k contacts | 16/16 each time; max error 3.1 / 3.6 / 4.9 / 10 kb; intervals 16/16 |
| independently shuffled blocks (no clustering), 8 x S. cerevisiae, 8 x R. tricholoma | 0 centromere (median support 0.23–0.50) |
| R. tricholoma (4.4 M contacts, 11 chromosomes, centromeres not annotated) | 11/11, support 10/10 (one 8/10), mid-chromosome positions, 2 s |

* `index.tsv` (describe/plots) also gives `centromere_enrichment` (+ bounds), `end_to_end_hic` and
  `self_map_resolution`.

The figure of each contig is given in the `describe_figure` column of the classification table.
`Mini_matrices.png` gives the same normalized contacts for all the drawn contigs.

Once per Hi-C experiment, with every candidate contig (not only the drawn ones), coloured by call:

* `Signal_variance.png` — boxplots with one point per sequence on top: the signal variance (variance of the trans-contact profile, as
  above) of the chromosomes (whole chromosome against the others), the mitochondrion and the contigs, with
  all contacts and at equal depth (5,000 contacts, binomial thinning; the variance of a profile decreases
  with its depth);
* `Contacts_coverage.png` — boxplots with one point per pair of sequences on top: the contacts divided by the product of coverages
  (log2 obs/exp): chromosome – chromosome (one point per pair), chromosome – mitochondrion, contig –
  chromosomes (all chromosomes together) and contig – mitochondrion (one point per contig);
* the values: `signal_variance.tsv`, `contacts_coverage.tsv`.

Contigs
without any contact with the chromosomes cannot be drawn (they are counted in the log). The data of all
contigs are gathered in one block-wise pass over the map, so genomes of several Gb are handled.

## Logan

[Logan](https://github.com/IndexThePlanet/Logan) provides assemblies (unitigs and contigs) of nearly all
public SRA runs. For each WGS run with an SRA/ENA accession, `plan` (or `run`) checks
`https://s3.amazonaws.com/logan-pub/c/<RUN>/<RUN>.contigs.fa.zst` (HTTP, no AWS client needed):

* **contigs exist** → they are downloaded (wget) and decompressed by the `contigs` job; the reads of that
  run are **not aligned** (no `align-wgs` job) and not assembled: only the final re-alignment on each
  reference (`filter`) is performed. Their headers give the coverage (`ka:f:` mean k-mer abundance) and the assembly-graph links
  (`L:+:<n>:+`): a contig linked to itself closes a cycle and is reported **circular**. A file whose
  headers carry no link gives circularity *unknown*. This reading follows the BCALM2 link convention and
  can be checked on a real run with `examples/logan_2micron_check.py <GSM|SRR> -o out` (Logan contigs of
  the run aligned on the 2-micron, with the self-loops, the k-1 overlap of the ends read from the
  sequence, and the cycles closed by several contigs). Plasmids with inverted repeats such as the
  2-micron are usually split into several Logan contigs whose links close a cycle: no single contig is
  then reported circular.
* **contigs absent** → the reads are downloaded, aligned, and their read bin is assembled.

`--no-logan` disables Logan (always assemble the reads); `--logan-keep-reads` uses both Logan contigs and the
reads; `--logan-url` changes the address (mirror).

---

## Jobs, workflow and clusters

kontiguity runs no scheduler of its own: `kontiguity run` runs the jobs one after the other on the machine
it runs on, and on a cluster an **external job manager** runs them. `kontiguity workflow` writes a
[Snakemake](https://snakemake.readthedocs.io) workflow for that (any other manager can use `jobs.tsv`).

### Jobs

Only the read alignments are split, one job per run (or per part of a very large run); everything else of a
unit (species × assembly) is grouped in two jobs, before and after the Hi-C alignments:

| job | one per | steps | default resources |
|---|---|---|---|
| `align-wgs` | WGS run (part) **not covered by Logan** — usually none for DToL (HiFi runs are in Logan) | prepare, align_wgs | 16 threads, 32 GB, 24 h |
| `contigs` | unit | prepare (reference, minimap2 index), assemble (Logan contigs + read bins → MEGAHIT / Flye, tandem circles), filter, index (minimap2 index + restriction fragments of the new reference) | 16 threads, 64 GB, 24 h |
| `align-hic` | Hi-C run (part) | align_hic: download → cut at the ligation junction → minimap2 `-x sr` (mates separately) → hicstuff `bam2pairs` + fragments → sorted pairs | 16 threads, 32 GB, 24 h |
| `analyse` | unit | map (pairs of every run merged, PCR duplicates, cooler `.mcool`), classify, describe, finalize | 8 threads, 64 GB, 24 h |

A DToL species with one assembly, HiFi WGS (in Logan) and two Hi-C runs is **4 jobs** (`contigs`, 2 ×
`align-hic`, `analyse`), instead of ~50 sub-jobs and array tasks in kontiguity < 0.6. Each job runs
`kontiguity job <name> -o <outdir> -u <unit> [--run R --part K]`, reads `samples.tsv`, `runs.tsv` and
`kontiguity_config.yaml` and never rewrites them; every step (and every run part) leaves a marker, so a job
started again resumes where it stopped.

**Reads are downloaded once.** ENA serves the fastq.gz of nearly every public SRA run: `aria2c` downloads them
(8 connections, `--download-connections`), resumes after a dropped connection and checks ENA's MD5 at the end.
When a server answers a resumed request with other bytes than the ones asked for (seen at ENA: "Invalid range
header" or a checksum error), the partial file is deleted and downloaded again on one connection; up to 5
attempts. Runs that ENA does not serve are fetched with `fasterq-dump`. A run is downloaded to
`<tmp>/<species>/downloads/<run>/` by the first job that needs it (the other parts of the run, and the other
references of the species, wait for it and read the same files), and deleted once every reference of the
species has assembled its read bins (WGS) or merged its Hi-C pairs (Hi-C) (`--keep-downloads` keeps them).
The **compute nodes need outbound HTTPS** (ENA, and AWS S3 for Logan), and the temporary space must hold the
largest run (a 133 Gb Hi-C run is ≈ 45 GB of fastq.gz).

**Parts.** `plan` reads the number of bases of every run from ENA (the file size for local files). A run
larger than `--max-gb-per-job` (200 Gb) is aligned in `ceil(bases / 200 Gb)` jobs: part k reads the downloaded
run and keeps reads i with i mod n = k (both mates alike), so no file is split on disk; the pairs of the
parts are merged by `analyse` exactly as those of separate runs (identical pairs and PCR duplicates as one
job: checked by `tests/run_e2e.sh`).

**Time budget (24 h per job).** Measured throughput of minimap2 `-x sr` (2-core VM, yeast genome): about
75,000 Hi-C reads/s per thread (large repetitive genomes are several times slower); hicstuff `bam2pairs`
166,000 pairs/s and fragment attribution 117,000 pairs/s (single thread). A 200 Gb Hi-C part (≈ 670 M read
pairs of 2 × 150 bp) therefore needs, with 16 threads, well under 2 h of alignment on a small genome plus
≈ 2.5 h of hicstuff and sorting; aria2c downloads at 50–200 MB/s on most clusters (≈ 0.5 h for 200 Gb of
reads). Lower `--max-gb-per-job` if your genomes are large and your cores slow; raise
`--res align-hic=32,48,24` for more threads.

### Snakemake on SLURM

```bash
kontiguity workflow -o results --table dtol.tsv --tmp-dir '$SCRATCH/kontiguity' --no-tmp \
    --slurm-partition common --slurm-account myproject --slurm-qos normal --max-jobs 20 \
    --res align-hic=16,32,24
S="snakemake -s results/workflow/Snakefile --configfile results/workflow/config.yaml"
$S --profile results/workflow/profiles/slurm -n        # what would be submitted
$S --profile results/workflow/profiles/slurm           # from a login node, inside tmux / screen
$S --profile results/workflow/profiles/slurm --config units=Species_a,Species_b   # only some species
kontiguity status -o results
```

* Snakemake submits each job with `sbatch` (cpus = threads, memory, time = the job's resources) once its
  inputs are done, keeps **at most `--max-jobs` jobs** in the queue (20 by default: the fair-share of your
  lab is spared), resubmits a failed job once, and goes on with the other species (`keep-going`).
* Started again, it only runs the jobs not finished (flags in `results/workflow/flags/`); a job interrupted
  in the middle resumes from its last finished step.
* `results/workflow/profiles/slurm/config.yaml` holds the partition, account, QOS (`slurm_extra`), number of
  jobs, retries: edit it freely. `--setup "module load ..."` adds a line at the start of every job
  (by default the jobs inherit the environment of the snakemake process).
* Snakemake must keep running while the jobs run: use tmux / screen on a login node, or submit snakemake
  itself as a small long job (1 cpu, 2 GB, several days) if your cluster allows `sbatch` from compute
  nodes.
* Logs: `results/workflow/logs/<job_id>.log` (one per job) and `<Species>/work/<REF>/logs/` while the species
  runs; finalize gathers the latter in `<Species>/<Species>.log`.
* Locally, the same workflow runs with `--profile results/workflow/profiles/local` (all cores), and
  `kontiguity run` runs the same jobs without Snakemake.

**Batches of species.** `examples/dtol_batch.sh N COUNT` runs species N to N+COUNT-1 of the DToL table
(built at the first call), all batches sharing one output directory (`bash dtol_batch.sh 1 5`, then `6 5`...);
`dryrun`, `status` and `report` (calls per species, candidates, Hi-C reads: `batches/batch_N-M.report.tsv`)
as third argument. `EXECUTOR=local` runs a batch on this machine.

**Ready-made script.** `examples/dtol_workflow.sh` runs a whole DToL plasmid search: fill in its variables
(partition, account, output and temporary directories, number of jobs), then run its phases `table`,
`workflow`, `dryrun`, `pilot`, `all`, `status` and `candidates` one after the other.

### Hi-C alignment

hicstuff's iterative and cutsite modes are replaced by a cut of every read at its **first ligation
junction** (the filled-in, blunt-ligated restriction ends: `GATCGATC` for DpnII; `GATCGATC`, `GATCANTC`,
`GANTGATC`, `GANTANTC` for Arima DpnII + HinfI), as the reads are read (one awk pass, ~400,000 reads/s): the
5' part, the read's own restriction fragment, is kept with the junction half-site (≥ 20 bp). The mates are
aligned separately (single-end, as hicstuff does) with minimap2 `-x sr`, and only the reads with MAPQ ≥ 10 are
kept. Reads are renamed `<run>.<i>` (12 digits) and minimap2 writes them in the order it reads them, so the
two BAM files are in the same name order and hicstuff (3.2.5 and 4.x alike) pairs them without sorting.
Protocols without junction motif (Omni-C / `dnase`, Micro-C / `mnase`) are aligned uncut, with hicstuff
fragments of fixed size.

Simulated DpnII Hi-C (400,000 pairs on the yeast genome, 36 % of the reads crossing a junction, true
positions known), share of all pairs giving the **right contact**, and wrong contacts among the pairs kept:

| alignment | MAPQ ≥ 30 | MAPQ ≥ 10 | MAPQ ≥ 5 | wrong (MAPQ ≥ 10) | speed (reads/s/thread) |
|---|---|---|---|---|---|
| **minimap2 `-x sr`, cut at the junction (default)** | 65.8 % | **71.3 %** | 72.5 % | **0.01 %** | **≈ 30,000** |
| minimap2 `-x sr`, uncut | 63.5 % | 63.9 % | 63.9 % | 0.04 % | ≈ 25,000 |
| sralign end to end, cut (kontiguity 0.6) | 73.7 % | 75.3 % | 76.1 % | 0.00 % | 16,500 |
| sralign local, uncut (kontiguity 0.6) | 45.2 % | 49.0 % | 52.0 % | 0.03 % | 3,900 |

Without the cut, a read whose own part is short is placed on its partner fragment, and the contact becomes a
self contact (31 % of the pairs with minimap2). Below MAPQ 5, multi-mapped reads come in.

### Disk space: `--tmp-dir` and `--no-tmp`

What touches the disk: the downloaded reads of a run (until every reference of the species is past them), Logan contigs (a few hundred MB to a few GB per run), the read bins
and assemblies, the BAM files of one Hi-C run part (reads with MAPQ ≥ 10, deleted once its pairs are written)
and the pairs (≈ 30 bytes per pair, until `map`), and the `.mcool`.

```bash
kontiguity workflow --table dtol.tsv -o results --tmp-dir '$SCRATCH/kontiguity' --no-tmp ...
```

`--tmp-dir DIR` writes to `DIR/kontiguity_<outdir name>_<hash>/<species>/…`:

| moved to `--tmp-dir` | deleted by `--no-tmp` |
|---|---|
| `logan/` (Logan contigs) | once **every reference of the species** is assembled |
| `retrieve/` working files (read bins, indexes, MEGAHIT/Flye assemblies) | after `assemble` |
| `hic/hicstuff/` (index, restriction fragments, sorted pairs of the runs), base `.cool` | pairs after `map` |
| the `.mcool`, only with `--no-keep-mcool` (by default it stays in `hic/` of the results) | after `describe`, only with `--no-keep-mcool` |
| `$TMPDIR` of the jobs (cooler, sort…) | – |

* Your **own** files (local fastq, `--mcool`, `--genome`, `--contigs`) are never moved nor deleted.
* Use quotes around `$VAR`: it is expanded inside each job, so the directory **must be visible from every
  node** (a shared scratch / work space): consecutive jobs of a unit run on different nodes.
* Both options are saved in `kontiguity_config.yaml`. Do not change `--tmp-dir` in the middle of a run.
* Re-running a step after its inputs were deleted: `kontiguity run --from align_hic --force …` (or the jobs
  with `--force`) downloads the reads again.

---

## Configuration and defaults

All parameters can be set in a YAML file passed with `--config` (or with the command-line options). The
effective configuration is saved in `<outdir>/kontiguity_config.yaml`.

```yaml
threads: 16
reads:
  max_gb_per_job: 200       # larger runs are aligned in several jobs
logan:
  enabled: true
align:
  min_mapq: 10
  hic_trim: true
  hic_preset: very-sensitive
  wgs_preset: sensitive-local
retrieve:
  flye_opts: "--min-overlap 1000"
filter:
  max_ref_cov: 0.5
map:
  resolutions: [5000, 10000, 50000, 100000]
classify:
  min_depth: 5000
workflow:
  max_jobs: 20
  resources:                # job: threads, memory (GB), time (hours)
    align-hic: {threads: 32, mem_gb: 48, hours: 24}
    analyse: {threads: 8, mem_gb: 96, hours: 24}
```

Options of kontiguity < 0.6 left in a saved configuration (`slurm`, `chunks`, `load`, `map.aligner`,
`map.mapping`, `map.min_mapq`, `retrieve.aligner`) are ignored.

Main defaults and why:

| Parameter | Default | Reason |
|---|---|---|
| read downloads | aria2c (8 connections, resumed, ENA MD5), fasterq-dump for runs ENA does not serve | once per run, shared by its parts and by the references of the species |
| short-read aligner | minimap2 `-x sr` | fast; soft clipping keeps 10x barcodes and adapters from failing the read |
| WGS read bin (short) | pairs with both mates unmapped | |
| long-read aligner | minimap2 `map-hifi` / `map-pb` / `map-ont` | |
| read bin (long reads) | unmapped **or < 50 % aligned** | a read spanning a sequence absent from the reference is clipped, not unmapped |
| short-read assembler | MEGAHIT | fast, good on uneven coverage |
| long-read assembler | Flye `--meta --min-overlap 1000` | uneven coverage of a read bin; reports circular contigs; Flye's automatic minimal overlap (≈ read N90) is too strict for read bins |
| HiFi tandem circles | on | small circles shorter than the reads are often missed by assemblers but appear as tandem copies inside reads |
| min contig length | 1 kb | shortest contigs in the training data |
| new contig | < 50 % aligned at ≥ 90 % identity (minimap2 `asm20`) | keeps divergent / chimeric contigs, removes genome copies |
| redundancy | contained ≥ 95 % at ≥ 95 % identity | Logan runs of one species overlap |
| run parts | runs > 200 Gb (`--max-gb-per-job`) | every job well under 24 h |
| Hi-C mapping | reads cut at the first ligation junction, minimap2 `-x sr`, mates separately, MAPQ ≥ 10, hicstuff from the BAM files, PCR duplicates removed (after merging the runs), **no** event filter | see "Hi-C alignment"; `--filter` removes the short-range pairs, i.e. all intra-contig contacts of small contigs (used for QC) |
| enzymes | from the protocol: Arima → `DpnII,HinfI`, Omni-C/Dovetail → `dnase`, Phase → `DpnII` | DToL Hi-C is mostly Arima v2 |
| profile resolution | 5 kb | resolution of the training data |
| min trans contacts | 5000 | below, profiles are indistinguishable from Poisson noise |
| jobs at once | 20 (`--max-jobs`) | spares the priority of the other jobs of the lab |

---

## The classifier

The built-in model (`classification/models/hitchhiker_mlp.json`, numpy only) is the mean of five ReLU
networks (12 → 32 → 1) on **12 multi-scale features** of the contact profile against the host chromosomes:
log depth; excess variance and highest peak after aggregation in 5, 25, 100 and 500 kb windows; mean
obs/exp of the 1 % best 25-kb windows; share of contacts in the best 25-kb window; enrichment at
chromosome ends. Profiles are compared with the coverage-based expectation (bins with < 10 % of the median
coverage masked).

Training: positives = 2-micron (*S. cerevisiae*, 4 conditions), the 2-micron-like plasmid of *L.
fermentati*, Ddp5 (*D. discoideum*, 5 stages), with binomially thinned copies down to 500 contacts;
negatives = pRS416 (centromeric plasmid), pARS, mitochondria, rDNA, unplaced scaffolds, simulated
chromosomal fragments and Poisson null profiles. In leave-one-species-out validation (the predicted species
never seen in training) the AUC is 0.995; recovered contigs of 2-micron (*S. cerevisiae*) and Ddp5
(*D. discoideum*) are called STRONG_CANDIDATE with no false positive in those datasets.

**Limits.** Only three plasmid families were available for training: the model recognises plasmids that
hitchhike like 2-micron / Ddp5 and may miss molecules segregating differently. `chrom_end_oe` (enrichment
at chromosome ends) is the most informative feature and may partly reflect the organisation of the training
species. Treat STRONG_CANDIDATE as "worth a look" and check the plot and the QC fields.

**Rules beyond the classifier (0.3).** Contact profiles concentrated on one chromosome (pieces of a chromosome,
whose contacts spread along it on large genomes) and profiles with one sharp peak per chromosome
(centromeric repeats) could be scored high by the classifier. The calls therefore also use where the excess
contacts are and the copy number. On the labelled data: none of the 17 known plasmid profiles is affected,
4/4 pRS416 profiles are CENTROMERE_LIKE, 99 % of the simulated chromosomal fragments are concentrated on one
chromosome, and 98 % of the unlabelled contigs have fewer than 5 Hi-C copies (on *E. gingivalis*, 78
contigs with p > 0.5 become 2 WEAK_SIGNAL with < 1 copy). Another model with
the same JSON structure can be given with `--model`.

---

## Tests

```bash
pip install -e ".[test]"
pytest                                     # unit tests: parsers, DToL / ENA species tables (fake ENA), Logan
                                           # headers, model, palindromes, circularity, read selection (parts,
                                           # renaming, ligation junctions), job list, aria2c downloads against
                                           # a local server cutting / corrupting resumes (seconds; no network)
bash tests/run_e2e.sh test_results         # end-to-end on simulated data (~5 minutes, needs the conda env,
                                           # no network):
#   short reads through the Snakemake workflow (minimap2 read bin, MEGAHIT, Hi-C cut + minimap2 + hicstuff),
#   the same runs split into parts (identical pairs), HiFi (minimap2, Flye, tandem circles), and a
#   mock ENA / Logan / fasterq-dump server (ENA reference, a Logan-covered run without alignment job, a WGS
#   run downloaded once with aria2c for its 2 parts, HiFi and Hi-C from ENA, Hi-C from fasterq-dump, MD5s,
#   downloads deleted after assemble / map)
python tests/real_classify.py out NAME file.mcool [NAME file.mcool ...]   # classify existing .mcool files
```

The tests need no downloaded data and the repository uses no Git LFS: `tests/data/` holds small plain files,
and the end-to-end test simulates its reads from random host chromosomes (same names, lengths and GC as
S. cerevisiae I, II, III, VI and the mitochondrion). To simulate from the real yeast chromosomes instead:
`SIM_GENOME=GCF_000146045.2_R64_genomic.fna bash tests/run_e2e.sh`. The unit tests run on GitHub at every
push and pull request (`.github/workflows/tests.yml`, Python 3.10 to 3.12, with `pyflakes`).

Releasing on PyPI (`.github/workflows/release.yml`): set the version in `pyproject.toml` and
`src/kontiguity/__init__.py`, commit, then `git tag v0.7.0 && git push origin v0.7.0`. The workflow runs the
unit tests (`tests.yml`), checks that the tag matches the package version, builds the sdist and the
wheel (`twine check`, the wheel is installed and run), uploads them to PyPI by trusted publishing and creates
the GitHub release. A manual run (Actions tab) builds and uploads to TestPyPI (or PyPI). One-time setup: add
a GitHub "trusted publisher" for the project on pypi.org (and test.pypi.org): workflow `release.yml`,
environment `pypi` (`testpypi`), and create these two environments in the GitHub repository settings.

The simulated dataset (`tests/sim/make_sim.py`) contains four host chromosomes and a mitochondrion, a 6.3 kb circular plasmid,
a 30 kb piece removed from the reference and a contaminant bacterial genome. Checks: the plasmid is
recovered and circular (MEGAHIT end overlap, Flye, tandem copies, Logan self-loop), its relative copy number
is recovered from Logan, the missing piece is called CHROMOSOMAL_FRAGMENT at its true locus, and the
bacterial contigs are flagged as having no contact with the host. The simulated plasmid is a random
sequence with artificial, very sharp contact hotspots: it is **not expected** to be called STRONG_CANDIDATE
(it is not 2-micron-like); the classifier itself is checked on real contact maps with `tests/real_classify.py`.

---

## Changes from 0.0.x

* 0.6.0: **no scheduler inside kontiguity any more**: SLURM submission, job arrays, species queue, read
  download and read chunks removed (`slurm.py`, `queue.py`, `chunks.py`, `load`); external job manager:
  `kontiguity workflow` writes a Snakemake workflow + SLURM profile (at most `--max-jobs` jobs at once),
  `kontiguity plan` lists the jobs (`jobs.tsv`) for any manager, `kontiguity job` runs one job. Four jobs
  types, the read alignments only split per run (`align-wgs`, `align-hic`), the rest grouped in `contigs` and
  `analyse` (≈ 4 jobs per DToL species instead of ≈ 50); reads **streamed** from ENA (or local files,
  `fastq-dump --stdout` as fallback), never downloaded; runs above `--max-gb-per-job` (200 Gb) aligned in
  parts; all bowtie2 alignments replaced by **sralign** (WGS read bin, Hi-C), hicstuff used from the BAM files
  (`bam2pairs`); hicstuff iterative / cutsite modes replaced by a cut at the first ligation junction, MAPQ 30
  → 10 (75 % right contacts instead of 45 % for uncut local alignment on simulated Hi-C, no wrong contact,
  3 × faster); Omni-C / Micro-C (`dnase`, `mnase`) fragments of fixed size (hicstuff refused them); filter in
  one step (no contig chunks); new steps `prepare`, `align_wgs`, `assemble`, `index`, `align_hic`; describe
  figure: Hi-C read pairs sequenced and share of the pairs of the contig, mitochondrion copies next to the
  contig copies; summary figures (signal variance, contacts / coverages) as boxplots with every point on top instead of violins;
  `examples/dtol_batch.sh` (species N to N+COUNT-1 of the DToL table); GitHub workflow releasing on PyPI;
  assemblies without chromosomes (scaffold level): the sequences >= host-min-len are the host in describe
  too; `workflow` / `plan` on part of the species keep the jobs of the other species in `jobs.tsv`.

* 0.7.0: **reads downloaded and aligned with minimap2** instead of streamed into sralign: every run is
  downloaded once (`download.py`: aria2c, 8 connections, resumed, ENA's MD5 checked; a server answering a
  resumed request with other bytes than the ones asked for, as ENA did, is caught — "Invalid range header" /
  checksum error — and the file downloaded again on one connection; fasterq-dump for runs ENA does not
  serve), shared by the parts of the run and the references of the species, deleted once they are past it
  (`--keep-downloads`); minimap2 `-x sr` (WGS read bin, Hi-C), `map-hifi` / `map-pb` / `map-ont` (long
  reads); `kontiguity.stream` and the sralign options (`--hic-preset`, `--wgs-preset`, `--gpu`) removed
  (dropped from saved configurations); **`kontiguity species`**: sample table from the DToL portal or from
  ENA / SRA (`--database dtol|ena`), for a clade (`--clade` name or taxonomy id) and at most N species
  (`--max-species`), with at most `--max-runs` runs per kind and one assembly per species from ENA
  (`kontiguity dtol` takes `--clade` and `--max-species` too); a failed command names the commands of its
  pipeline that failed (exit status of each, "out of memory?" for a killed one) and shows the end of its
  side logs; assembly downloads checked (`gzip -t`: the ENA FASTA is made on the fly without
  Content-Length, so a connection closed early looked complete to wget) and done again, up to
  `reference.download_attempts` (5) times; an assembly that ENA does not serve (submitted to NCBI and not yet synchronised; ENA answers
  with an error) is downloaded from the NCBI FTP site; the ENA searches of `kontiguity dtol` ask for the WGS, WGA and
  Hi-C runs only, ask a cut answer again, then strategy by strategy (Arabidopsis thaliana and Rattus
  norvegicus were left out); repository cleanup: no Git LFS, no large test data, unused modules removed,
  unit tests on GitHub at every push (`tests.yml`), GitHub actions on Node.js 24.

* new commands `dtol`, `filter`, `run`, `status`; `classify` implemented; `pipeline` replaced by `run`
  (`--from/--to` instead of `--start/--stop`);
* one sample table for every command (DToL headers, old tables accepted), units = (species, reference);
* Logan over HTTP (no AWS CLI), reads of runs covered by Logan are not downloaded;
* reads: wget + local conversion of the SRA object (no prefetch), ENA fallback;
* long reads supported (minimap2 + Flye, tandem circles); contig re-alignment with minimap2;
* SLURM: real job chaining with dependencies, per-step resources, setup lines, waiting;
* 0.2: every step cut into sub-jobs, reads split into chunks aligned in job arrays (retrieve, map), contig
  re-alignment in chunks (filter), PCR duplicates removed after merging the Hi-C chunks, per-chunk resume,
  `--chunks`, `--contig-chunks`, `--slurm-max-time`, `--slurm-array-limit`, block-wise reading of the map in classify;
* 0.2.1: SLURM jobs no longer rewrite `kontiguity_config.yaml` (array tasks starting together could corrupt it);
  configuration, markers and shared files are written atomically;
* 0.3.5: the DToL portal list no longer carries runs and assemblies: they are fetched per species (portal
  detail page, else ENA by taxon) for the species with an assembly, and saved in the `--save-json` dump;
* 0.3.3: `kontiguity dtol` never replaces a table by an empty one and reports how many portal records pass
  each filter; alternative field names of the portal accepted;
* 0.5.6: centromeres detected without chromosight (`kontiguity.centromeres`: winsorised trans blocks,
  consensus "virtual 4C" from the other centromeres, cross-validated support, partner-alignment test, genome
  gate, fine pass with 95 % interval); S. cerevisiae 16/16 within 1.2 kb, R. tricholoma 11/11 (chromosight
  found none, the chromosomes are not telocentric); `describe/centromeres.{tsv,bed,png}` exported by
  finalize; centromeres drawn on the describe figures (purple dashes on the genome-wide profiles, marks on
  the edges of the Hi-C map); wrapped end-to-end note (no longer runs into the centromere pileup); new command `kontiguity centromeres`; options `--centromere-resolution`,
  `--centromere-min-support`; `examples/run_local.sh` (whole pipeline on local FASTQ, one computer); chromosight removed from environment.yml;
* 0.5.5: end-to-end score masks unmappable bins; centromeres need >= 3 supporting chromosomes (D.
  discoideum: unstable positions with 2/5); known plasmids: centromere pileup pRS416 (CEN) x6.7, pARS x0.5,
  2-micron x0.62–0.73, pSM1 x0.72;
* 0.5.4: describe: contact map of every contig at the finest resolution with an end-to-end (circularity)
  score; centromere pileup (4C-like) with centromeres detected by the chromosight `centromeres` pattern (replaced in 0.5.6)
  (or `--centromeres` BED), `<Species>.centromeres.tsv`; options `--self-map-resolution`, `--centromeres`,
  `--no-centromeres`, `--centromere-window`; chromosight added to environment.yml;
* 0.5.3: runs on finalized trees: `classify` alone now updates the results folder at once and marks `describe` stale
  (redone without `--force`); figures of an earlier run are replaced instead of mixed; the describe links of
  the table are kept when only classify is run; `--finalize` / `--no-keep-work` undo a remembered
  `--no-finalize` / `--keep-work` (warning when finalize is disabled by the saved configuration);
* 0.5.2: organelle background (`localisation`, `bg_excess*`, `organelle_affinity*` columns): organelle-like
  is decided from the share of the trans contacts going to the organelle, independent of the self contacts,
  instead of intra-contacts > 50 % (kept only without organelle in the map); new second-tier call
  `NUCLEAR_UNANCHORED`; describe profiles on the scale of the mini matrix with the chromosome and
  mitochondrion levels, depth-matched chromosome piece, whole mitochondrion, Poisson band, numbered peaks;
  `tests/real_classify.py` follows the >= 0.4 layout (`REAL_MITO`, `REAL_HOST_MIN`);
* 0.5.1: mini matrix back to the viridis colour map; molecules classified / drawn by default
  (`--no-molecules`); per-experiment violin plots of the signal variance and of the contacts / product of
  coverages, contigs coloured by call (`Signal_variance.png`, `Contacts_coverage.png`);
* 0.5.0: only one sequence analysis left: palindromes (number, expected number, mean length) — STB and
  known-plasmid searches removed (no more HMMER / BLAST+); new describe figure (one mini matrix of raw contacts
  divided by the product of coverages; three profiles — piece of chromosome, piece of mitochondrion, contig —
  with the same y axis; no 'cigar' plot, no signal panels); every contig is classified on its own contacts and
  `--molecules` also classifies / draws the assembled molecules; `signal_variance` column; `min_depth` 500 ->
  5000 (also in configs saved with the old default); `finalize` no longer moves a map given with `--mcool`
  (it copies it); `classify`/`describe` re-run after finalize get back the classification table;
* 0.4.1: `finalize` failed on sample tables with very long fields (DToL run lists): fixed;
* 0.4.0: flat results per species (`<Species>/<Species>.{log,reference.fa,contigs.fa,contigs.tsv,mcool,
  classification.tsv}`, `figures/`), intermediate files in `<Species>/work/` deleted by the new final step
  `finalize` (also a command, which converts older trees); `species_summary.tsv` and `strong_candidates.tsv`
  for all species; similarity to known hitchhiking plasmids (tblastx, strict); the de novo palindromic array
  no longer makes a contig STB-like; no JSON file per contig by default (`--contig-files`); result files
  readable by the group (they were created 0600);
* 0.3.7: STB-like sequences (copies of the 2-micron STB repeat, de novo tandem arrays with an inverted repeat)
  in the report, the JSON files and the `describe` figures (`stb_*` columns, `--no-stb`, `--mcool-fasta`);
* 0.3.2: the `.mcool` is kept in `<unit>/hic/` by default (`--no-keep-mcool` to delete it with `--no-tmp`; maps
  left in the temporary space by earlier versions are moved there); Logan files without links report
  circularity as unknown; `examples/logan_2micron_check.py`;
* 0.3.1: `--slurm-max-species N`, FIFO queue of species fed by relay jobs;
* 0.3: calls also use where the excess contacts are (one chromosome → CHROMOSOMAL_FRAGMENT, one peak per
  chromosome → CENTROMERE_LIKE) and the copy number (STRONG needs ≥ 5 copies); `describe` draws every scored
  contig with its call and model score, with a block-wise computation that scales to DToL genomes;
* hicstuff pairs → cooler matrices (hicstuff's internal cooler export is not used).

## References

1. Darwin Tree of Life — https://www.darwintreeoflife.org/
2. Logan — Chikhi R. et al. (2024) *Logan: planetary-scale genome assembly surveys life's diversity*, bioRxiv 10.1101/2024.07.30.605881
3. hicstuff — Matthey-Doret C. et al. (2020), Zenodo 10.5281/zenodo.4066363
4. cooler — Abdennur N., Mirny L. A. (2020) *Bioinformatics* 36:311
5. Girard F. et al. (2025) *Parasitic plasmids are anchored to inactive regions of eukaryotic chromosomes through a nucleosome signal*, EMBO J 44:2134
6. minimap2 — Li H. (2018) *Bioinformatics* 34:3094; MEGAHIT — Li D. et al. (2015) *Bioinformatics* 31:1674; Flye — Kolmogorov M. et al. (2020) *Nat. Methods* 17:1103

## Citing Kontiguity

Kontiguity, by M. Delouis, *(unpublished work)*, available at https://github.com/Mae-4815162342/kontiguity

## License

CC BY-NC 4.0 — see LICENSE.
