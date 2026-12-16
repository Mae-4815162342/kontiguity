#!/usr/bin/env bash
# =====================================================================================================
#  kontiguity, end to end on one computer, from local FASTQ files
#
#  load -> retrieve -> filter -> map -> classify -> describe, on your own reads and your own assembly.
#  The script (1) installs the conda environment if needed, (2) checks the inputs, the programs, the
#  disk and the memory, (3) writes the sequence table of the reference (chromosomes / organelles) if you
#  do not give one, (4) runs `kontiguity run` and (5) prints where the results are.
#  It can be re-run with the same arguments: finished steps are skipped (resume after a crash or a stop).
#
#  Minimal example (short-read WGS + Hi-C, Arima):
#    bash run_local.sh -n "Ripartites tricholoma" -r genome.fa \
#         --wgs wgs_R1.fq.gz:wgs_R2.fq.gz --hic hic_R1.fq.gz:hic_R2.fq.gz \
#         --hic-protocol "Arima v2" --mito OZ076499.1 -o results
#
#  HiFi WGS, two Hi-C libraries, known sequences searched, 32 threads, bulky files on another disk:
#    bash run_local.sh -n "My species" -r genome.fa --wgs hifi.fq.gz --wgs-tech hifi \
#         --hic L1_R1.fq.gz:L1_R2.fq.gz --hic L2_R1.fq.gz:L2_R2.fq.gz --enzymes DpnII,HinfI \
#         --mito mtDNA --known 2micron.fa -t 32 --tmp-dir /data/scratch/kontiguity -o results
#
#  bash run_local.sh --help    for every option
# =====================================================================================================
set -euo pipefail

# ----------------------------------------------------------------------------------------------- defaults
ENV_NAME="kontiguity"
OUTDIR="kontiguity_results"
THREADS=""                    # empty: every core but one
NAME="" ; REF="" ; CHROMS="" ; KNOWN="" ; TMPDIR_K="" ; FROM="" ; TO=""
WGS=() ; HIC=() ; MITO=() ; PLASTID=()
WGS_TECH="auto" ; HIC_PROTOCOL="" ; ENZYMES=""
HOST_MIN_LEN=100000
SRC=""                        # kontiguity sources (folder or .zip) to install; default: the folder of this script
SETUP_ONLY=0 ; CHECK_ONLY=0 ; YES=0
EXTRA=()                      # anything after `--` goes to `kontiguity run` unchanged

usage() {
  sed -n '2,21p' "$0" | sed 's/^# \{0,1\}//'
  cat <<'EOF'

Inputs
  -n, --name NAME          species / experiment name (spaces allowed)                        [required]
  -r, --ref FASTA          reference assembly (.fa / .fa.gz)                                   [required]
      --wgs R1:R2 | FILE   WGS reads; a paired run is R1:R2; repeat the option for several runs [required]
      --wgs-tech T         short | hifi | clr | ont | auto (one value, or one per run, comma-sep.) [auto]
      --hic R1:R2          Hi-C reads (paired); repeat for several libraries                    [required]
      --hic-protocol P     Hi-C kit, gives the enzymes: "Arima v2" (DpnII,HinfI), "Omni-C" (dnase), "Phase"
      --enzymes E          or the hicstuff enzymes directly: DpnII,HinfI | DpnII | dnase | ...  [DpnII,HinfI]

Reference sequence table (which sequences are the host chromosomes, which are organelles)
      --chroms CSV         your own table: id,sequence_type,sequence_name (see README, Input formats 3)
      --mito ID            otherwise: FASTA id of the mitochondrion (repeatable). Without --mito/--plastid,
                           organelles are recognised from the FASTA headers ("mitochondrion", ...). The
                           organelle is the background of the localisation (NUCLEAR_UNANCHORED needs it)
      --plastid ID         FASTA id of a chloroplast / apicoplast (repeatable)
      --host-min-len N     sequences >= N bp are chromosomes, the others candidates          [100000]

Run
  -o, --outdir DIR         results                                                  [kontiguity_results]
  -t, --threads N          threads                                                  [all cores but one]
      --tmp-dir DIR        put the bulky files (read bins, assemblies, Hi-C BAM and pairs, .mcool) on another disk
      --known FASTA        known sequences to look for among the contigs (e.g. the 2-micron)
      --from STEP / --to STEP   load | retrieve | filter | map | classify | describe
      --env NAME           conda environment                                               [kontiguity]
      --src DIR|ZIP        kontiguity sources to install           [the kontiguity folder of this script]
      --setup-only         install / check the environment and stop
      --check-only         check everything (inputs, programs, disk, memory), print the command, stop
  -y, --yes                do not ask for confirmation
  -- ARGS                  any other option of `kontiguity run`, e.g. -- --describe-contigs all --formats png,pdf
EOF
}

# ------------------------------------------------------------------------------------------------ helpers
if [ -t 1 ]; then B=$'\e[1m'; R=$'\e[31m'; G=$'\e[32m'; Y=$'\e[33m'; N=$'\e[0m'; else B=""; R=""; G=""; Y=""; N=""; fi
say()  { printf '%s\n' "${B}==>${N} $*"; }
ok()   { printf '%s\n' "    ${G}ok${N}  $*"; }
warn() { printf '%s\n' "    ${Y}!!${N}  $*" >&2; }
die()  { printf '%s\n' "${R}error:${N} $*" >&2; exit 1; }
abspath() { (cd "$(dirname "$1")" && printf '%s/%s\n' "$(pwd -P)" "$(basename "$1")"); }
human() { awk -v b="$1" 'BEGIN{split("B KB MB GB TB",u," ");i=1;while(b>=1024&&i<5){b/=1024;i++};printf "%.1f %s",b,u[i]}'; }
fsize() { if stat -c %s "$1" >/dev/null 2>&1; then stat -c %s "$1"; else stat -f %z "$1"; fi; }   # GNU / BSD
OS="$(uname -s)"; ARCH="$(uname -m)"

# ------------------------------------------------------------------------------------------------ options
while [ $# -gt 0 ]; do
  case "$1" in
    -n|--name) NAME="$2"; shift 2;;
    -r|--ref) REF="$2"; shift 2;;
    --wgs) WGS+=("$2"); shift 2;;
    --wgs-tech) WGS_TECH="$2"; shift 2;;
    --hic) HIC+=("$2"); shift 2;;
    --hic-protocol) HIC_PROTOCOL="$2"; shift 2;;
    --enzymes) ENZYMES="$2"; shift 2;;
    --chroms) CHROMS="$2"; shift 2;;
    --mito) MITO+=("$2"); shift 2;;
    --plastid) PLASTID+=("$2"); shift 2;;
    --host-min-len) HOST_MIN_LEN="$2"; shift 2;;
    -o|--outdir) OUTDIR="$2"; shift 2;;
    -t|--threads) THREADS="$2"; shift 2;;
    --tmp-dir) TMPDIR_K="$2"; shift 2;;
    --known) KNOWN="$2"; shift 2;;
    --from) FROM="$2"; shift 2;;
    --to) TO="$2"; shift 2;;
    --env) ENV_NAME="$2"; shift 2;;
    --src) SRC="$2"; shift 2;;
    --setup-only) SETUP_ONLY=1; shift;;
    --check-only) CHECK_ONLY=1; shift;;
    -y|--yes) YES=1; shift;;
    -h|--help) usage; exit 0;;
    --) shift; EXTRA=("$@"); break;;
    *) die "unknown option '$1' (--help; options of 'kontiguity run' go after --)";;
  esac
done

# ======================================================================== 1. conda environment
say "Environment"
CONDA=""
for c in mamba micromamba conda; do command -v "$c" >/dev/null 2>&1 && { CONDA="$c"; break; }; done
[ -n "$CONDA" ] || die "conda / mamba not found. Install Miniforge first:
       https://github.com/conda-forge/miniforge  (then open a new terminal)"
ok "$CONDA"

# where are the kontiguity sources?
if [ -z "$SRC" ]; then
  here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
  for d in "$here/.." "$here" "$here/kontiguity"; do [ -f "$d/pyproject.toml" ] && { SRC="$(cd "$d" && pwd -P)"; break; }; done
fi
if [ -n "$SRC" ] && [ "${SRC%.zip}" != "$SRC" ]; then          # a .zip: unpack next to it
  dest="$(dirname "$(abspath "$SRC")")/kontiguity_src"
  [ -f "$dest/kontiguity/pyproject.toml" ] || { mkdir -p "$dest"; unzip -q -o "$SRC" -d "$dest"; }
  SRC="$dest/kontiguity"
fi

env_exists() { "$CONDA" env list 2>/dev/null | awk '{print $1}' | grep -qx "$ENV_NAME"; }
if ! env_exists; then
  [ -n "$SRC" ] && [ -f "$SRC/environment.yml" ] || die "conda environment '$ENV_NAME' missing and no kontiguity
       sources to build it: give --src path/to/kontiguity (folder or .zip)"
  say "Creating the conda environment '$ENV_NAME' (10-20 min, once)"
  yml="$(mktemp -t kontiguity_env.XXXXXX).yml"
  grep -v -E '^\s*- kontiguity\s*$' "$SRC/environment.yml" | sed "s/^name:.*/name: $ENV_NAME/" > "$yml"
  if [ "$OS" = "Darwin" ] && [ "$ARCH" = "arm64" ]; then
    # Apple Silicon: several bioconda tools (megahit, flye, hicstuff deps) only exist for Intel Macs;
    # the environment is built for osx-64 and runs through Rosetta 2.
    warn "Apple Silicon: building an Intel (osx-64) environment, run through Rosetta 2"
    softwareupdate --install-rosetta --agree-to-license >/dev/null 2>&1 || true
    CONDA_SUBDIR=osx-64 "$CONDA" env create -y -f "$yml" || CONDA_SUBDIR=osx-64 "$CONDA" env create -f "$yml"
    "$CONDA" run -n "$ENV_NAME" conda config --env --set subdir osx-64 >/dev/null 2>&1 || true
  else
    "$CONDA" env create -y -f "$yml" || "$CONDA" env create -f "$yml"
  fi
  rm -f "$yml"
fi
KRUN=("$CONDA" run --no-capture-output -n "$ENV_NAME")
[ "$CONDA" = "micromamba" ] && KRUN=("$CONDA" run -n "$ENV_NAME")

# kontiguity itself: the local sources (editable) if they are newer than what is installed
want=""; [ -n "$SRC" ] && want="$(sed -n 's/^version = "\(.*\)"/\1/p' "$SRC/pyproject.toml" | head -1)"
have="$("${KRUN[@]}" python -c 'import kontiguity; print(kontiguity.__version__)' 2>/dev/null || true)"
if [ -n "$want" ] && [ "$have" != "$want" ]; then
  say "Installing kontiguity $want from $SRC"
  "${KRUN[@]}" python -m pip install -q -e "$SRC"
  have="$want"
fi
[ -n "$have" ] || die "kontiguity is not installed in '$ENV_NAME' (give --src path/to/kontiguity)"
ok "kontiguity $have"

# programs
need=(minimap2 samtools hicstuff cooler)
tech_all="$(printf '%s' "$WGS_TECH" | tr 'A-Z' 'a-z')"
case "$tech_all" in *short*|*auto*) need+=(megahit);; esac
case "$tech_all" in *hifi*|*clr*|*ont*|*auto*) need+=(flye);; esac
missing=()
for p in "${need[@]}"; do
  if v="$("${KRUN[@]}" sh -c "command -v $p" 2>/dev/null)" && [ -n "$v" ]; then :; else missing+=("$p"); fi
done
[ ${#missing[@]} -eq 0 ] || die "missing in '$ENV_NAME': ${missing[*]}
       fix with: $CONDA install -n $ENV_NAME -c conda-forge -c bioconda ${missing[*]}"
ok "programs: ${need[*]}"
[ "$SETUP_ONLY" = 1 ] && { say "Environment ready: $CONDA activate $ENV_NAME"; exit 0; }

# ======================================================================== 2. inputs
say "Inputs"
[ -n "$NAME" ] || die "--name is required"
[ -n "$REF" ]  || die "--ref is required (your assembly, FASTA)"
[ ${#WGS[@]} -gt 0 ] || die "at least one --wgs run is required (the contigs are assembled from the reads)"
[ ${#HIC[@]} -gt 0 ] || die "at least one --hic run is required (R1:R2)"
[ -s "$REF" ] || die "reference not found: $REF"
REF="$(abspath "$REF")"

# first read name of a fastq(.gz), without the /1 /2 suffix and the comment
first_id() { { case "$1" in *.gz) gzip -dc "$1" 2>/dev/null;; *) cat "$1";; esac; } | head -1 | awk '{print $1}' | sed 's#/[12]$##'; }
check_fastq() {      # file -> absolute path, after checking that it looks like FASTQ
  local f="$1"
  [ -s "$f" ] || die "reads not found or empty: $f"
  local h; h="$({ case "$f" in *.gz) gzip -dc "$f" 2>/dev/null;; *) cat "$f";; esac; } | head -c 200 || true)"
  [ -n "$h" ] || h="$(head -c 200 "$f")"      # not gzip after all (or an LFS pointer named .gz)
  case "$h" in
    @*) :;;
    "version https://git-lfs"*) die "$f is a Git LFS pointer, not reads (git lfs pull)";;
    *) die "$f does not look like FASTQ (first character: '${h:0:1}')";;
  esac
  abspath "$f"
}
norm_runs() {        # "R1:R2" or "FILE" -> absolute paths; pairs checked
  local kind="$1" run="$2" out="" a b
  if [ "${run#*:}" != "$run" ]; then
    a="$(check_fastq "${run%%:*}")" || exit 1
    b="$(check_fastq "${run#*:}")" || exit 1
    [ "$a" != "$b" ] || die "$kind: R1 and R2 are the same file ($a)"
    if [ "$(first_id "$a")" != "$(first_id "$b")" ]; then
      warn "$kind: the first reads of R1 and R2 have different names ($(first_id "$a") / $(first_id "$b")): are they mates?"
    fi
    out="$a:$b"
  else
    [ "$kind" = "Hi-C" ] && die "Hi-C runs must be paired (R1:R2): $run"
    out="$(check_fastq "$run")" || exit 1
  fi
  printf '%s' "$out"
}
WGS_ARG=""; for r in "${WGS[@]}"; do x="$(norm_runs WGS "$r")" || exit 1; WGS_ARG="${WGS_ARG:+$WGS_ARG,}$x"; ok "WGS  $x"; done
HIC_ARG=""; for r in "${HIC[@]}"; do x="$(norm_runs Hi-C "$r")" || exit 1; HIC_ARG="${HIC_ARG:+$HIC_ARG,}$x"; ok "Hi-C $x"; done
TOTAL=0
for f in $(printf '%s,%s' "$WGS_ARG" "$HIC_ARG" | tr ',:' '\n\n'); do TOTAL=$((TOTAL + $(fsize "$f"))); done
[ "${WGS_ARG#* }" = "$WGS_ARG" ] && [ "${HIC_ARG#* }" = "$HIC_ARG" ] || warn "a path contains a space: rename the folder if a step fails"
[ -z "$KNOWN" ] || { [ -s "$KNOWN" ] || die "--known: file not found: $KNOWN"; KNOWN="$(abspath "$KNOWN")"; }
if [ -z "$ENZYMES" ] && [ -z "$HIC_PROTOCOL" ]; then
  warn "neither --hic-protocol nor --enzymes: hicstuff will use DpnII,HinfI (Arima). Wrong for Omni-C (dnase) or a single enzyme"
fi

# ======================================================================== 3. sequence table of the reference
mkdir -p "$OUTDIR"; OUTDIR="$(cd "$OUTDIR" && pwd -P)"
if [ -n "$CHROMS" ]; then
  [ -s "$CHROMS" ] || die "--chroms: file not found: $CHROMS"
  CHROMS="$(abspath "$CHROMS")"
else
  CHROMS="$OUTDIR/reference_sequences.csv"
  say "Sequence table of the reference -> $CHROMS"
  py="$(mktemp -t kontiguity_seqtable.XXXXXX)"
  cat > "$py" <<'PY'
import gzip, re, sys
ref, out, minlen, mito, plast = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
mito = [x for x in mito.split(",") if x]; plast = [x for x in plast.split(",") if x]
op = gzip.open if ref.endswith(".gz") else open
lens, desc, cur = {}, {}, None
with op(ref, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:].split()[0]; lens[cur] = 0; desc[cur] = line[1:].strip()
        elif cur:
            lens[cur] += len(line.strip())
missing = [x for x in mito + plast if x not in lens]
if missing:
    sys.exit(f"error: not in the reference: {', '.join(missing)} (first word of the FASTA headers)")
org = re.compile(r"mitochondri|\bmito|chloroplast|plastid|apicoplast", re.I)
auto = not mito and not plast            # no id given: organelles recognised from the FASTA headers
rows, found = [], []
for i, L in lens.items():
    m = org.search(desc[i]) if auto else None
    if i in mito or (m and "mito" in m.group(0).lower()):
        t, n = "organelle", "mitochondrion"
    elif i in plast or m:
        t, n = "organelle", "plastid"
    elif L >= minlen:
        t, n = "chromosome", i
    else:
        t, n = "unplaced", i
    if m:
        found.append(f"{i} ({n})")
    rows.append((i, t, n))
with open(out, "w") as fh:
    fh.write("id,sequence_type,sequence_name\n")
    for r in rows: fh.write(",".join(r) + "\n")
nc = sum(r[1] == "chromosome" for r in rows); no = sum(r[1] == "organelle" for r in rows)
print(f"    {nc} chromosome(s) >= {minlen:,} bp, {no} organelle(s), {len(rows) - nc - no} other sequence(s) (candidates)")
if found:
    print(f"    organelle(s) recognised from the FASTA headers: {', '.join(found)} (--mito / --plastid to choose)")
if not no:
    print("    !!  no organelle: localisation not computed (no NUCLEAR_UNANCHORED call). Give --mito ID if the "
          "mitochondrion is in the assembly")
PY
  "${KRUN[@]}" python "$py" "$REF" "$CHROMS" "$HOST_MIN_LEN" "$(IFS=,; echo "${MITO[*]-}")" "$(IFS=,; echo "${PLASTID[*]-}")" \
    || { rm -f "$py"; die "could not write the sequence table"; }
  rm -f "$py"
fi

# ======================================================================== 4. machine: threads, disk, memory
say "Machine"
if [ -z "$THREADS" ]; then
  n="$(getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)"
  THREADS=$(( n > 1 ? n - 1 : 1 ))
fi
ok "$THREADS threads"
if [ "$OS" = "Darwin" ]; then mem=$(( $(sysctl -n hw.memsize) )); else mem=$(( $(awk '/MemTotal/{print $2}' /proc/meminfo) * 1024 )); fi
ok "memory $(human "$mem")"
gsize="$(fsize "$REF")"
case "$REF" in *.gz) gsize=$((gsize * 3));; esac
case "$tech_all" in *hifi*|*clr*|*ont*)
  # Flye: roughly 0.1-0.2 GB per Mb of assembled read bin; the bin is a small part of the genome, but
  # very repeated organelles / rDNA can make it large
  [ "$mem" -lt $((16 * 1024**3)) ] && warn "long reads with < 16 GB of memory: Flye may run out of memory";;
esac
[ "$mem" -lt $((8 * 1024**3)) ] && warn "< 8 GB of memory: the minimap2 index of a large genome (> 500 Mb) may not fit"
space_dir="${TMPDIR_K:-$OUTDIR}"; mkdir -p "$space_dir"
free=$(( $(df -Pk "$space_dir" | awk 'NR==2{print $4}') * 1024 ))
needd=$(( TOTAL / 2 + gsize * 6 ))       # local reads read in place: Hi-C BAM/pairs of one run + indexes + map
ok "reads $(human "$TOTAL"), free space in $space_dir: $(human "$free") (needs about $(human "$needd"))"
[ "$free" -gt "$needd" ] || warn "probably not enough disk space: add --tmp-dir /a/bigger/disk, or -- --no-tmp"

# ======================================================================== 5. the command
CMD=(kontiguity run -o "$OUTDIR" -n "$NAME" -r "$REF" --chroms "$CHROMS"
     --wgs "$WGS_ARG" --wgs-tech "$WGS_TECH" --hic "$HIC_ARG"
     -t "$THREADS" --host-min-len "$HOST_MIN_LEN" -v)
[ -n "$HIC_PROTOCOL" ] && CMD+=(--hic-protocol "$HIC_PROTOCOL")
[ -n "$ENZYMES" ]      && CMD+=(--enzymes "$ENZYMES")
[ -n "$KNOWN" ]        && CMD+=(--known "$KNOWN")
[ -n "$TMPDIR_K" ]     && CMD+=(--tmp-dir "$(cd "$TMPDIR_K" && pwd -P)")
[ -n "$FROM" ]         && CMD+=(--from "$FROM")
[ -n "$TO" ]           && CMD+=(--to "$TO")
[ ${#EXTRA[@]} -gt 0 ] && CMD+=("${EXTRA[@]}")

say "Command"
printf '    %s activate %s\n    ' "$CONDA" "$ENV_NAME"; printf '%q ' "${CMD[@]}"; printf '\n'
[ "$CHECK_ONLY" = 1 ] && { say "Checks done (--check-only): nothing run"; exit 0; }
if [ "$YES" != 1 ] && [ -t 0 ]; then
  printf '\n%s' "Start? It takes hours to days; it can be stopped (Ctrl-C) and resumed with the same command [Y/n] "
  read -r a; case "$a" in n|N|no|non) exit 0;; esac
fi
[ -t 1 ] && [ -z "${TMUX:-}${STY:-}" ] && warn "not in tmux/screen: closing this terminal stops the run (or: nohup bash $0 ... -y &)"

# ======================================================================== 6. run
say "Running (log: $OUTDIR/logs/kontiguity.log)"
start=$(date +%s)
set +e
"${KRUN[@]}" "${CMD[@]}"
rc=$?
set -e
el=$(( $(date +%s) - start ))
printf '\n'
"${KRUN[@]}" kontiguity status -o "$OUTDIR" || true
if [ $rc -ne 0 ]; then
  die "kontiguity stopped (code $rc) after $((el / 3600)) h $((el % 3600 / 60)) min. See $OUTDIR/logs/kontiguity.log
       and the step log under $OUTDIR/<Species>/work/.../logs/. Re-run the same command to resume."
fi

# ======================================================================== 7. results
sp="$(printf '%s' "$NAME" | sed 's/ /_/g')"
say "Done in $((el / 3600)) h $((el % 3600 / 60)) min"
for f in "$OUTDIR/strong_candidates.tsv" "$OUTDIR/species_summary.tsv" \
         "$OUTDIR/$sp/$sp.classification.tsv" "$OUTDIR/$sp/$sp.centromeres.png" "$OUTDIR/$sp/$sp.mcool"; do
  [ -e "$f" ] && ok "$f"
done
[ -d "$OUTDIR/$sp/figures" ] && ok "$OUTDIR/$sp/figures/  (one describe figure per candidate)"
if [ -s "$OUTDIR/strong_candidates.tsv" ]; then
  n=$(( $(wc -l < "$OUTDIR/strong_candidates.tsv") - 1 ))
  say "$n strong candidate(s):"; column -t -s $'\t' "$OUTDIR/strong_candidates.tsv" 2>/dev/null | head -15 || head -15 "$OUTDIR/strong_candidates.tsv"
fi
