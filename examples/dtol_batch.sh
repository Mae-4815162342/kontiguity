#!/bin/bash
# Test kontiguity on a batch of species: species N to N+COUNT-1 of a species table, from the Darwin Tree of
# Life (default) or from ENA / SRA for a clade:  DATABASE=ena CLADE=Amoebozoa bash dtol_batch.sh 1 5
#
#   bash dtol_batch.sh N COUNT            run the batch (Snakemake; SLURM or this machine, see EXECUTOR)
#   bash dtol_batch.sh N COUNT dryrun     list the species of the batch and the jobs, run nothing
#   bash dtol_batch.sh N COUNT status     progress of the species of the batch
#   bash dtol_batch.sh N COUNT report     summary table of the batch (calls per species, candidates, times)
#
#   e.g.  bash dtol_batch.sh 1 5      species 1 to 5      bash dtol_batch.sh 6 5      species 6 to 10
#
# N counts from 1, in the order of the table (one species may have several rows: one per assembly).
# All batches share one output directory: a batch already run is not redone (only its unfinished jobs),
# and batches can follow each other or run at the same time (separate Snakemake runs, see LOCK below).
# The table is built at the first call (kontiguity species, needs internet) and then reused.
set -euo pipefail

# ============================================================== TO EDIT
OUTDIR="${OUTDIR:-$HOME/dtol_test}"                # results of every batch: <OUTDIR>/<Species>/, batches/, workflow/
DATABASE="${DATABASE:-dtol}"                    # dtol | ena (= sra): where the species come from
CLADE="${CLADE:-}"                              # e.g. Amoebozoa, Saccharomycotina, 554915 (needed with ena)
MAX_SPECIES="${MAX_SPECIES:-0}"                 # species in the table (0: all of the clade)
TABLE="${TABLE:-}"                              # an existing table; "" = <OUTDIR>/<database>[_<clade>].tsv (built if missing)
if [ "$DATABASE" = dtol ]; then
    SPECIES_OPTS=(--primary-only --wgs-tech hifi)   # options of 'kontiguity species' when the table is built
else
    SPECIES_OPTS=(--max-runs 2)                     # ENA: at most 2 Hi-C and 2 WGS runs per species
fi
EXECUTOR="${EXECUTOR:-slurm}"                        # slurm | local
PARTITION="${PARTITION:-<partition>}"                 # SLURM only
ACCOUNT=""                              # SLURM account ("" if your cluster does not use one)
QOS=""                                  # SLURM QOS ("" = default)
SBATCH_EXTRA=""                         # other sbatch options of every job, e.g. "--nice=100"
MAX_JOBS=20                             # jobs submitted at once (all batches of this output together)
TMP_DIR="${TMP_DIR-}"                   # space for the bulky files, visible from every node, e.g. /scratch/$USER/kt
                                        # ("" = inside OUTDIR); a $VARIABLE must be defined where you run this
NO_TMP=true                             # delete read bins, Hi-C pairs as soon as they are no longer needed
LOCAL_CORES=${LOCAL_CORES:-8}                           # EXECUTOR=local: cores used by Snakemake
RES=()                                  # job resources, e.g. ("align-hic=16,32,24" "analyse=8,64,24")
EXTRA=()                                # other kontiguity options, e.g. (--known 2micron.fa --min-mapq 20)
# (OUTDIR, TABLE, EXECUTOR, PARTITION, LOCAL_CORES and TMP_DIR can also be set in the environment:
#  EXECUTOR=local OUTDIR=~/test bash dtol_batch.sh 1 3; DATABASE, CLADE, MAX_SPECIES too)
# ====================================================================

usage() { sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
[ $# -ge 2 ] || usage
N=$1; COUNT=$2; ACTION=${3:-run}
[[ "$N" =~ ^[0-9]+$ && "$N" -ge 1 && "$COUNT" =~ ^[0-9]+$ && "$COUNT" -ge 1 ]] || { echo "N and COUNT: integers >= 1" >&2; usage; }
case "$ACTION" in run|dryrun|status|report) ;; *) usage;; esac
if [ "$EXECUTOR" = slurm ] && [ "$PARTITION" = "<partition>" ] && [ "$ACTION" != status ] && [ "$ACTION" != report ]; then
    echo "set PARTITION (or EXECUTOR=local) in the 'TO EDIT' block of $0" >&2; exit 1
fi
command -v kontiguity >/dev/null || { echo "kontiguity not found: conda activate kontiguity" >&2; exit 1; }

LAST=$((N + COUNT - 1))
mkdir -p "$OUTDIR/batches"
OUTDIR=$(cd "$OUTDIR" && pwd)
B="$OUTDIR/batches/batch_${N}-${LAST}"
TABLE=${TABLE:-$OUTDIR/${DATABASE}${CLADE:+_${CLADE// /_}}.tsv}

# ---------------------------------------------------------------- the species table (once)
if [ ! -s "$TABLE" ]; then
    echo "==> building the species table $TABLE ($DATABASE${CLADE:+, clade $CLADE})"
    kontiguity species --database "$DATABASE" ${CLADE:+--clade "$CLADE"} --max-species "$MAX_SPECIES" \
        -o "$TABLE" "${SPECIES_OPTS[@]}" -v
fi

# ---------------------------------------------------------------- the batch: rows of species N..LAST
if [ ! -s "$B.tsv" ]; then
    python - "$TABLE" "$N" "$LAST" "$B" <<'PY'
import sys
import pandas as pd
table, n, last, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
sep = "\t" if table.endswith((".tsv", ".txt")) else ","
t = pd.read_csv(table, sep=sep, dtype=str, keep_default_na=False)
col = "name" if "name" in t.columns else "species"
species = list(dict.fromkeys(t[col]))
if n > len(species):
    sys.exit(f"the table has {len(species)} species: nothing from {n} on")
batch = species[n - 1:last]
t[t[col].isin(batch)].to_csv(out + ".tsv", sep="\t", index=False)
with open(out + ".species", "w") as fh:
    fh.write("\n".join(batch) + "\n")
print(f"species {n} to {n + len(batch) - 1} of {len(species)} ({len(t[t[col].isin(batch)])} assemblies):")
for i, s in enumerate(batch, n):
    print(f"  {i:5d}  {s}")
PY
else
    echo "batch $N-$LAST (from $B.tsv):"; nl -v "$N" -w 7 -s "  " "$B.species"
fi

# species folders of the batch (as kontiguity names them)
folders() {
    python - "$B.species" <<'PY'
import sys
from kontiguity.samples import slug
print(",".join(slug(l.strip()) for l in open(sys.argv[1]) if l.strip()))
PY
}
UNITS=$(folders)

snake() {
    local prof="$OUTDIR/workflow/profiles/$EXECUTOR"
    local opts=(-s "$OUTDIR/workflow/Snakefile" --configfile "$OUTDIR/workflow/config.yaml" --profile "$prof"
                --config units="$UNITS")
    [ "$EXECUTOR" = local ] && opts+=(--cores "$LOCAL_CORES")
    # several batches at once: Snakemake locks the output directory; --nolock is safe here because the
    # batches share no job (each one only targets its own species)
    snakemake "${opts[@]}" --nolock "$@"
}

case "$ACTION" in
status)
    IFS=, read -ra U <<< "$UNITS"; args=(); for u in "${U[@]}"; do args+=(-u "$u"); done
    kontiguity status -o "$OUTDIR" "${args[@]}"
    exit 0 ;;
report)
    python - "$OUTDIR" "$UNITS" "$B" <<'PY'
import glob, json, os, sys
import pandas as pd
out, units, b = sys.argv[1], sys.argv[2].split(","), sys.argv[3]
calls = ["STRONG_CANDIDATE", "WEAK_SIGNAL", "NUCLEAR_UNANCHORED", "CHROMOSOMAL_FRAGMENT", "ORGANELLE_LIKE",
         "CENTROMERE_LIKE", "OTHER", "NOT_EVALUABLE"]
rows, cands = [], []
for sp in units:
    d = dict(species=sp)
    reps = glob.glob(os.path.join(out, sp, "*.classification.tsv"))
    if not reps:
        d["state"] = "finalized" if os.path.isfile(os.path.join(out, sp, ".kontiguity", "finalize.done")) else "not finished"
    for rep in reps:
        t = pd.read_csv(rep, sep="\t", low_memory=False)
        d["state"] = "done"
        d["contigs"] = d.get("contigs", 0) + len(t)
        for c in calls:
            d[c] = d.get(c, 0) + int((t.call == c).sum())
        k = t[t.call.isin(calls[:3])]
        if len(k):
            cands.append(k.assign(species=sp))
    for hs in glob.glob(os.path.join(out, sp, ".kontiguity", "*", "hic_stats.json")):
        h = json.load(open(hs))
        d["hic_read_pairs"] = d.get("hic_read_pairs", 0) + int(h.get("read_pairs") or 0)
        d["hic_pairs_used"] = d.get("hic_pairs_used", 0) + int(h.get("pairs_used") or 0)
    rows.append(d)
r = pd.DataFrame(rows).fillna(0)
for c in r.columns:
    if c not in ("species", "state"):
        r[c] = r[c].astype(int)
r.to_csv(b + ".report.tsv", sep="\t", index=False)
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(r.to_string(index=False))
if cands:
    c = pd.concat(cands, ignore_index=True)
    keep = [x for x in ("species", "id", "length", "call", "p_hitchhiker", "estimated_copies", "circular",
                        "hic_trans_contacts") if x in c.columns]
    c[keep].to_csv(b + ".candidates.tsv", sep="\t", index=False)
    print(f"\n{len(c)} candidate(s) (strong / weak / nuclear unanchored) -> {b}.candidates.tsv")
print(f"\n-> {b}.report.tsv; job logs: {out}/workflow/logs/ ; figures: {out}/<Species>/figures/")
PY
    exit 0 ;;
esac

# ---------------------------------------------------------------- plan + workflow (only this batch is planned)
opts=(-o "$OUTDIR" --table "$B.tsv" --max-jobs "$MAX_JOBS" --tmp-dir "$TMP_DIR")   # "" clears a remembered one
[ "$NO_TMP" = true ] && opts+=(--no-tmp)
if [ "$EXECUTOR" = slurm ]; then
    opts+=(--slurm-partition "$PARTITION")
    [ -n "$ACCOUNT" ] && opts+=(--slurm-account "$ACCOUNT")
    [ -n "$QOS" ] && opts+=(--slurm-qos "$QOS")
    [ -n "$SBATCH_EXTRA" ] && opts+=(--slurm-extra "$SBATCH_EXTRA")
fi
for r in "${RES[@]}"; do opts+=(--res "$r"); done
echo "==> planning the batch (ENA, Logan)"
kontiguity workflow "${opts[@]}" "${EXTRA[@]}" | head -4

if [ "$ACTION" = dryrun ]; then
    snake -n | grep -E "^(job|align|contigs|analyse|total|Nothing)|count" | awk "!seen[\$0]++" | head -20
    exit 0
fi

echo "==> running batch $N-$LAST ($EXECUTOR); log: $B.snakemake.log"
[ "$EXECUTOR" = slurm ] && [ -t 1 ] && [ -z "${TMUX:-}${STY:-}" ] && \
    echo "    (not in tmux / screen: closing this terminal stops Snakemake; the jobs already submitted go on)"
start=$(date +%s)
set +e
snake 2>&1 | tee "$B.snakemake.log" | grep --line-buffered -E "^\[|Error|error:|Finished job|steps \(|Nothing to be done"
rc=${PIPESTATUS[0]}
set -e
el=$(( $(date +%s) - start ))
echo "==> batch $N-$LAST: $([ $rc -eq 0 ] && echo done || echo "FAILED (code $rc)") in $((el / 3600)) h $((el % 3600 / 60)) min"
bash "$0" "$N" "$COUNT" report
if [ $rc -ne 0 ]; then
    # the error of every job of this run that failed: end of its log
    n=0
    for f in $(find "$OUTDIR/workflow/logs" -name '*.log' -newermt "@$start" 2>/dev/null | sort); do
        grep -q -E "FAILED|Traceback|Error" "$f" || continue
        n=$((n + 1)); [ $n -le 5 ] || continue
        echo; echo "----- failed job: $f"
        grep -E "FAILED|Error|error" "$f" | grep -v "^\s*$" | tail -3
        echo "  ..."; tail -15 "$f" | sed 's/^/  /'
    done >&2
    [ $n -gt 5 ] && echo "($n failed jobs, 5 shown)" >&2
    echo "failed jobs: grep -l -i error $OUTDIR/workflow/logs/*.log ; run the same command again to resume" >&2
fi
exit $rc
