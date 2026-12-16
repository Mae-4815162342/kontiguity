#!/bin/bash
# Plasmid search on the Darwin Tree of Life with kontiguity, on a SLURM cluster, through Snakemake.
#
# 1. Fill in the variables of the "TO EDIT" block below.
# 2. Run the phases one after the other, from a login node (in tmux / screen for 'pilot' and 'all'):
#
#      bash dtol_workflow.sh table       # build the DToL sample table (needs internet)
#      bash dtol_workflow.sh workflow    # plan the jobs (ENA, Logan: needs internet) and write the workflow
#      bash dtol_workflow.sh dryrun      # what Snakemake would submit
#      bash dtol_workflow.sh pilot       # run 2 species only, to validate the setup
#      bash dtol_workflow.sh all         # run everything; can be started again at any time: only the jobs
#                                        # not finished are submitted again, each resuming where it stopped
#      bash dtol_workflow.sh status      # progress of every unit
#      bash dtol_workflow.sh candidates  # gather the STRONG_CANDIDATE / WEAK_SIGNAL contigs in one table
#
# Jobs per unit (species x assembly): one per WGS run not covered by Logan (usually none: HiFi runs are in
# Logan), one 'contigs', one per Hi-C run, one 'analyse'. At most MAX_JOBS are submitted at once.
# The reads are downloaded by the jobs (aria2c from ENA, into --tmp-dir, deleted once used): the compute
# nodes need access to the internet (ENA over HTTPS, Logan on AWS S3).
set -euo pipefail

# ============================================================== TO EDIT
PARTITION="<partition>"                 # SLURM partition
ACCOUNT=""                              # SLURM account ("" if your cluster does not use one)
QOS=""                                  # SLURM QOS ("" = default)
SBATCH_EXTRA=""                         # other sbatch options of every job, e.g. "--nice=100 --constraint=avx2"
SETUP=""                                # shell line at the start of every job ("" = the environment of snakemake)
OUTDIR="$HOME/dtol_plasmids"            # results: <OUTDIR>/<Species>/ (reference, contigs, .mcool, tables, figures, one log)
# temporary space, visible from EVERY node (read bins, Hi-C BAM and pairs while a run is processed)
TMP_DIR='$SCRATCH/kontiguity'
NO_TMP=true                             # delete read bins, pairs and .mcool as soon as they are no longer needed
MAX_JOBS=20                             # jobs submitted at once (the fair-share of your lab thanks you)
MAX_GB_PER_JOB=200                      # runs with more bases are aligned in several jobs (each < 24 h)
# resources of a job type, 'job=threads,memGB,hours' (defaults: align-wgs 16,32,24 contigs 16,64,24
# align-hic 16,32,24 analyse 8,64,24), e.g. ("align-hic=32,48,24")
RES=()
WGS_TECH="hifi"                         # WGS technologies kept: hifi | hifi,clr,ont | ... ("" = all)
PILOT_SPECIES=()                        # species for 'pilot' (folder names, e.g. Vespula_vulgaris); empty = first 2
EXTRA=()                                # other kontiguity options, e.g. (--no-logan --min-mapq 20)
# ====================================================================

TABLE="$OUTDIR/dtol.tsv"
W="$OUTDIR/workflow"
mkdir -p "$OUTDIR"
if grep -qE '^[A-Z_]+="<' "$0"; then
    echo "edit the variables of the 'TO EDIT' block of $0 first:" >&2
    grep -E '^[A-Z_]+="<' "$0" >&2
    exit 1
fi
snake() { snakemake -s "$W/Snakefile" --configfile "$W/config.yaml" "$@"; }

case "${1:-}" in
table)
    kontiguity dtol -o "$TABLE" --primary-only ${WGS_TECH:+--wgs-tech "$WGS_TECH"} -v ;;
workflow)
    opts=(-o "$OUTDIR" --table "$TABLE" --tmp-dir "$TMP_DIR" --max-jobs "$MAX_JOBS" --max-gb-per-job "$MAX_GB_PER_JOB"
          --slurm-partition "$PARTITION")
    [ -n "$ACCOUNT" ] && opts+=(--slurm-account "$ACCOUNT")
    [ -n "$QOS" ] && opts+=(--slurm-qos "$QOS")
    [ -n "$SBATCH_EXTRA" ] && opts+=(--slurm-extra "$SBATCH_EXTRA")
    [ -n "$SETUP" ] && opts+=(--setup "$SETUP")
    [ "$NO_TMP" = true ] && opts+=(--no-tmp)
    for r in "${RES[@]}"; do opts+=(--res "$r"); done
    kontiguity workflow "${opts[@]}" "${EXTRA[@]}" ;;
dryrun)
    snake --profile "$W/profiles/slurm" -n | tail -30 ;;
pilot)
    sp=("${PILOT_SPECIES[@]}")
    [ ${#sp[@]} -eq 0 ] && mapfile -t sp < <(cut -f3 "$OUTDIR/samples.tsv" | tail -n +2 | awk '!s[$0]++' | head -2)
    echo "pilot: ${sp[*]}"
    snake --profile "$W/profiles/slurm" --config units="$(IFS=,; echo "${sp[*]}")" ;;
all)
    snake --profile "$W/profiles/slurm" ;;
status)
    kontiguity status -o "$OUTDIR" ;;
candidates)
    python - "$OUTDIR" <<'PY'
import glob, sys
import pandas as pd
out = sys.argv[1]
t = [pd.read_csv(f, sep="\t", low_memory=False) for f in glob.glob(f"{out}/*/*.classification.tsv")]
t = pd.concat(t, ignore_index=True) if t else pd.DataFrame(columns=["call"])
t = t[t.call.isin(["STRONG_CANDIDATE", "WEAK_SIGNAL", "NUCLEAR_UNANCHORED"])]
t.to_csv(f"{out}/candidates_all_species.tsv", sep="\t", index=False)
print(t.groupby("call").size().to_string() if len(t) else "no candidate yet", f"\n-> {out}/candidates_all_species.tsv")
PY
    ;;
*)
    sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 1 ;;
esac
