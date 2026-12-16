#!/bin/bash
# End-to-end tests on simulated data (needs the conda environment of environment.yml; a few minutes; no network).
#   bash tests/run_e2e.sh [/path/to/workdir]
# The host genome is random by default; to simulate from the real S. cerevisiae chromosomes instead:
#   SIM_GENOME=GCF_000146045.2_R64_genomic.fna bash tests/run_e2e.sh
set -euo pipefail
W=$(mkdir -p "${1:-test_results}" && cd "${1:-test_results}" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
python "$HERE/sim/make_sim.py" "$W/sim" "${SIM_GENOME:-}"
S=$W/sim
IN=(-n "Saccharomyces simulatus" -r "$S/reference.fa" --chroms "$S/chromosomes.csv" --no-logan
    --wgs "$S/wgs_R1.fq.gz:$S/wgs_R2.fq.gz" --hic "$S/hic_R1.fq.gz:$S/hic_R2.fq.gz" --hic-protocol "Arima v2")
SMALL=(--res align-wgs=4,8,1 --res contigs=4,8,1 --res align-hic=4,8,1 --res analyse=4,8,1)

# 1. local files, short reads (minimap2 read bin, MEGAHIT), Hi-C cut at the ligation junctions + minimap2 +
#    hicstuff from the BAM files, through the Snakemake workflow on this machine
kontiguity workflow -o "$W/short" "${IN[@]}" --known "$S/truth.fa" "${SMALL[@]}"
snakemake -s "$W/short/workflow/Snakefile" --configfile "$W/short/workflow/config.yaml" \
    --profile "$W/short/workflow/profiles/local" --cores 4
# where did the simulated plasmid / bacteria / missing chromosome piece end up?
cat "$W"/short/*/*.known_hits.tsv
# a second run has nothing to do
snakemake -s "$W/short/workflow/Snakefile" --configfile "$W/short/workflow/config.yaml" -n | grep -q "Nothing to be done"

# 2. the same runs split into parts (--max-gb-per-job): 2 WGS parts, 3 Hi-C parts, the same pairs (to
#    0.01 %: the read bin is the same, but MEGAHIT gets its reads in another order, and may return a contig
#    on the other strand or a circular contig rotated, which moves a few pairs at its ends)
kontiguity run -o "$W/parts" "${IN[@]}" --max-gb-per-job 0.015 -t 4 --to map
python - "$W" <<'PY'
import glob, json, sys
w = sys.argv[1]
a = json.load(open(glob.glob(f"{w}/short/*/.kontiguity/*/hic_stats.json")[0]))
b = json.load(open(glob.glob(f"{w}/parts/*/work/*/hic/hic_stats.json")[0]))
assert len(b["pairs_per_run_part"]) == 3 and b["read_pairs"] == a["read_pairs"], (a, b)
assert abs(a["pairs"] - b["pairs"]) <= 1e-4 * a["pairs"] and abs(a["pcr_duplicates"] - b["pcr_duplicates"]) <= 5, (a, b)
print(f"parts: {b['pairs']:,} pairs in 3 parts, {a['pairs']:,} in one job")
PY

# 3. HiFi reads (minimap2 map-hifi, Flye + tandem circles), up to the new reference
kontiguity run -o "$W/hifi" -n "Saccharomyces simulatus" -r "$S/reference.fa" --chroms "$S/chromosomes.csv" \
    --wgs "$S/hifi.fq.gz" --wgs-tech hifi --hic "$S/hic_R1.fq.gz:$S/hic_R2.fq.gz" --no-logan -t 4 --to filter
cut -f1,3,5,11,12 "$W"/hifi/*/work/*/contigs/contigs_info.tsv

# 4. downloads from a mock ENA / Logan bucket / fasterq-dump (aria2c, MD5), through the workflow
python "$HERE/mock_network_run.py" "$S" "$W/mock"
for d in short parts hifi mock; do kontiguity status -o "$W/$d"; done
