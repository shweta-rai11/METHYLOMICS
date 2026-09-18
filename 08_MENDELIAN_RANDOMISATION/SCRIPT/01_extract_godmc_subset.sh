#!/usr/bin/env bash
# =============================================================================
# 01_extract_godmc_subset.sh -- pre-extract every GoDMC association row for the
# module x DMR candidate CpGs of BOTH sexes (07_MODULE_DMR_CONVERGENCE), plus
# the rsid-lookup rows for their SNPs, into two small CSVs in data/processed/.
# The MR screen (02_mr_instrument_prep.R, 03_mr_screen.R, 04_mr_coloc.R) then
# reads those with a plain fread(); nothing downstream touches the 6.3 GB
# assoc_meta_all.csv.gz again.
#
# Design change vs the earlier version of this script: MR is now run BEFORE
# feature selection as a screen of all ~2,000 candidate CpGs (the same
# position it has in the transcriptomics chapter), not after it on the
# ~30-CpG final panels. Matching is therefore done with awk on the first
# (cpg) field against a hash of the candidate ids -- constant time per line
# however many CpGs are screened -- instead of grep -f with anchored regex
# patterns, which BSD grep handles poorly once the pattern list is long.
#
# Inputs (user-supplied, http://fileserve.mrcieu.ac.uk/mqtl/):
#   data/raw/godmc/assoc_meta_all.csv.gz   data/raw/godmc/snps.csv.gz
# Outputs: data/processed/godmc_candidate_rows.csv, godmc_snp_rsid_lookup.csv
# =============================================================================
set -euo pipefail
export LC_ALL=C
ROOT="${METH_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}"
GODMC_DIR="$ROOT/data/raw/godmc"; PROC_DIR="$ROOT/data/processed"; mkdir -p "$PROC_DIR"
ASSOC="$GODMC_DIR/assoc_meta_all.csv.gz"; SNPS="$GODMC_DIR/snps.csv.gz"
for f in "$ASSOC" "$SNPS"; do
  [ -f "$f" ] || { echo "ERROR: $f not found -- download from http://fileserve.mrcieu.ac.uk/mqtl/" >&2; exit 1; }
done
WORK=$(mktemp -d); trap 'rm -rf "$WORK"' EXIT

# candidate ids, quoted exactly as GoDMC writes its cpg field ("cg...").
# Module color is not hardcoded (07_MODULE_DMR_CONVERGENCE picks each sex's
# top module dynamically by lowest FDR, so the name can change between
# reruns) -- glob for the one matching file per sex instead.
CONV_DIR="$ROOT/07_MODULE_DMR_CONVERGENCE/TABLE"
CAND_F=$(ls "$CONV_DIR"/*_module_x_dmr_common_probes_female.csv)
CAND_M=$(ls "$CONV_DIR"/*_module_x_dmr_common_probes_male.csv)
cat "$CAND_F" "$CAND_M" \
  | grep '^cg' | sort -u | sed 's/.*/"&"/' > "$WORK/keys.txt"
N=$(wc -l < "$WORK/keys.txt" | tr -d ' ')
echo "[$(date +%H:%M:%S)] $N candidate CpGs (union of both sexes' module x DMR convergence sets)"

OUT_ROWS="$PROC_DIR/godmc_candidate_rows.csv"; OUT_SNPS="$PROC_DIR/godmc_snp_rsid_lookup.csv"
echo "[$(date +%H:%M:%S)] pass 1/2: single scan of assoc_meta_all.csv.gz (expect a few minutes)"
gzcat "$ASSOC" | awk -F',' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' "$WORK/keys.txt" - > "$OUT_ROWS"
N_ROWS=$(( $(wc -l < "$OUT_ROWS") - 1 ))
N_CPG=$(cut -d',' -f1 "$OUT_ROWS" | tail -n +2 | sort -u | wc -l | tr -d ' ')
echo "[$(date +%H:%M:%S)] $N_ROWS association rows for $N_CPG/$N candidate CpGs with any GoDMC row"

echo "[$(date +%H:%M:%S)] pass 2/2: rsid lookup for the matched SNPs"
cut -d',' -f2 "$OUT_ROWS" | tail -n +2 | sort -u > "$WORK/snp_keys.txt"
gzcat "$SNPS" | awk -F',' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' "$WORK/snp_keys.txt" - > "$OUT_SNPS"
N_SNP=$(( $(wc -l < "$OUT_SNPS") - 1 ))
echo "[$(date +%H:%M:%S)] DONE: $N_SNP rsid rows -> $OUT_SNPS ; $N_ROWS rows -> $OUT_ROWS"
