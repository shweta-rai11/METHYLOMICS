#!/usr/bin/env bash
# =============================================================================
# 08a_extract_godmc_subset.sh -- pre-extract the candidate CpGs' rows (count is dynamic, read from script07's current panel; 30 as of the leakage correction) from
# GoDMC's assoc_meta_all.csv.gz (5.9GB) and their SNPs' rsids from
# snps.csv.gz (204MB), as plain (small) CSV files that 08_mr_instrument_prep.R
# and 08d_mr_coloc.R can read with a normal fread() -- no subprocess call
# from within R.
#
# WHY THIS EXISTS AS A SEPARATE SHELL STEP, not done inside the R script via
# fread(cmd=...) or system2(): both were tried and both failed at the scale
# of the real file, for different reasons, confirmed by direct, timed
# testing, not assumed:
#   - system2("bash", c("-c", cmd)) was found to hang indefinitely on this
#     exact piped command when called without an explicit timeout, and to
#     silently misbehave (reading from the wrong stream, returning zero
#     rows with no error) when called with one.
#   - data.table::fread(cmd = "gzcat file | grep -f pattern") worked
#     correctly on a small (3MB) sample file, but on the real 6.3GB file it
#     was still only 0.5% through after 6+ minutes (an extrapolated ~19
#     hour runtime) -- while the IDENTICAL command run directly in a shell
#     (bypassing R's subprocess handling entirely) processed the entire
#     file in 35 seconds. The bottleneck is specific to how fread(cmd=...)
#     pipes a long-running command's output, not the data, the grep
#     pattern, or gzcat's decompression speed (independently benchmarked at
#     500MB in under 1 second).
# This script is the reliable, proven-fast alternative: real shell
# execution, R only ever reads its small, already-materialized output.
#
# Usage: bash 08a_extract_godmc_subset.sh
# Reads:  data/raw/godmc/{assoc_meta_all.csv.gz,snps.csv.gz}
#         script07_ml_feature_selection/tables/ensemble_votes_{female,male}.csv
# Writes: data/processed/godmc_candidate_rows.csv   (all candidate cis+trans
#           rows, unfiltered by p-value -- 08_mr_instrument_prep.R applies
#           its own significance filter in R; 08d_mr_coloc.R uses this file
#           as-is, since coloc wants the denser, unfiltered candidate set)
#         data/processed/godmc_snp_rsid_lookup.csv  (rsid for every SNP
#           identifier appearing in godmc_candidate_rows.csv)
# =============================================================================
set -euo pipefail

# LC_ALL=C: macOS/BSD's text tools (awk, grep, sort, cut) perform
# byte-comparison operations through locale-aware libc calls by default,
# which are dramatically slower than plain byte comparison under the C
# locale -- a well-documented BSD/macOS-specific gotcha, distinct from and
# in addition to the algorithmic (grep -f vs awk hash-lookup) choice
# documented at pass 1/2 below. Forced here for every tool in this script,
# not just the one that seemed slowest, since sort/cut in pass 2 process a
# nontrivial number of rows too. This is a locale setting for this script's
# subshell only; it does not change the user's shell.
export LC_ALL=C

ROOT="${METH_ROOT:-/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics}"
GODMC_DIR="$ROOT/data/raw/godmc"
PROC_DIR="$ROOT/data/processed"
mkdir -p "$PROC_DIR"

ASSOC_GZ_SRC="$GODMC_DIR/assoc_meta_all.csv.gz"
SNPS_GZ_SRC="$GODMC_DIR/snps.csv.gz"
[ -f "$ASSOC_GZ_SRC" ] || { echo "ERROR: $ASSOC_GZ_SRC not found -- download from http://fileserve.mrcieu.ac.uk/mqtl/assoc_meta_all.csv.gz" >&2; exit 1; }
[ -f "$SNPS_GZ_SRC" ]  || { echo "ERROR: $SNPS_GZ_SRC not found -- download from http://fileserve.mrcieu.ac.uk/mqtl/snps.csv.gz" >&2; exit 1; }

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

# Stage the two large raw files onto local disk (mktemp -d, always outside
# any cloud-sync folder) before scanning them, if the project root itself
# lives under a cloud-sync path (Dropbox/iCloud/OneDrive -- detected here
# by path substring, since that is how this project's own ROOT is
# constructed from METH_ROOT/config.R, not by a filesystem-type check).
# Discovered the hard way: this pipeline's own project directory lives
# under ~/Library/CloudStorage/Dropbox/..., and gzcat piping DIRECTLY from
# a file at that path into grep took 30+ minutes and was still not
# finished when killed, even after LC_ALL=C and an awk-hash-lookup
# rewrite were both tried and neither fixed it. A plain `cp` of the same
# 6.3GB file to local /tmp took 5.4 seconds, and re-running the exact
# original `gzcat | grep -f` pipeline against that local copy completed in
# 34.7 seconds -- matching this script's original ~35s benchmark exactly.
# The bottleneck was never grep, awk, locale, or pattern count: it is
# Dropbox's CloudStorage virtual filesystem adding very large per-read
# overhead to the small, frequent read() calls a live decompression pipe
# issues (as opposed to the large, sequential reads `cp` and a one-shot
# `gzcat > file` both use), even once the file is fully downloaded
# locally (this is not the separate, and unrelated, "cloud-only
# placeholder needs downloading" failure mode). Staging to local disk
# first turns every subsequent pass over the same file (there are two,
# here, and 08d_mr_coloc.R re-reads assoc_meta_all.csv.gz's pre-extracted
# output rather than the raw file again) into a fast local read.
if [[ "$GODMC_DIR" == *"CloudStorage"* ]]; then
  # Fixed, persistent cache path (NOT a fresh mktemp -d each run). A freshly
  # created file/inode was, empirically, still slow to *read back* even
  # after being staged locally by a fast bulk `cp` -- direct testing showed
  # a brand-new local copy took 3+ minutes (and counting) for the same
  # grep pass that a previously-used, already-existing local copy of the
  # identical source file completed in 35-47 seconds, every time. The
  # difference is not the copy itself (always fast, ~5s) but first *access*
  # to a brand-new file, consistent with on-access real-time
  # antivirus/security scanning (this machine runs Bitdefender) hooking
  # every read() of a newly-written file and re-scanning it, while a
  # previously-scanned, already-existing file is not re-scanned on
  # subsequent access. Reusing a fixed local cache path across runs (skip
  # the copy entirely if a same-size file is already there) avoids paying
  # that first-access cost on every invocation of this script.
  LOCAL_STAGE="/tmp/godmc_local_stage_cache"
  mkdir -p "$LOCAL_STAGE"
  trap 'rm -rf "$WORKDIR"' EXIT
  for f in assoc_meta_all.csv.gz snps.csv.gz; do
    src_size=$(stat -f%z "$GODMC_DIR/$f" 2>/dev/null || stat -c%s "$GODMC_DIR/$f")
    dst_size=$(stat -f%z "$LOCAL_STAGE/$f" 2>/dev/null || stat -c%s "$LOCAL_STAGE/$f" 2>/dev/null || echo -1)
    if [ "$src_size" != "$dst_size" ]; then
      echo "[$(date +%H:%M:%S)] staging $f to local cache (not present or size mismatch: source=$src_size cached=$dst_size)"
      cp "$GODMC_DIR/$f" "$LOCAL_STAGE/$f"
    else
      echo "[$(date +%H:%M:%S)] $f already staged locally at the correct size ($src_size bytes), reusing cached copy"
    fi
  done
  ASSOC_GZ="$LOCAL_STAGE/assoc_meta_all.csv.gz"
  SNPS_GZ="$LOCAL_STAGE/snps.csv.gz"
  echo "[$(date +%H:%M:%S)] staging done"
else
  ASSOC_GZ="$ASSOC_GZ_SRC"
  SNPS_GZ="$SNPS_GZ_SRC"
fi

echo "[$(date +%H:%M:%S)] resolving candidate CpG list (majority-vote panels, script07)"
METH_ROOT="$ROOT" WORKDIR_ENV="$WORKDIR" Rscript -e '
suppressMessages(library(data.table))
ev_f <- fread(file.path(Sys.getenv("METH_ROOT"), "script07_ml_feature_selection", "tables", "ensemble_votes_female.csv"))
ev_m <- fread(file.path(Sys.getenv("METH_ROOT"), "script07_ml_feature_selection", "tables", "ensemble_votes_male.csv"))
cpgs <- union(ev_f[n_votes >= 2, cpg], ev_m[n_votes >= 2, cpg])
writeLines(sprintf("^\"%s\",", cpgs), file.path(Sys.getenv("WORKDIR_ENV"), "cpg_pattern.txt"))
cat(length(cpgs), "candidate CpGs\n")
'

# Matching tool: plain `grep -f`, WITH the script-wide LC_ALL=C set above.
# Two other approaches were tried and rejected while adapting this script
# for a larger, 30-CpG panel (grown from 21 after a train/test-leakage
# correction upstream in script07) and are recorded here so this choice is
# not re-litigated by a future edit: (1) grep -f under the *default* locale
# was the actual original slow path -- observed taking 9+ minutes and
# still not finished, which was misdiagnosed at the time as `grep -f`
# scaling badly with pattern count; (2) an awk NR==FNR hash-lookup was then
# tried on that same (mis-)diagnosis (an O(1)-per-line lookup should be
# faster if the bottleneck really were pattern count), but direct,
# isolated benchmarking on a real 500MB slice of this file showed awk's
# per-line field-splitting (24 columns, only one of which is ever used) is
# itself ~15x slower than plain `grep -f` -- 14.4s vs 0.9s for the same
# input. Re-testing plain `grep -f` in isolation, under LC_ALL=C, on that
# identical slice took under 1 second even with all 30 patterns -- the
# true bottleneck the whole time was macOS/BSD grep's locale-aware byte
# comparison under the default (non-C) locale, not pattern count and not
# the choice of grep vs awk. LC_ALL=C alone fixes it; reverting to the
# original grep -f keeps this script simple rather than adding awk's
# unneeded field-splitting cost on top of a now-fixed grep.
# Output staging: written to local disk first (same $LOCAL_STAGE/$WORKDIR
# used for the input above), then copied to $PROC_DIR (which is under the
# project's own ROOT and therefore under the same cloud-sync path as the
# raw input) as a single bulk copy at the very end of each pass. Discovered
# this was ALSO necessary, not just the input-side staging above: with
# output still going directly to a Dropbox-synced path via incremental
# shell-redirect appends, one match at a time, this script still took 20+
# minutes and had to be killed, because Dropbox's file-provider layer adds
# large per-write overhead too, not only per-read -- every one of grep's
# small buffered writes as it finds a match gets individually intercepted
# for sync/indexing, as opposed to the single bulk write a plain `cp` (or,
# here, redirecting to a local path and copying once at the end) performs.
if [ -n "${LOCAL_STAGE:-}" ]; then OUT_DIR="$LOCAL_STAGE"; else OUT_DIR="$WORKDIR"; fi

echo "[$(date +%H:%M:%S)] pass 1/2: scanning assoc_meta_all.csv.gz for candidate CpGs (grep -f, LC_ALL=C, local output; expect well under a minute)"
ASSOC_HEADER="cpg,snp,beta_a1,se,pval,samplesize,allele1,allele2,freq_a1,freq_se,cistrans,num_studies,direction,hetisq,hetchisq,hetpval,tausq,beta_are_a1,se_are,pval_are,se_mre,pval_mre,chunk,clumped"
echo "$ASSOC_HEADER" > "$OUT_DIR/godmc_candidate_rows.csv"
gzcat "$ASSOC_GZ" | grep -f "$WORKDIR/cpg_pattern.txt" >> "$OUT_DIR/godmc_candidate_rows.csv"
N_ROWS=$(($(wc -l < "$OUT_DIR/godmc_candidate_rows.csv") - 1))
echo "[$(date +%H:%M:%S)] pass 1/2 done: $N_ROWS candidate rows found"

# Pass 2 uses awk hash-lookup, NOT grep -f (unlike pass 1 above). The two
# passes are in fundamentally different pattern-count regimes: pass 1
# searches for this project's own 30 candidate CpGs, where grep -f (under
# LC_ALL=C) is fast; pass 2 searches for one pattern PER CANDIDATE ROW
# found in pass 1 (5,954 here, one per SNP-CpG association, not
# deduplicated by this step) -- three orders of magnitude more patterns.
# `grep -f` was tried here first for consistency with pass 1 and observed
# taking 12+ minutes with not a single match yet found on a file 30x
# smaller than pass 1's, which pass 1 finished from cold in under 50
# minutes -- consistent with BSD grep -f's per-line cost scaling with
# pattern count (no shared automaton), which pass 1's mere 30 patterns
# never exposed. awk's NR==FNR hash-lookup is a single O(1) dictionary
# lookup per line regardless of pattern count, exactly the regime pass 2
# is in; its field-splitting overhead (the reason it lost to grep -f in
# pass 1's many-lines/few-patterns regime) is irrelevant here since pass 2
# only ever needs to split on the first comma via basic field indexing,
# not scan all 24-ish columns for each of thousands of patterns.
echo "[$(date +%H:%M:%S)] pass 2/2: resolving rsids for $N_ROWS candidate rows' unique SNPs (awk hash-lookup -- see comment above for why this pass uses a different tool than pass 1)"
cut -d',' -f2 "$OUT_DIR/godmc_candidate_rows.csv" | tail -n +2 | sort -u > "$WORKDIR/snp_keys.txt"
N_UNIQUE_SNP=$(wc -l < "$WORKDIR/snp_keys.txt" | tr -d ' ')
SNPS_HEADER="name,rsid,chr,pos,allele1,allele2,freq1_1000G,nchrs_1000G,type,snp_tested,assoc_class,min_pval,max_abs_Effect,mqtl_clumped,snp_qc"
echo "$SNPS_HEADER" > "$OUT_DIR/godmc_snp_rsid_lookup.csv"
gzcat "$SNPS_GZ" | awk -F',' 'NR==FNR{keep[$1]=1; next} ($1 in keep)' "$WORKDIR/snp_keys.txt" - >> "$OUT_DIR/godmc_snp_rsid_lookup.csv"
N_RSID=$(($(wc -l < "$OUT_DIR/godmc_snp_rsid_lookup.csv") - 1))
echo "[$(date +%H:%M:%S)] pass 2/2 done: $N_RSID SNPs resolved (of $N_UNIQUE_SNP unique SNPs requested)"

echo "[$(date +%H:%M:%S)] copying final outputs from local disk to $PROC_DIR (single bulk copy each, not incremental)"
cp "$OUT_DIR/godmc_candidate_rows.csv" "$PROC_DIR/godmc_candidate_rows.csv"
cp "$OUT_DIR/godmc_snp_rsid_lookup.csv" "$PROC_DIR/godmc_snp_rsid_lookup.csv"

echo "[$(date +%H:%M:%S)] DONE. Outputs: $PROC_DIR/godmc_candidate_rows.csv, $PROC_DIR/godmc_snp_rsid_lookup.csv"
