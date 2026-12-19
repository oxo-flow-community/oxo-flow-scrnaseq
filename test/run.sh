#!/usr/bin/env bash
# Acceptance test for the oxo-flow-scrnaseq port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}

# The branch suite asserts plan/run states; stale results from a previous
# local run would flip freshness checks. CI clones are clean; start clean.
rm -rf results .oxo-flow logs

echo "==> static contract checks (offline)"
"$PYTHON" test/check_contract.py

echo "==> environment pin + helper-bundle hash audit"
"$PYTHON" test/env_audit.py

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config (simpleaf / 10XV2)"
"$OXO" dry-run main.oxoflow --samples first:1 > /tmp/oxo-dryrun-$$.txt 2>&1
grep -Eq "would run:|would execute|To execute:" /tmp/oxo-dryrun-$$.txt
grep -Eq '^  [0-9]+\. simpleaf_index  \[run:' /tmp/oxo-dryrun-$$.txt
grep -Eq '^  [0-9]+\. simpleaf_quant_cohort_S1  \[run:' /tmp/oxo-dryrun-$$.txt
grep -Eq '^  [0-9]+\. qcatch_cohort_S1  \[run:' /tmp/oxo-dryrun-$$.txt
grep -Eq '^  [0-9]+\. multiqc  \[run:' /tmp/oxo-dryrun-$$.txt
for gated in cellranger_mkgtf cellranger_count_cohort_S1 cellrangerarc_count_cohort_S1 \
             kallistobustools_count_cohort_S1 star_align_cohort_S1 \
             star_genomegenerate concat_h5ad_filtered concat_h5ad_raw; do
    if grep -Eq "^  [0-9]+\. ${gated}  \[run:" /tmp/oxo-dryrun-$$.txt; then
        echo "gated branch unexpectedly in default plan: $gated"
        exit 1
    fi
done
rm -f /tmp/oxo-dryrun-$$.txt

echo "==> dry-run with cellranger_multi enabled (count skipped, multi planned)"
"$OXO" dry-run main.oxoflow --samples first:1 --arg aligner=cellranger \
    --arg cellranger_multi=true > /tmp/oxo-dryrun-multi-$$.txt 2>&1
grep -Eq '^  [0-9]+\. cellranger_multi_cohort_S1  \[run:' /tmp/oxo-dryrun-multi-$$.txt \
    || { echo "cellranger_multi not in multi-enabled plan"; exit 1; }
grep -Eq '^  [0-9]+\. cellranger_count_cohort_S1  \[skip:' /tmp/oxo-dryrun-multi-$$.txt \
    || { echo "cellranger_count not skipped with cellranger_multi=true"; exit 1; }
rm -f /tmp/oxo-dryrun-multi-$$.txt

echo "==> dry-run cellranger_multi with prebuilt GEX reference and build_cellranger_index=false"
"$OXO" dry-run main.oxoflow --samples first:1 --arg aligner=cellranger \
    --arg cellranger_multi=true --arg build_cellranger_index=false \
    --arg cellranger_multi_gex_reference=refs/prebuilt_cr \
    --arg skip_cellrangermulti_vdjref=true > /tmp/oxo-dryrun-multipre-$$.txt 2>&1
grep -Eq '^  [0-9]+\. cellranger_multi_cohort_S1  \[run:' /tmp/oxo-dryrun-multipre-$$.txt \
    || { echo "cellranger_multi not planned with prebuilt GEX ref"; exit 1; }
for gated in cellranger_mkgtf cellranger_mkref cellranger_mkvdjref; do
    grep -Eq "^  [0-9]+\. ${gated}  \[skip:" /tmp/oxo-dryrun-multipre-$$.txt \
        || { echo "${gated} not skipped with build_cellranger_index=false/prebuilt GEX"; exit 1; }
done
rm -f /tmp/oxo-dryrun-multipre-$$.txt

echo "==> dry-run prebuilt-index branches (build rules skipped)"
"$OXO" dry-run main.oxoflow --samples first:1 --arg simpleaf_index=refs/prebuilt_sa \
    > /tmp/oxo-dryrun-sa-$$.txt 2>&1
grep -Eq '^  [0-9]+\. simpleaf_index  \[skip:' /tmp/oxo-dryrun-sa-$$.txt \
    || { echo "simpleaf_index not skipped for prebuilt index"; exit 1; }
grep -Eq '^  [0-9]+\. simpleaf_quant_cohort_S1  \[run:' /tmp/oxo-dryrun-sa-$$.txt \
    || { echo "simpleaf_quant not scheduled with prebuilt index"; exit 1; }
rm -f /tmp/oxo-dryrun-sa-$$.txt

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow > /tmp/oxo-debug-$$.txt 2>&1
if grep -F -q '{sample}' /tmp/oxo-debug-$$.txt || grep -F -q '{config.' /tmp/oxo-debug-$$.txt; then
    echo "unexpanded wildcards in debug output"
    exit 1
fi
rm -f /tmp/oxo-debug-$$.txt

echo "==> executed branch tests (all feasible aligners, multiome stubs, QC, failure/rerun)"
OXO="$OXO" "$PYTHON" test/run_branches.py

echo "==> mutation self-tests (each reintroduced defect must be caught)"
OXO="$OXO" "$PYTHON" test/mutation_test.py

echo "PASS"
