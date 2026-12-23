#!/usr/bin/env bash
# Acceptance test for the oxo-flow-scrnaseq port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}

# The branch suite asserts plan/run states; stale results from a previous
# local run would flip freshness checks. CI clones are clean; start clean,
# backing up any pre-existing user outputs and restoring them on exit.
source test/lib_preserve.sh
ARC_PREBUILT_DIR=""
# Dry-run/debug plan output is scratch: stage it under one mktemp directory
# that the EXIT trap removes, instead of leaving PID-named plan files
# directly in /tmp where an early abort leaks them.
DRYRUN_DIR="$(mktemp -d "${TMPDIR:-/tmp}/oxo-scrnaseq-dryrun.XXXXXX")"
cleanup_on_exit() {
    local rc=$?
    local restore_rc=0
    if [ -n "$ARC_PREBUILT_DIR" ]; then
        rmdir -- "$ARC_PREBUILT_DIR" 2>/dev/null || true
    fi
    if [ -n "${DRYRUN_DIR:-}" ]; then
        chmod -R u+rwX "$DRYRUN_DIR" 2>/dev/null || true
        rm -rf -- "$DRYRUN_DIR"
    fi
    restore_outputs || restore_rc=$?
    if [ "$restore_rc" -ne 0 ]; then
        echo "ERROR: failed to restore preserved outputs (restore rc=$restore_rc); backup retained" >&2
        if [ "$rc" -eq 0 ]; then
            rc=$restore_rc
        fi
    fi
    exit "$rc"
}
trap cleanup_on_exit EXIT
preserve_outputs results .oxo-flow logs
echo "==> Output preservation safety checks"
bash test/preserve_outputs_test.sh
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
"$OXO" dry-run main.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-$$.txt" 2>&1
grep -Eq "would run:|would execute|To execute:" "$DRYRUN_DIR/oxo-dryrun-$$.txt"
grep -Eq '^  [0-9]+\. simpleaf_index  \[run:' "$DRYRUN_DIR/oxo-dryrun-$$.txt"
grep -Eq '^  [0-9]+\. simpleaf_quant_cohort_S1  \[run:' "$DRYRUN_DIR/oxo-dryrun-$$.txt"
grep -Eq '^  [0-9]+\. qcatch_cohort_S1  \[run:' "$DRYRUN_DIR/oxo-dryrun-$$.txt"
grep -Eq '^  [0-9]+\. multiqc  \[run:' "$DRYRUN_DIR/oxo-dryrun-$$.txt"
for gated in cellranger_mkgtf cellranger_count_cohort_S1 cellrangerarc_count_cohort_S1 \
             kallistobustools_count_cohort_S1 star_align_cohort_S1 \
             star_genomegenerate concat_h5ad_filtered concat_h5ad_raw; do
    if grep -Eq "^  [0-9]+\. ${gated}  \[run:" "$DRYRUN_DIR/oxo-dryrun-$$.txt"; then
        echo "gated branch unexpectedly in default plan: $gated"
        exit 1
    fi
done

echo "==> dry-run with cellranger_multi enabled (count skipped, multi planned)"
"$OXO" dry-run main.oxoflow --samples first:1 --arg aligner=cellranger \
    --arg cellranger_multi=true > "$DRYRUN_DIR/oxo-dryrun-multi-$$.txt" 2>&1
grep -Eq '^  [0-9]+\. cellranger_multi_cohort_S1  \[run:' "$DRYRUN_DIR/oxo-dryrun-multi-$$.txt" \
    || { echo "cellranger_multi not in multi-enabled plan"; exit 1; }
grep -Eq '^  [0-9]+\. cellranger_count_cohort_S1  \[skip:' "$DRYRUN_DIR/oxo-dryrun-multi-$$.txt" \
    || { echo "cellranger_count not skipped with cellranger_multi=true"; exit 1; }

echo "==> dry-run cellranger_multi with prebuilt GEX reference and build_cellranger_index=false"
echo "    (VDJ reference build still scheduled: mkgtf+mkvdjref run, mkref skipped)"
"$OXO" dry-run main.oxoflow --samples first:1 --arg aligner=cellranger \
    --arg cellranger_multi=true --arg build_cellranger_index=false \
    --arg cellranger_multi_gex_reference=refs/prebuilt_cr \
    > "$DRYRUN_DIR/oxo-dryrun-multipre-$$.txt" 2>&1
grep -Eq '^  [0-9]+\. cellranger_multi_cohort_S1  \[run:' "$DRYRUN_DIR/oxo-dryrun-multipre-$$.txt" \
    || { echo "cellranger_multi not planned with prebuilt GEX ref"; exit 1; }
grep -Eq '^  [0-9]+\. cellranger_mkref  \[skip:' "$DRYRUN_DIR/oxo-dryrun-multipre-$$.txt" \
    || { echo "cellranger_mkref not skipped with build_cellranger_index=false"; exit 1; }
for gated in cellranger_mkgtf cellranger_mkvdjref; do
    grep -Eq "^  [0-9]+\. ${gated}  \[run:" "$DRYRUN_DIR/oxo-dryrun-multipre-$$.txt" \
        || { echo "${gated} not scheduled for prebuilt GEX + VDJ ref build"; exit 1; }
done

echo "==> dry-run prebuilt-index branches (build rules skipped)"
"$OXO" dry-run main.oxoflow --samples first:1 --arg simpleaf_index=refs/prebuilt_sa \
    > "$DRYRUN_DIR/oxo-dryrun-sa-$$.txt" 2>&1
grep -Eq '^  [0-9]+\. simpleaf_index  \[skip:' "$DRYRUN_DIR/oxo-dryrun-sa-$$.txt" \
    || { echo "simpleaf_index not skipped for prebuilt index"; exit 1; }
grep -Eq '^  [0-9]+\. simpleaf_quant_cohort_S1  \[run:' "$DRYRUN_DIR/oxo-dryrun-sa-$$.txt" \
    || { echo "simpleaf_quant not scheduled with prebuilt index"; exit 1; }

echo "==> dry-run cellrangerarc prebuilt reference (requires build_cellranger_index=false)"
ARC_PREBUILT_DIR="refs/oxo-dryrun-prebuilt-arc-$$"
mkdir -p "$ARC_PREBUILT_DIR"
"$OXO" dry-run main.oxoflow --samples first:1 --arg aligner=cellrangerarc \
    --arg protocol=auto --arg build_cellranger_index=false \
    --arg cellrangerarc_reference="$ARC_PREBUILT_DIR" \
    > "$DRYRUN_DIR/oxo-dryrun-arc-$$.txt" 2>&1
grep -Eq '^  [0-9]+\. cellrangerarc_mkgtf  \[skip:' "$DRYRUN_DIR/oxo-dryrun-arc-$$.txt" \
    || { echo "cellrangerarc_mkgtf not skipped for prebuilt reference"; exit 1; }
grep -Eq '^  [0-9]+\. cellrangerarc_mkref  \[skip:' "$DRYRUN_DIR/oxo-dryrun-arc-$$.txt" \
    || { echo "cellrangerarc_mkref not skipped for prebuilt reference"; exit 1; }
grep -Eq '^  [0-9]+\. cellrangerarc_count_cohort_S1  \[run:' "$DRYRUN_DIR/oxo-dryrun-arc-$$.txt" \
    || { echo "cellrangerarc_count not scheduled with prebuilt reference"; exit 1; }
rmdir -- "$ARC_PREBUILT_DIR"
ARC_PREBUILT_DIR=""

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow > "$DRYRUN_DIR/oxo-debug-$$.txt" 2>&1
if grep -F -q '{sample}' "$DRYRUN_DIR/oxo-debug-$$.txt" || grep -F -q '{config.' "$DRYRUN_DIR/oxo-debug-$$.txt"; then
    echo "unexpanded wildcards in debug output"
    exit 1
fi

echo "==> debug: cellranger_count maps protocol 10XV2 to SC3Pv2 (never raw --chemistry 10XV2)"
"$OXO" debug main.oxoflow -r cellranger_count > "$DRYRUN_DIR/oxo-debug-cr-$$.txt" 2>&1
grep -F -q '10XV2) CHEM="SC3Pv2"' "$DRYRUN_DIR/oxo-debug-cr-$$.txt" \
    || { echo "cellranger_count debug missing SC3Pv2 mapping"; exit 1; }
grep -F -q -- '--chemistry "$CHEM"' "$DRYRUN_DIR/oxo-debug-cr-$$.txt" \
    || { echo "cellranger_count debug does not pass mapped \$CHEM"; exit 1; }
if grep -F -q -- '--chemistry 10XV2' "$DRYRUN_DIR/oxo-debug-cr-$$.txt"; then
    echo "cellranger_count debug still passes raw protocol as chemistry"
    exit 1
fi

echo "==> real script semantic/numeric tests (concat metadata, STAR Velocyto layers, kallisto determinism, GTF filter, safe paths)"
REAL_PY=${REAL_H5AD_PYTHON:-python3}
if ! "$REAL_PY" -c 'import anndata, scanpy, pandas, scipy, numpy' >/dev/null 2>&1; then
    echo "ERROR: real-script test dependencies missing for $REAL_PY; install test/requirements-real.txt and set REAL_H5AD_PYTHON" >&2
    exit 1
fi
"$REAL_PY" test/real_scripts_test.py
export REAL_TESTS_VERIFIED=1

echo "==> executed branch tests (all feasible aligners, multiome stubs, QC, failure/rerun)"
OXO="$OXO" "$PYTHON" test/run_branches.py

echo "==> mutation self-tests (each reintroduced defect must be caught)"
OXO="$OXO" "$PYTHON" test/mutation_test.py

echo "PASS"
